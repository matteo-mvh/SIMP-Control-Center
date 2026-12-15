"""Management slices through the SIMP basins. No randomisation of plankton."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from contextlib import nullcontext
from dataclasses import replace
import json
import math
import numpy as np

from app.core.worker_tuning import effective_workers
from model.basin_config import job_schema
from model.shared_eqn import (Parameters, get_model, get_invasion_face_eigenvalues,
                              seagrass_biomass)
from scripts.basin_fast import BasinPool
from scripts.basin_runner import discover_targets, export_rows


def resident(backend, roots):
    """Require one attracting equilibrium within the S-free face."""
    candidates = []
    for e in roots:
        if 'S' in e.community:
            continue
        lead = max(get_invasion_face_eigenvalues(backend, e.biomass).real)
        if not np.isfinite(lead) or abs(lead) <= 1e-8:
            return None, 'marginal_resident'
        if lead < 0:
            candidates.append(e)
    if len(candidates) != 1:
        return None, 'multiple_residents' if candidates else 'no_resident'
    return candidates[0], 'resolved'


def intervention(p, initial, removal, planting, fate):
    """S is outside N_wc. Harvest exports M nitrogen or leaves it as DIN."""
    y = np.array(initial, dtype=float)
    removed = y[0]*removal/100
    y[0] = 0. if removal == 100 else y[0]-removed
    y[1] = planting
    if fate == 'export':
        p = replace(p,N_wc=max(0.,p.N_wc-removed))
    elif fate != 'recycle':
        raise ValueError('Unknown harvest nitrogen fate')
    return p, y


def summarise(outcomes, levels):
    """Bounds include every unresolved trajectory. No monotonicity assumed."""
    y = np.asarray(outcomes)
    good = np.flatnonzero(y == 1)
    first = int(good[0]) if good.size else None
    status = 'resolved'
    if first is None:
        status = 'unresolved' if np.any(y < 0) else 'none_tested'
    elif np.any(y[first:] == 0):
        status = 'nonmonotone'
    elif np.any(y < 0):
        status = 'unresolved'
    return dict(status=status, first_success_pct=None if first is None else float(levels[first]),
                recovery_low_pct=100*float(np.mean(y == 1)),
                recovery_high_pct=100*float(np.mean(y != 0)),
                unresolved=int(np.sum(y < 0)))


def classify(p, roots, states, v, workers, executor, progress):
    from scripts.basin_runner import unique_stable
    days = float(v['basin_days'])
    targets, _ = discover_targets(p,roots)
    single = unique_stable(targets)
    if single is not None:
        required = np.asarray(targets[single]['state']) > 0
        if all(np.all(np.asarray(y[:3])[required]>0) for y in states):
            return targets, [dict(label=single,days=0.,reason='assumed single equilibrium')
                             for _ in states], 'disabled'

    def evaluate(seeds, mode):
        with BasinPool(p,targets,days,workers,mode,progress,executor=executor) as pool:
            return pool.evaluate(seeds,'Integrating restoration trajectories')

    rows = evaluate(states,v['basin_backend'])
    search = 'disabled'
    if str(v['basin_compare_reference']).lower() in ('true','1') and v['basin_backend']=='fast':
        for r,ref in zip(rows,evaluate(states,'reference')):
            if r['label'] != ref['label']:
                r.update(label=-1, reason='reference disagreement')
    return targets, rows, search


def outcome(targets, label):
    if label < 0:
        return 1, 'MSP (assumed)'
    t = targets[label]
    return int('S' in t['id'].split()[0]), t['id']


def run_recovery(values, ctx, *, scan=False, make_plots=True):
    v = {k:m['default'] for k,m in job_schema().items()}
    v.update(values)
    if scan:
        from model.basin_scan_config import parse_scan
        base, depths, axis = parse_scan(v)
        key = axis.name
        xs = np.linspace(axis.low,axis.high,axis.resolution+1)
        jobs = [(float(x),replace(base,H=h,**{key:float(x)})) for h in depths for x in xs]
    else:
        p = Parameters.from_mapping(v,allow_extra=True)
        key = 'N_wc'
        jobs = [(p.N_wc,p)]
    ceiling = [seagrass_biomass(0.,0.,p) for _,p in jobs]
    reference = max((s for s in ceiling if math.isfinite(s) and s>0),default=0.)
    if not reference:
        raise ValueError('No positive unshaded eelgrass equilibrium in this range. Check light and depth.')
    harvest = np.linspace(0,float(v['removal_max']),int(v['removal_steps'])+1)
    planting = np.linspace(0,float(v['planting_max']),int(v['planting_steps'])+1)[1:]
    workers = effective_workers(v['basin_workers'],len(planting))
    fate = v['harvest_nitrogen']
    folder = ctx.folder
    folder.mkdir(parents=True,exist_ok=True)
    records, trends, residents = [], [], []
    ctx.checkpoint(0,'Finding S-free residents',force=True)
    # In recycle mode all interventions share one target set and worker context.
    with (ProcessPoolExecutor(max_workers=workers) if workers>1 else nullcontext(None)) as pool:
        for index,(x,p) in enumerate(jobs):
            start = dict(H=p.H,x=x)
            ctx.checkpoint(90*index/len(jobs),f'Resident {index+1}/{len(jobs)}')
            backend = get_model(p)
            roots = backend.solve_equilibria(search_mode='thorough')
            e,status = resident(backend, roots)
            residents.append(dict(**start,status=status,community=e.community if e else '',
                                  invasion_rate=float(backend.invasion(e.biomass,e.community)[1]) if e else None))
            if e is None:
                continue
            levels = harvest if e.biomass[0]>0 else harvest[:1]
            baseline = None
            shared = None
            if fate == 'recycle':
                seeds = [intervention(p,e.biomass,h,reference*s/100,fate)[1]
                         for h in levels for s in planting]
                def shared_progress(done, stage, seconds):
                    ctx.checkpoint(90*(index+done/len(seeds))/len(jobs),
                                   f'{index+1}/{len(jobs)} | {stage}')
                shared = classify(p,roots,seeds,v,workers,pool,shared_progress)
            previous = 0.
            for j,h in enumerate(levels):
                def progress(done, stage, seconds):
                    nonlocal previous
                    previous = max(previous,(j+min(1,done/len(planting)))/len(levels))
                    ctx.checkpoint(90*(index+previous)/len(jobs),
                                   f'{index+1}/{len(jobs)} | {h:g}% removal | {stage}')
                states = []
                for s in planting:
                    q,y = intervention(p,e.biomass,h,reference*s/100,fate)
                    states.append(y)
                targets_roots = roots if q==p else get_model(q).solve_equilibria(search_mode='thorough')
                if shared is None:
                    targets, rows, search = classify(q,targets_roots,states,v,workers,pool,progress)
                else:
                    targets, all_rows, search = shared
                    rows = all_rows[j*len(planting):(j+1)*len(planting)]
                results = []
                for level,y,row in zip(planting,states,rows):
                    success,name = outcome(targets,row['label'])
                    results.append(success)
                    records.append(dict(**start,removal_pct=h,planting_pct=level,M0=y[0],S0=y[1],
                        P0=y[2],D0=y[3] if p.tau_D else 0.,N_before=p.N_wc,N_after=q.N_wc,
                        raw_label=row['label'],recovery=success,attractor=name,days=row['days'],reason=row['reason'],
                        cycle_search=search))
                summary = summarise(results,planting)
                if j==0:
                    baseline = summary
                lower = summary['recovery_low_pct']-baseline['recovery_high_pct']
                upper = summary['recovery_high_pct']-baseline['recovery_low_pct']
                saving = None
                if summary['status']==baseline['status']=='resolved':
                    saving = 100*(1-summary['first_success_pct']/baseline['first_success_pct'])
                trends.append(dict(**start,removal_pct=h,**summary,
                    gain_low_pp=lower if j else 0.,gain_high_pp=upper if j else 0.,
                    planting_reduction_pct=saving))
    ctx.checkpoint(91,'Exporting restoration outcomes',force=True)
    export_rows(folder/'basin_residents.csv',residents)
    export_rows(folder/'basin_interventions.csv',records)
    export_rows(folder/'basin_trends.csv',trends)
    summary = dict(sampling_mode='restoration',workers=workers,gradient=key,harvest_nitrogen=fate,
        S_reference=reference,reference='Maximum unshaded S equilibrium over all tested conditions',
        integrations_requested=len(records),resident_statuses=dict(Counter(r['status'] for r in residents)),
        unresolved=sum(r['raw_label']<0 for r in records),
        interpretation='Equilibria only. Unresolved trajectories are assigned to MSP. '
        'Shares refer to equally spaced positive planting levels, not field probabilities. '
        'Gain is paired with zero harvest in percentage points. First success is grid limited. '
        'Phytoplankton and DON start at resident values. Missing resident or unavailable harvest is omitted.')
    (folder/'summary.json').write_text(json.dumps(summary,indent=2),encoding='utf8')
    if make_plots and records:
        from scripts.basin_recovery_plots import render
        render(folder/'figures',residents,trends,records,key,harvest,planting,scan)
    ctx.checkpoint(100,'Restoration basins complete' if records else 'No unique S-free resident',force=True)
