"""Equilibrium-first basin volumes and critical planting slices."""
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
from contextlib import nullcontext
from dataclasses import replace
from collections import Counter
import json
import numpy as np

from app.core.worker_tuning import effective_workers
from model.basin_scan_config import parse_scan, comparison_cases
from model.shared_eqn import get_model, seagrass_biomass
from scripts.basin_runner import discover_targets, export_rows, sample_initial, unique_stable
from scripts.basin_recovery import resident
from scripts.basin_fast import init_basin, evaluate_basin

ORDER = ('SP','S','MS','MSP','MP','M','P','0')


def screen(p):
    backend = get_model(p)
    roots = backend.solve_equilibria(search_mode='thorough')
    targets, _ = discover_targets(p,roots)
    start, status = resident(backend,roots)
    return targets, (tuple(start.biomass) if start else None), status


def identify(targets, label):
    return 'MSP' if label < 0 else targets[label]['id'].split()[0]


def bracket(test, cap, steps):
    """First transition on a resident slice. Reject observed reversals."""
    xs = np.asarray([.0625,.25,.5,.75,1.])*cap
    flags = [test(x) for x in xs]
    if any(a>b for a,b in zip(flags,flags[1:])):
        return 'nonmonotone',None,None
    if not any(flags):
        return 'above_range',float(cap),None
    i = flags.index(True)
    lo,hi = (xs[i-1] if i else 0.),xs[i]
    for _ in range(steps):
        mid = (lo+hi)/2
        if test(mid):
            hi = mid
        else:
            lo = mid
    return 'bracketed',float(lo),float(hi)


def solve_point(task):
    p, (targets,start,status), band, mapped, options = task
    ceiling,cap,steps,n,seed,days,mode,compare = options
    stable = [t['id'].split()[0] for t in targets if t['stable']=='stable']
    single = unique_stable(targets)
    marginal = any(t['stable']=='nonhyperbolic' for t in targets)
    counts = Counter()
    row = dict(method='screened',samples=0,unresolved_volume=0,unresolved_critical=0,
               critical_trials=0,critical_status='not_requested',S_lo=None,S_hi=None,S_crit=None)
    initialised = False
    def trial(y,part):
        nonlocal initialised
        if not initialised:
            init_basin(p,targets,days,mode)
            initialised = True
        _,result = evaluate_basin((0,y))
        label = result['label']
        if compare and mode=='fast' and not p.tau_D:
            from scripts.phase_space import classify_seed
            ref=classify_seed((tuple(y),0,0),keep_path=False)
            if ref['label']!=label:
                label=-1
        if label<0:
            row['unresolved_'+part]+=1
        return identify(targets,label)

    if band:
        if single is not None:
            counts[stable[0]]=1
            row['method']='assumed_single'
        elif not stable:
            counts['MSP']=1
            row['method']='assumed_MSP_no_stable_target'
        else:
            row.update(method='sampled',samples=n)
            for y in sample_initial(p,ceiling,n,seed):
                counts[trial(y,'volume')]+=1
        for key in ORDER:
            row[key]=counts[key]/max(1,row['samples'])
        row['eelgrass_fraction']=sum(row[k] for k in ORDER if 'S' in k)
    else:
        row.update({k:None for k in ORDER},eelgrass_fraction=None)
    if mapped:
        if not stable or marginal:
            row['critical_status']='no_stable_target' if not stable else 'marginal'
        elif not any('S' in k for k in stable):
            row['critical_status']='no_persistence'
        elif start is None:
            row['critical_status']=status
        elif all('S' in k for k in stable) and any(
                all(start[i]>0 or species not in k for i,species in ((0,'M'),(2,'P')))
                for k in stable):
            row.update(critical_status='arbitrarily_small',S_crit=0.,S_lo=0.,S_hi=0.)
        else:
            def persists(s):
                y = list(start)
                y[1] = float(s)
                row['critical_trials']+=1
                return 'S' in trial(y,'critical')
            flag,lo,hi=bracket(persists,cap,steps)
            row.update(critical_status=flag,S_lo=lo,S_hi=hi,S_crit=hi)
    return row


def dispatch(pool, function, tasks, workers, ctx, offset, span, name):
    """Keep workers busy across grid nodes, retaining input order and pause checks."""
    n=len(tasks)
    rows=[None]*n
    if pool is None:
        for i,task in enumerate(tasks):
            ctx.checkpoint(offset+span*i/n,f'{name} {i}/{n}')
            rows[i]=function(task)
        return rows
    pending={}
    sent=done=0
    try:
        while done<n:
            ctx.checkpoint(offset+span*done/n,f'{name} {done}/{n}')
            while sent<n and len(pending)<2*workers:
                pending[pool.submit(function,tasks[sent])]=sent
                sent+=1
            ready,_=wait(pending,timeout=.4,return_when=FIRST_COMPLETED)
            for future in ready:
                rows[pending.pop(future)]=future.result()
                done+=1
    finally:
        for future in pending:
            future.cancel()
    return rows


def run_scan(v,ctx):
    base,depths,axis=parse_scan(v)
    cases=comparison_cases(base,v)
    nitrogen=np.linspace(axis.low,axis.high,axis.resolution+1)
    heights=np.linspace(float(v['map_depth_min']),float(v['map_depth_max']),int(v['map_depth_points']))
    bands={round(h,12) for h in depths}
    maps={round(float(h),12) for h in heights}
    nodes=[(i,x,h,replace(p,H=h,N_wc=x)) for i,(_,p) in enumerate(cases)
           for h in sorted(bands|maps) for x in map(float,nitrogen)]
    workers=effective_workers(v['basin_workers'],len(nodes))
    folder=ctx.folder
    folder.mkdir(exist_ok=True,parents=True)
    ctx.checkpoint(0,'Screening all equilibria',force=True)
    reference=max([s for _,_,_,p in nodes if np.isfinite(s:=seagrass_biomass(0.,0.,p)) and s>0] or [1.])
    ceiling=float(v['basin_S_max']) or 1.25*reference
    cap=reference*float(v['planting_max'])/100
    opts=(ceiling,cap,int(v['critical_steps']),int(v['basin_samples']),int(v['basin_seed']),
          float(v['basin_days']),v['basin_backend'],str(v['basin_compare_reference']).lower() in ('true','1'))
    with (ProcessPoolExecutor(max_workers=workers) if workers>1 else nullcontext(None)) as pool:
        screens=dispatch(pool,screen,[p for *_,p in nodes],workers,ctx,0,22,'Equilibria')
        structure=[]
        tasks=[]
        for (i,x,h,p),sc in zip(nodes,screens):
            targets,start,status=sc
            structure.append(dict(panel=i+1,parameter=v['comparison_parameter'],value=cases[i][0],
                H=h,N_wc=x,stable='|'.join(t['id'] for t in targets if t['stable']=='stable'),
                equilibria=len(targets),resident_status=status,resident=json.dumps(start),
                single_assumed=unique_stable(targets) is not None))
            tasks.append((p,sc,h in bands,h in maps,opts))
        export_rows(folder/'basin_structure.csv',structure)
        # Dispatch expensive nodes first. No additional child pools inside workers.
        order=sorted(range(len(tasks)),key=lambda i:(structure[i]['single_assumed'],not tasks[i][2]))
        data=dispatch(pool,solve_point,[tasks[i] for i in order],workers,ctx,22,71,'Basin nodes')
    for i,result in zip(order,data):
        structure[i].update(result)
    baseline={}
    for row in structure:
        k=row['H'],row['N_wc']
        if row['panel']==1:
            baseline[k]=row['S_crit']
        initial=baseline[k]
        threshold=row['S_crit']
        row['S_crit_pct_reference']=None if threshold is None else 100*threshold/reference
        row['S_crit_reduction_pct']=None if not initial or threshold is None else 100*(1-threshold/initial)
        row['MSP_assumed']=bool(row['unresolved_volume'] or row['unresolved_critical'] or
                                row['method']=='assumed_MSP_no_stable_target')
    export_rows(folder/'basin_scan.csv',structure)
    summary=dict(sampling_mode='nitrogen',workers=workers,parameter=v['comparison_parameter'],
        values=[x for x,_ in cases],depths=list(depths),map_depths=sorted(maps),nodes=len(nodes),
        S_reference=reference,S_max=ceiling,critical_ceiling=cap,
        fraction_methods=dict(Counter(r['method'] for r in structure if r['H'] in bands)),
        critical_statuses=dict(Counter(r['critical_status'] for r in structure if r['H'] in maps)),
        **{k:sum(r[k] for r in structure) for k in ('samples','critical_trials','unresolved_volume','unresolved_critical')},
        assumptions='Equilibria only. Single stable target assumed global. Unmatched trajectories assigned MSP. '
        'Uniform M, H*P nitrogen triangle and S in [0,S_max], D initially zero for volume. '
        'Critical biomass is the successful upper bracket on the S-free resident slice, without harvest. '
        'Reduction is relative to the first panel where its threshold is positive. Zero denotes arbitrarily small positive planting. Finite probes can miss isolated windows.')
    (folder/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False))
    ctx.checkpoint(94,'Plotting fractions and critical biomass',force=True)
    from scripts.basin_nitrogen_plots import render
    render(folder,summary,structure)
    ctx.checkpoint(100,'Nitrogen basin scan complete',force=True)
