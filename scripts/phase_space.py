"""Shared trajectory classification for basin analyses."""
from __future__ import annotations
import argparse
import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path

# Prevent oversubscription when basin trajectories are parallelized.
for _key in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[_key] = '1'
import numpy as np
from scipy.integrate import solve_ivp
from scipy.spatial import cKDTree
from model.shared_eqn import solve_equilibria, growth_expressions, seagrass_biomass
from model.continuation_config import parse_job

EQ_TOL = 2e-4
CYCLE_TOL = .025
COLORS = {'0':'#777777','M':'#df8531','S':'#258c58','P':'#418cc8','MS':'#9e9d41',
          'MP':'#ac476e','SP':'#228b86','MSP':'#8055b5'}


def atomic(path, text):
    temp = path.with_suffix(path.suffix+'.tmp')
    temp.write_text(text, encoding='utf-8')
    os.replace(temp, path)


def load(path, default):
    return json.loads(path.read_text(encoding='utf-8-sig')) if path.is_file() else default


def rounded(a):
    return np.asarray(a, float).round(7).tolist()


def area(y, H):
    return np.asarray(y)*np.array([1., 1., H])


def growth(z, p):
    # Log coordinates preserve positive populations even when extremely rare.
    y = np.exp(z)
    return np.asarray(growth_expressions(*y, p, np.exp), float)


def physical(y, p):
    from scripts.log_integration import physical as valid
    return valid(y, p)


def initial_grid(p, upper_s, n):
    """Interior cell centres in M+H*P<N_wc; S is independent of N_wc."""
    for k in range(n):
        S = upper_s*(k+.5)/n
        for j in range(n):
            for i in range(n-j):
                # Strictly positive and strictly below the nitrogen boundary.
                M = p.N_wc*(i+1/3)/n
                P = p.N_wc*(j+1/3)/(n*p.H)
                if min(M, S, P)>0:
                    yield (M, S, P), k, j


def cycle_matches(row, result):
    """Do not silently replace a saved cycle with a different orbit."""
    if not result:
        return False
    r = result['row']
    if abs(math.log(r['period']/float(row['period']))) > .02:
        return False
    for key in ('M', 'S', 'P_area'):
        width = max(float(row[key+'_max'])-float(row[key+'_min']), .001)
        for field in ('min', 'max', 'mean'):
            if abs(r[key+'_'+field]-float(row[key+'_'+field])) > .08*width+1e-5:
                return False
    return True


def recover_cycle(p, row, equilibria, previous=None):
    """Reverify stored phase seeds; older results require orbit reconstruction."""
    from scripts.continuation_runner import trajectory_guess, correct_cycle, verify_cycle
    T = float(row['period'])
    if row.get('cycle_log_state') is not None:
        seed = dict(log_state=np.asarray(row['cycle_log_state']), period=T,
                    method='saved_phase_seed')
        result = verify_cycle(p, seed)
        if cycle_matches(row, result):
            return result['seed']
    mean = np.array([row['M_mean'], row['S_mean'], row['P_area_mean']/p.H])
    seeds = []
    if previous is not None:
        seeds.append(np.exp(previous['log_state']))
    seeds.extend([mean*np.array([1.1,.9,1.15]), mean*np.array([.9,1.1,.85]),
                  np.array([row['M_mean'], row['S_mean'], row['P_area_max']/p.H])])
    for state in seeds:
        try:
            guess = trajectory_guess(p, state, equilibria, period_hint=T)
            if guess is None:
                continue
            result = verify_cycle(p, dict(guess, method='reconstructed_return')) if guess.get('converged') else None
            if cycle_matches(row, result):
                return result['seed']
            corrected = correct_cycle(p, guess)
            if corrected is not None:
                result = verify_cycle(p, corrected)
                if cycle_matches(row, result):
                    return result['seed']
        except (ValueError, RuntimeError, ArithmeticError, np.linalg.LinAlgError):
            continue
    return None


def orbit_samples(p, seed):
    T = float(seed['period'])
    sol = solve_ivp(lambda t,z:growth(z,p), (0,T), seed['log_state'], method='LSODA',
                    rtol=1e-10, atol=1e-12, dense_output=True, max_step=T/80)
    if not sol.success or not physical(np.exp(sol.y), p):
        return None
    if np.max(abs(sol.y[:,-1]-sol.y[:,0])) > 5e-6:
        return None
    return area(np.exp(sol.sol(np.linspace(0,T,513))).T,p.H)


def make_targets(p, equilibria, orbit, period):
    targets = []
    seen = {}
    for e in sorted(equilibria,key=lambda e:(e.community,e.biomass)):
        seen[e.community] = seen.get(e.community,0)+1
        ident = e.community+(' '+str(seen[e.community]) if seen[e.community]>1 else '')
        targets.append(dict(id=ident, state=area(e.biomass,p.H).tolist(),
                            stable=e.stability.classification, kind='equilibrium',
                            eigenvalues=[[float(v.real),float(v.imag)] for v in e.stability.eigenvalues],
                            color=COLORS[e.community] if seen[e.community]==1 else
                            ['#d04177','#0d849b','#9e5b21','#6073af'][((seen[e.community]-2)%4)]))
    if orbit is not None:
        targets.append(dict(id='Verified cycle', kind='cycle', stable='stable',
                            color='#c03985', path=rounded(orbit), period=period))
    return targets


# Per-frame data is sent once to each process, not for every integration.
_CONTEXT = None


def init_worker(p, targets, duration, extension_days=None):
    global _CONTEXT
    eq = [(i,np.array(t['state']),np.maximum(abs(np.array(t['state'])),1.))
          for i,t in enumerate(targets) if t['kind']=='equilibrium' and t['stable']=='stable']
    cycles = []
    for i,t in enumerate(targets):
        if t['kind'] != 'cycle':
            continue
        path = np.asarray(t['path'])
        scale = np.maximum(np.ptp(path,axis=0), 1e-4*np.maximum(np.mean(path,axis=0),1.))
        cycles.append((i,float(t['period']),scale,cKDTree(path/scale)))
    _CONTEXT = p,eq,cycles,duration,max(duration,extension_days or duration)


def classify_seed(item, *, keep_path=True, field=None, solver=None, discover_cycles=False):
    p,eq,cycles,max_days,hard_cap = _CONTEXT
    extensions = 0
    y0,k,j = item
    start = area(y0,p.H)
    from model.shared_eqn import per_capita
    from scripts.log_integration import decode
    active = np.asarray(y0)>0
    if np.any(np.asarray(y0)<0) or not np.any(active):
        raise ValueError('Invalid initial biomass')
    z = np.log(np.asarray(y0)[active])
    # An absent species stays absent. Use the shared reduced field on faces.
    interior = bool(active.all())
    if not interior:
        field = solver = None
    elif field is None:
        field = lambda t,z:growth(z,p)
    def biomass(log_state):
        return np.exp(log_state) if interior else decode(log_state,active)
    solver = solver or solve_ivp
    from scripts.log_integration import integrate_segment
    chunks, elapsed, label, reason = [],0.,-1,'integration horizon reached'
    retries=0; last_attempts=[]; min_log=z.copy(); candidate=None
    # Sample three successive periods to distinguish recurrence from a
    # transient passage near a cycle. No label from extrema or a single endpoint.
    interval = max(500., max((4*T for _,T,_,_ in cycles),default=0.))
    try:
        while True:
            # Only extend after an unresolved trajectory reaches its current horizon.
            # Resume the accepted logarithmic state; do not restart from y0.
            if elapsed >= max_days:
                if max_days >= hard_cap:
                    break
                max_days = min(2*max_days,hard_cap)
                extensions += 1
            dt = min(interval,max_days-elapsed)
            sol, last_attempts = integrate_segment(p,z,(0.,dt),field=field,solver=solver,active=active)
            retries += max(0,len(last_attempts)-1)
            if sol is None:
                reason = 'integration failed or left physical domain'
                break
            min_log=np.minimum(min_log,np.min(sol.y,axis=1))
            z = sol.y[:,-1]
            elapsed = min(max_days,elapsed+dt)
            if keep_path:chunks.append(area(biomass(sol.sol(np.linspace(0,dt,100))).T,p.H))
            found = []
            tail = area(biomass(sol.sol(np.linspace(max(0.,dt-min(250.,dt)),dt,8))).T,p.H)
            for i,point,scale in eq:
                err = float(np.max(abs(tail-point)/scale))
                # Require all terminal samples to remain close, plus a small
                # vector field at the endpoint; local stability was checked separately.
                speed = np.max(abs(tail[-1]*per_capita(biomass(z),p))/scale)
                if err <= EQ_TOL and speed <= 1e-6:
                    found.append((i,'stable equilibrium: persistent proximity'))
            for i,T,scale,tree in cycles:
                if dt < 3*T:
                    continue
                ts = np.linspace(dt-T,dt,65)
                now = area(biomass(sol.sol(ts)).T,p.H)
                old = area(biomass(sol.sol(ts-T)).T,p.H)
                older = area(biomass(sol.sol(ts-2*T)).T,p.H)
                distance = max(float(tree.query(a/scale)[0].max()) for a in (now,old,older))
                recurrence = max(float(np.max(abs(now-old)/scale)),float(np.max(abs(old-older)/scale)))
                amplitude = np.max(np.ptp(now,axis=0)/scale)
                if distance <= CYCLE_TOL and recurrence <= CYCLE_TOL and amplitude >= .8:
                    found.append((i,'verified cycle: three recurrent periods'))
            if len(found)==1:
                label,reason = found[0]
                break
            if len(found)>1:
                reason = 'ambiguous attractor assignment'
            interval = min(2*interval,max_days)
    except (ValueError, RuntimeError, ArithmeticError, np.linalg.LinAlgError) as exc:
        reason = str(exc)
    path = np.concatenate(chunks) if chunks else start[None,:]
    if len(path)>180:
        indices = np.linspace(0,len(path)-1,180).astype(int)
        path = path[indices]
    return dict(initial=rounded(start),s_layer=k,p_layer=j,label=label,reason=reason,
                days=round(elapsed,2),path=rounded(path),extensions=extensions,
                retries=retries,last_state_area=area(biomass(z),p.H).tolist(),
                min_log_biomass=min_log.tolist(),last_attempts=last_attempts,
                **({'cycle_candidate':candidate if label == -1 else None} if discover_cycles else {}))
