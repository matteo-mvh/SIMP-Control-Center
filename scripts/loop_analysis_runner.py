"""Independent reduced equilibrium solves and analytical structural loop influence."""
import csv
import json
from dataclasses import asdict, replace
from pathlib import Path
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp
import numpy as np
from scipy.optimize import linear_sum_assignment
from model.loop_analysis import LOOPS, ORDERS, DON_LOOPS, analyse
def export(folder,paths,H,axis=None):
    fields=['H','N_wc','branch','community','stability','M','S','P','P_area','N','residual','dominant_mode']
    modes = next((len(r['eig']) for path in paths for r in path), 3)
    loops = len(DON_LOOPS) if modes == 4 else len(LOOPS)
    if axis is not None:
        fields += ['point','x_parameter','x']
    if modes == 4:
        fields += ['D','D_area']
    fields += [f'L{j+1}' for j in range(loops)]
    for i in range(modes):
        fields += [f'eig{i+1}_real',f'eig{i+1}_imag']
        for j in range(loops):fields += [f'mu{i+1}_L{j+1}_real',f'mu{i+1}_L{j+1}_imag']
    with (folder/f'loop_analysis_H{H:g}.csv').open('w',newline='',encoding='utf-8') as fp:
        w=csv.DictWriter(fp,fieldnames=fields);w.writeheader()
        for path in paths:
            for index,r in enumerate(path):
                M,S,P=r['y'][:3]; row=dict(H=H,N_wc=r.get('N_wc',r['x']),branch=r['branch'],community=r['community'],stability=r['stability'],M=M,S=S,P=P,P_area=P*H,N=r['N'],residual=r['residual'],dominant_mode=r['lead']+1)
                if axis is not None:
                    row.update(point=index, x_parameter=axis.name, x=r['x'])
                if modes == 4:
                    row.update(D=r['y'][3], D_area=H*r['y'][3])
                row.update({f'L{j+1}':v for j,v in enumerate(r['gains'])})
                for i,z in enumerate(r['eig']):
                    row.update({f'eig{i+1}_real':z.real,f'eig{i+1}_imag':z.imag})
                    for j,m in enumerate(r['mu'][i]):
                        row.update({f'mu{i+1}_L{j+1}_real':m.real,f'mu{i+1}_L{j+1}_imag':m.imag})
                w.writerow(row)


def continuation_diagnostics(data, base, axis, folder, checkpoint, *, render=True):
    """Evaluate the full ODE Jacobian on the accepted points in arclength order."""
    from model.shared_eqn import jacobian
    from scripts.loop_analysis_plots import plot_state, state_segments
    depth = data['H']
    paths = []
    undefined = 0
    for branch, path in enumerate(data['paths'], 1):
        previous = None
        rows = []
        for index, row in enumerate(path):
            if index % 128 == 0:
                checkpoint(f'LEEA at H={depth:g} m, branch {branch}, point {index+1}')
            p = replace(base, H=depth, **{axis.name: row['x']})
            state = np.array([row[k] for k in ('MSPD' if p.tau_D else 'MSP')])
            gains, eig, mu = analyse(jacobian(state, p), previous)
            lead = int(np.lexsort((-eig.imag, -eig.real))[0])
            rows.append(dict(row, branch=branch, y=state, N_wc=p.N_wc, gains=gains,
                             eig=eig, mu=mu, lead=lead))
            undefined += int(np.sum(~np.isfinite(mu).all(axis=1)))
            previous = eig
        paths.append(rows)
    export(folder, paths, depth, axis)
    groups = state_segments(paths) if render else {}
    for (face, stability), segments in sorted(groups.items()):
        checkpoint(f'Plotting LEEA at H={depth:g} m, {face} {stability}')
        from scripts.continuation_plots import panel_label
        response = panel_label(data) if data.get('panel_parameter') == 'response_type' else ''
        plot_state(folder, segments, depth, axis.low, axis.high, face, stability, axis, response)
    names = DON_LOOPS if base.tau_D else LOOPS
    return dict(points=sum(map(len,paths)), figures=len(groups), undefined_modes=undefined,
                loops={f'L{i}': name for i,name in enumerate(names,1)})
