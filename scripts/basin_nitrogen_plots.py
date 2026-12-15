"""Shared axes and legends for the nitrogen basin scan."""
import csv
import json
from pathlib import Path
import numpy as np
from scripts.seagrass_plots import save, axis_label
from scripts.basin_nitrogen import ORDER

COLORS={'SP':'#228b86','S':'#65ad6e','MS':'#a0b35d','MSP':'#8055b5',
        'MP':'#ac476e','M':'#df8531','P':'#418cc8','0':'#777777'}


def render(folder,summary,rows):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    from matplotlib.ticker import PercentFormatter
    from matplotlib.colors import Normalize,to_hex
    from model.response_type import NAMES
    folder=Path(folder)
    out=folder/'figures'
    cases=summary['values']
    from scripts.continuation_plots import parameter_symbol,UNITS
    from model.parameter_metadata import parameter_schema
    key=summary['parameter']
    def panel_label(ax,panel):
        x=cases[panel-1]
        if x is None:
            return
        if key=='response_type':
            label='Grazing response: '+NAMES[int(x)]
        else:
            unit=UNITS[parameter_schema()[key]['unit']]
            label=rf'$\mathregular{{{parameter_symbol(key)}}} = {x:g}\,{unit}$'
        ax.text(.5,1.035,label,transform=ax.transAxes,ha='center',va='bottom',fontsize=9)

    band_size=(6.6,1.12*len(cases)+.94)
    panels=list(range(1,len(cases)+1))
    xs=sorted({float(r['N_wc']) for r in rows})
    depths=summary['map_depths']
    lookup={(int(r['panel']),float(r['H']),float(r['N_wc'])):r for r in rows}
    notes=['Panel order is top to bottom for bands and left to right for maps.']
    for i,x in enumerate(cases,1):
        name=NAMES[int(x)] if summary['parameter']=='response_type' else str(x)
        notes.append(f"Panel {i}  {summary['parameter']} = {name}" if x is not None else 'Baseline')
    notes.extend(['Community bands, bottom to top']+[f'{k}  {COLORS[k]}' for k in ORDER])
    def legend(fig,entries,columns=6):
        if entries:
            fig.legend(handles=[Patch(facecolor=c,edgecolor='.65' if c=='white' else 'none',
                                      label=name) for name,c in entries],
                       loc='outside upper center',frameon=False,fontsize=9,
                       ncols=min(columns,len(entries)),handlelength=1.6,columnspacing=1.4)

    for h in summary['depths']:
        present=set()
        fig,axes=plt.subplots(len(cases),1,sharex=True,sharey=True,squeeze=False,
                              figsize=band_size,layout='constrained')
        for panel,ax in zip(panels,axes.flat):
            panel_label(ax,panel)
            data=[lookup[panel,round(h,12),x] for x in xs]
            z=np.array([[float(r[k]) for r in data] for k in ORDER])
            if not np.allclose(z.sum(axis=0),1):
                raise ValueError('Basin fractions must sum to one')
            present.update(k for k,a in zip(ORDER,z) if np.any(a>0))
            ax.stackplot(xs,*z,colors=[COLORS[k] for k in ORDER],linewidth=0)
            ax.set(ylim=(0,1),xlim=(xs[0],xs[-1]),yticks=[0,.25,.5,.75,1])
            ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
            ax.tick_params(labelsize=8)
        fig.supxlabel(axis_label('N_wc'),fontsize=10)
        fig.supylabel('Basin volume fraction',fontsize=10)
        legend(fig,[(k,COLORS[k]) for k in ORDER if k in present])
        save(fig,out,f'basin_fractions_H{h:g}')

        fig,axes=plt.subplots(len(cases),1,sharex=True,sharey=True,squeeze=False,
                              figsize=band_size,layout='constrained')
        for panel,ax in zip(panels,axes.flat):
            panel_label(ax,panel)
            y=np.array([float(lookup[panel,round(h,12),x]['eelgrass_fraction']) for x in xs])
            ax.fill_between(xs,0,y,color='#228b86')
            ax.fill_between(xs,y,1,color='#ac476e')
            ax.set(ylim=(0,1),xlim=(xs[0],xs[-1]),yticks=[0,.25,.5,.75,1])
            ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
            ax.tick_params(labelsize=8)
        fig.supxlabel(axis_label('N_wc'),fontsize=10)
        fig.supylabel('Eelgrass basin fraction',fontsize=10)
        legend(fig,[(label,color) for has_s,label,color in
                    [(True,'Eelgrass present','#228b86'),(False,'Eelgrass absent','#ac476e')]
                    if any(('S' in k)==has_s for k in present)])
        save(fig,out,f'eelgrass_fractions_H{h:g}')
    notes.append('Eelgrass bands: teal includes every S-containing community. Rose includes all S-free communities.')
    maximum=max([float(r['S_crit']) for r in rows if r['S_crit'] not in (None,'')] or [0])
    maximum=maximum or summary['critical_ceiling']
    cmap=plt.get_cmap('viridis').copy()
    norm=Normalize(0,maximum)
    notes.extend(['Critical initial eelgrass biomass (mmol N per square metre)',
                  'Grey = no persistent eelgrass. Sand = above tested ceiling. White = undetermined.',
                  'Values are successful upper brackets. Zero means any sufficiently small positive biomass.'])
    for value in np.linspace(0,maximum,11):
        notes.append(f'{value:.4g}  {to_hex(cmap(norm(value)))}')
    for offset in range(0,len(cases),2):
        pair=panels[offset:offset+2]
        fig,axes=plt.subplots(1,len(pair),sharex=True,sharey=True,squeeze=False,
                              figsize=(4.05*len(pair)+.9,3.8),layout='constrained')
        special={}
        for panel,ax in zip(pair,axes.flat):
            panel_label(ax,panel)
            grid=[[lookup[panel,h,x] for x in xs] for h in depths]
            z=np.array([[float(r['S_crit']) if r['S_crit'] not in (None,'') else np.nan
                         for r in line] for line in grid])
            rgba=cmap(norm(z))
            for i,line in enumerate(grid):
                for j,r in enumerate(line):
                    if r['critical_status']=='no_persistence':
                        special['No eelgrass persistence']='#d0d6de'
                        rgba[i,j]=matplotlib.colors.to_rgba('#d0d6de')
                    elif r['critical_status']=='above_range':
                        special['Above tested range']='#efd09e'
                        rgba[i,j]=matplotlib.colors.to_rgba('#efd09e')
                    elif not np.isfinite(z[i,j]):
                        special['Undetermined']='white'
            ax.pcolormesh(xs,depths,rgba,shading='nearest',rasterized=True)
            ax.set(xlim=(xs[0],xs[-1]),ylim=(depths[0],depths[-1]))
            ax.tick_params(labelsize=8)
        fig.supxlabel(axis_label('N_wc'),fontsize=10)
        fig.supylabel('Water depth (m)',fontsize=10)
        bar=fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=cmap),ax=axes.ravel().tolist(),
                         pad=.025,aspect=24)
        bar.set_label(r'$S_{\mathrm{crit}}$ (mmol N m$^{-2}$)',fontsize=10)
        bar.ax.tick_params(labelsize=8)
        legend(fig,list(special.items()),3 if len(pair)>1 else 2)
        save(fig,out,'S_crit_depth_nitrogen'+(f'_{offset//2+1}' if len(cases)>2 else ''))
    (folder/'figure_key.txt').write_text('\n'.join(notes+[summary['assumptions']]),encoding='utf8')


def replot(folder):
    folder=Path(folder)
    with (folder/'basin_scan.csv').open(encoding='utf8') as fp:
        render(folder,json.loads((folder/'summary.json').read_text()),list(csv.DictReader(fp)))
