"""Management outcomes at tested nodes, without interpolating basin boundaries."""
import numpy as np
from scripts.seagrass_plots import axis_label, save, _style

HARVEST = 'Macroalgae removed (%)'
PLANT = 'Eelgrass planted (% of reference)'


def edges(x):
    x = np.asarray(x)
    if len(x)==1:
        return np.array([x[0]-.5,x[0]+.5])
    return np.r_[x[0]-(x[1]-x[0])/2,(x[1:]+x[:-1])/2,x[-1]+(x[-1]-x[-2])/2]


def render(folder,residents,trends,records,key,harvest,planting,scan):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    from matplotlib.patches import Patch

    if not scan:
        h = [r['removal_pct'] for r in trends]
        z = np.array([r['recovery'] for r in records]).reshape(len(h),-1).T
        colors = {-1:'#aeb6bf',0:'#efc288',1:'#21856e'}
        names = {-1:'Unresolved',0:'No eelgrass',1:'Eelgrass persists'}
        fig,ax = plt.subplots(figsize=(5.4,3.8),layout='constrained')
        ax.pcolormesh(edges(h),edges(planting),z,cmap=ListedColormap(list(colors.values())),
                      vmin=-1.5,vmax=1.5,edgecolors='white',linewidth=.25)
        ax.set(xlabel=HARVEST,ylabel=PLANT,xticks=h[::max(1,len(h)//9)])
        if len(h)>1:
            ax.set_xlim(0,h[-1])
        ax.set_ylim(planting[0],planting[-1])
        ax.legend(handles=[Patch(color=colors[i],label=names[i]) for i in (0,1,-1) if i in z],
                  loc='lower center',bbox_to_anchor=(.5,1),ncol=3,fontsize=8,frameon=False)
        save(fig,folder,'restoration_outcomes')
        if len(h)==1:
            return
        fig,axes = plt.subplots(1,2,figsize=(8.6,3.35),layout='constrained')
        for ax,metric,label,color in zip(axes,('recovery','gain'),
                ('Successful planting levels (%)','Change from planting alone (pp)'),
                ('#21856e','#2878b5')):
            _style(ax)
            unit = 'pct' if metric=='recovery' else 'pp'
            low = [r[f'{metric}_low_{unit}'] for r in trends]
            high = [r[f'{metric}_high_{unit}'] for r in trends]
            ax.fill_between(h,low,high,color=color,alpha=.19)
            ax.plot(h,low,'o-',ms=3,color=color)
            if low!=high:
                ax.plot(h,high,'--',lw=1,color=color)
            ax.set(xlabel=HARVEST,ylabel=label,xlim=(0,h[-1]))
        axes[0].set_ylim(-2,102)
        axes[1].axhline(0,color='.45',lw=.7,zorder=0)
        save(fig,folder,'harvest_effect')
        if any(r['planting_reduction_pct'] is not None for r in trends[1:]):
            fig,ax = plt.subplots(figsize=(4.8,3.1),layout='constrained')
            _style(ax)
            ax.plot(h,[r['planting_reduction_pct'] for r in trends],'o-',color='#2878b5',ms=4)
            ax.set(xlabel=HARVEST,ylabel='Reduction in first successful\nplanting level (%)')
            save(fig,folder,'planting_reduction')
        return

    for depth in sorted({r['H'] for r in residents}):
        xs = sorted({r['x'] for r in residents if r['H']==depth})
        lookup = {(r['x'],r['removal_pct']):r for r in trends if r['H']==depth}
        if not lookup:
            continue
        def grid(field):
            return np.array([[lookup.get((x,h),{}).get(field,np.nan) for x in xs]
                             for h in harvest],dtype=float)
        low,high = grid('recovery_low_pct'),grid('recovery_high_pct')
        gain = grid('gain_low_pp')
        gain[gain!=grid('gain_high_pp')] = np.nan
        maps = [('recovery',low,'Successful planting levels (%, lower bound)','viridis',0,100),
                ('gain',gain,'Change from planting alone (pp)','BrBG',-100,100)]
        savings = grid('planting_reduction_pct')
        if np.isfinite(savings[1:]).any():
            limit = max(100., float(np.nanmax(np.abs(savings))))
            maps.append(('planting_reduction',savings,'Reduction in first successful planting (%)','BrBG',-limit,limit))
        if np.any(high>low):
            maps.append(('uncertainty',high-low,'Unresolved planting levels (%)','Purples',0,100))
        for name,z,label,cmap,lo,hi in maps:
            if not np.isfinite(z).any():
                continue
            fig,ax = plt.subplots(figsize=(5.8,3.65),layout='constrained')
            mesh=ax.pcolormesh(edges(xs),edges(harvest),z,cmap=cmap,vmin=lo,vmax=hi,rasterized=True)
            ax.set(xlabel=axis_label(key),ylabel=HARVEST,xlim=(xs[0],xs[-1]),ylim=(0,harvest[-1]))
            fig.colorbar(mesh,ax=ax,label=label)
            save(fig,folder,f'basin_{name}_{key}_H{depth:g}')
        fig,ax = plt.subplots(figsize=(5.5,3.5),layout='constrained')
        _style(ax)
        indices=np.unique(np.rint(np.linspace(0,len(harvest)-1,min(4,len(harvest)))).astype(int))
        for i,col in zip(indices,plt.cm.viridis(np.linspace(.1,.8,len(indices)))):
            y = np.where(low[i]==high[i],low[i],np.nan)
            if np.isfinite(y).any():
                ax.plot(xs,y,'o-',color=col,ms=3,label=f'{harvest[i]:g}%')
        if ax.lines:
            ax.legend(frameon=False,ncol=len(indices),fontsize=8,loc='lower center',
                      bbox_to_anchor=(.5,1),title='Macroalgae removed',title_fontsize=8)
            ax.set(xlabel=axis_label(key),ylabel='Successful planting levels (%)',ylim=(-2,102))
            save(fig,folder,f'basin_trends_{key}_H{depth:g}')
        else:
            plt.close(fig)
