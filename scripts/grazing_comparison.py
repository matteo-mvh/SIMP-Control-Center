"""Compare seagrass persistence at fixed, sampled environmental conditions."""
import numpy as np


def render(folder, v, rows):
    import matplotlib.pyplot as plt
    from scripts.seagrass_plots import axis_label, save, _context, _style

    curves = [r for r in rows if r['kind']=='curve' and r['metric']=='persistence']
    styles = [('Linear','#255c96','-'), ('Saturating','#c35513','--'),
              ('Sigmoidal','#007d69',':')]
    for key in dict.fromkeys(r['focal'] for r in curves):
        data = {(r['formulation'], _context(r), float(r['x'])):
                (float(r['lower']) if float(r['lower'])==float(r['upper']) else np.nan)
                for r in curves if r['focal']==key}
        forms = {f for f,c,x in data}
        if len(forms)<2:
            continue
        xs = sorted({x for f,c,x in data})
        cs = sorted({c for f,c,x in data if c is not None}) or [None]
        context = v.get('context_axis')
        def fixed(axis, values):
            if axis=='H':
                return min(values,key=lambda x: abs(x-4))
            return values[len(values)//2]

        c0, x0 = fixed(context,cs) if cs[0] is not None else None, fixed(key,xs)
        panels = [(key,xs,context,c0)]
        if len(cs)>1:
            panels.append((context,cs,key,x0))
        fig,axes = plt.subplots(1,len(panels),figsize=(4.5*len(panels)+.55,3.35),
                                sharey=True,squeeze=False)
        for j,(axis,ticks,other,value) in enumerate(panels):
            ax=axes[0,j]
            _style(ax)
            for name,color,style in styles:
                form = f'Quadratic P / {name} M'
                if form not in forms:
                    continue
                points = [(c0,x) for x in xs] if j==0 else [(c,x0) for c in cs]
                y = [100*data.get((form,c,x),np.nan) for c,x in points]
                ax.plot(ticks,y,style,color=color,lw=2.1,label=name,
                        marker='o',ms=2.6 if len(ticks)<35 else 0)
            ax.set(ylim=(-2,102),yticks=range(0,101,20),xlabel=axis_label(axis))
            ax.margins(x=.018)
            ax.tick_params(labelsize=9)
            if value is not None:
                title = {'H':f'Depth = {value:g} m',
                         'N_wc':rf'Nitrogen inventory = {value:g} mmol N m$^{{-2}}$'}.get(
                             other,f'{axis_label(other)} = {value:g}')
                ax.text(.5,1.05,title,transform=ax.transAxes,ha='center',fontsize=10)
        axes[0,0].set_ylabel('Parameter sets with persistence (%)')
        fig.subplots_adjust(left=.095 if len(panels)>1 else .15,right=.98,
                            top=.76,bottom=.18,wspace=.10)
        fig.legend(*axes[0,0].get_legend_handles_labels(),loc='upper center',
                   ncol=3,frameon=False,fontsize=9,handlelength=3)
        save(fig,folder,'grazing_persistence_'+key)
