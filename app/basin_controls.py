"""Enable only settings relevant to the selected basin analysis."""
from tkinter import ttk


def bind_mode(controls, widgets):
    def refresh(*_):
        mode = controls['basin_sampling_mode'].get()
        if mode=='nitrogen' and controls['x_parameter'].get()!='N_wc':
            controls['x_parameter'].set('N_wc')
        for names,enabled in (
            (('x_parameter',),mode!='nitrogen'),
            (('comparison_parameter','map_depth_min','map_depth_max','map_depth_points','critical_steps'),mode=='nitrogen'),
            (('comparison_values',),mode=='nitrogen' and controls['comparison_parameter'].get()!='None'),
            (('planting_max',),mode in ('nitrogen','restoration')),
            (('harvest_nitrogen','planting_steps','removal_max','removal_steps'),mode=='restoration'),
            (('basin_samples','basin_S_max','basin_seed'),mode!='restoration'),
            (('basin_manifold_timeout','basin_manifold_resolution','basin_manifold_audit'),mode=='hybrid'),
            (('basin_boundary_budget','basin_boundary_depth'),mode in ('hybrid','adaptive')),
            (('basin_compare_reference',),controls['basin_backend'].get()=='fast'),
        ):
            for key in names:
                if key in widgets:
                    widget = widgets[key]
                    state = 'readonly' if isinstance(widget,ttk.Combobox) else 'normal'
                    widget.configure(state=state if enabled else 'disabled')
    for key in ('basin_sampling_mode','basin_backend'):
        controls[key].trace_add('write',refresh)
    if 'comparison_parameter' in controls:
        def change(*_):
            k=controls['comparison_parameter'].get()
            controls['comparison_values'].set('0, 1, 2' if k=='response_type' else controls[k].get() if k in controls else '')
            refresh()
        controls['comparison_parameter'].trace_add('write',change)
    refresh()
