"""Fixed-depth basin volume scans using the standard continuation-axis schema."""
from model.basin_config import job_schema as basin_schema
from model.continuation_config import job_schema as continuation_schema, parse_job


def job_schema():
    schema = basin_schema()
    source = continuation_schema(1)
    for key in ('depth_count','depths','x_parameter','x_min','x_max','x_resolution'):
        schema[key] = dict(source[key])
    schema['depth_count']['options'] = ['1', '2', '4']
    schema['x_resolution'].update(default=20, description='Number of intervals; evaluates resolution + 1 parameter values.')
    schema['basin_backend']['default'] = 'reference'  # measured faster on the user's Windows test
    schema['basin_S_max']['description'] = '0: choose one common ceiling over all parameter values and depths.'
    from model.parameter_metadata import CONTINUATION_PARAMETERS
    schema['basin_sampling_mode']['options'].insert(0,'nitrogen')
    schema['basin_sampling_mode']['default']='nitrogen'
    schema['basin_samples']['default']=64
    schema['x_max']['default']=400.
    schema.update(
        comparison_parameter=dict(type='choice',default='None',options=['None','response_type',*[k for k in CONTINUATION_PARAMETERS if k!='N_wc']]),
        comparison_values=dict(type='string',default=''),
        map_depth_min=dict(type='float',default=2.,min=.001),
        map_depth_max=dict(type='float',default=6.,min=.001),
        map_depth_points=dict(type='integer',default=9,min=2,max=201),
        critical_steps=dict(type='integer',default=7,min=0,max=16))
    return schema


def parse_scan(values):
    p, depths, axes, _ = parse_job(values, 1)
    axis = axes[0]
    if p.N_wc <= 0 or (axis.name == 'N_wc' and axis.low <= 0):
        raise ValueError('A 3D basin-volume scan requires positive N_wc throughout the range.')
    if values.get('basin_sampling_mode')=='nitrogen':
        if axis.name!='N_wc':
            raise ValueError('Select nitrogen inventory for the nitrogen scan.')
        if float(values.get('map_depth_min',2))>=float(values.get('map_depth_max',6)):
            raise ValueError('Map depth maximum must exceed minimum.')
        comparison_cases(p,values)
    return p, depths, axis


def comparison_cases(p,v):
    import math
    from model.response_type import comparison_case
    key=v.get('comparison_parameter','None')
    if key=='None':
        return [(None,p)]
    if key not in job_schema()['comparison_parameter']['options']:
        raise ValueError('Choose a comparison parameter other than nitrogen or depth.')
    vals=[float(s) for s in str(v.get('comparison_values','')).split(',') if s.strip()]
    if not vals or len(set(vals))!=len(vals) or not all(map(math.isfinite,vals)):
        raise ValueError('Enter distinct, finite comparison values separated by commas.')
    return [(x,comparison_case(p,key,x)) for x in vals]
