"""The user N2 range refers to the brighter doublet member, not total NII."""
import numpy as np
from nirspec_ninja.line_fitting import load_lines,prism_config
from nirspec_ninja.line_fitting.nii import constrain_nii,restore_shapes,shape_metadata


def test_pp04_range_maps_to_total_blend_fraction():
    lines=load_lines();config,info=constrain_nii(prism_config(1.,lines=lines),lines)
    parameter=next(p for p in config.shape_parameters if p.name=='NII_fraction')
    np.testing.assert_allclose([parameter.lower,parameter.upper],[.0033187731211083006,.39917828422554463])
    assert np.isclose(info['brighter_to_fainter_doublet_ratio'],3.071)
    line=next(l for l in lines if l.name=='Halpha_NII_total')
    for log,fraction in zip([-2.6,-.3],[parameter.lower,parameter.upper]):
        weights=np.array(line.weights)*fraction
        weights[line.complement_index]+=1-fraction
        np.testing.assert_allclose(weights[2]/weights[1],10**log)
        np.testing.assert_allclose(weights[2]/weights[0],3.071)
        np.testing.assert_allclose(weights.sum(),1.)


def test_saved_shapes_restore_new_bounds_without_changing_legacy_results():
    lines=load_lines();legacy=prism_config(1.,lines=lines)
    config,_=constrain_nii(legacy,lines)
    restored=restore_shapes(legacy,{'shape_parameters':shape_metadata(config)})
    assert restored.shape_parameters==config.shape_parameters
    assert restore_shapes(legacy,{}).shape_parameters==legacy.shape_parameters


def test_jacobian_stays_inside_physical_fraction_bounds():
    from nirspec_ninja.line_fitting import Line,FitConfig,LineFitter,GaussianResponse,ShapeParameter
    edge=np.linspace(1.02,1.36,101);wave=(edge[1:]+edge[:-1])/2
    line=Line('blend',(.64,.65,.66),(1.,0.,3.),group=0,weight_mode='fraction',
              weight_parameter='NII_fraction',complement_index=1)
    config=FitConfig(redshift=.8,continuum_knots_um=np.linspace(wave.min(),wave.max(),5),
        shape_parameters=(ShapeParameter('NII_fraction',.15,0.,1.),))
    model=LineFitter(wave,np.column_stack([edge[:-1],edge[1:]]),np.ones(len(wave)),
        np.ones(len(wave))*.1,np.ones(len(wave),bool),lines=[line],response=GaussianResponse(100.),config=config)
    p=np.r_[np.ones(model.nc),1.,model.nonlin0]
    p[model.parameter_names.index('NII_fraction')]=1-1e-12
    assert np.isfinite(model.jacobian(p,model.f)).all()
