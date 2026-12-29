import numpy as np
import pytest
import catwoman


def make_params(**changes):
    params = catwoman.TransitParams()
    values = dict(t0=0., per=3., a=8., inc=88., ecc=0., w=90., rp=0.1, rp2=0.12, phi=30.,
                  limb_dark='quadratic', u=[0.3, 0.2])
    values.update(changes)
    for name, value in values.items():
        setattr(params, name, value)
    return params


@pytest.mark.parametrize('first, u_first', [('uniform', None), ('linear', [0.1])])
def test_change_limb_darkening(first, u_first):
    t = np.linspace(-0.2, 0.2, 101)
    params = make_params(limb_dark=first, u=u_first)
    model = catwoman.TransitModel(params, t)
    params.limb_dark, params.u = 'nonlinear', [0.5, -0.3, 0.9, -0.3]
    flux = model.light_curve(params)
    assert flux == pytest.approx(catwoman.TransitModel(params, t).light_curve(params), abs=1e-14)
