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


@pytest.mark.parametrize('rp', [0.003, 0.009, 0.012, 0.02])
def test_small_planets(rp):
    t = np.linspace(-0.2, 0.2, 200)
    params = make_params(rp=rp, rp2=1.1*rp)
    flux = catwoman.TransitModel(params, t).light_curve(params)
    fine = catwoman.TransitModel(params, t, fac=1e-3).light_curve(params)
    assert flux == pytest.approx(fine, abs=1.5e-6)
