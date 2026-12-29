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


@pytest.mark.parametrize('law, u', [('quadratic', [0.3, 0.2]), ('nonlinear', [0.3, 0.2, 0.1, 0.1]), ('power2', [0.6, 0.7])])
def test_calc_err(law, u):
    model = catwoman.TransitModel(make_params(limb_dark=law, u=u), np.linspace(-0.2, 0.2, 11))
    assert 0.5 < model.calc_err() <= 1.1
