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


@pytest.mark.parametrize('u', [None, [], np.array([])])
def test_uniform(u):
    params = make_params(limb_dark='uniform', u=u, rp2=0.1, inc=90.)
    flux = catwoman.TransitModel(params, np.array([0.01])).light_curve(params)
    assert flux[0] == pytest.approx(0.99, abs=1e-8)


def test_uniform_with_coefficients():
    with pytest.raises(Exception, match='Incorrect number'):
        catwoman.TransitModel(make_params(limb_dark='uniform', u=[0.1]), np.array([0.01]))
