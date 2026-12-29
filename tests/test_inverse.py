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


def test_inverse():
    t = np.linspace(-0.2, 0.2, 101)
    params = make_params()
    flux = catwoman.TransitModel(params, t).light_curve(params)
    inverse = make_params(rp=-0.1, rp2=-0.12)
    for model in (catwoman.TransitModel(inverse, t), catwoman.TransitModel(params, t)):
        for _ in range(2):
            assert model.light_curve(inverse) == pytest.approx(2. - flux, abs=2e-6)
            assert (inverse.rp, inverse.rp2) == (-0.1, -0.12)


def test_radii_of_different_sign():
    with pytest.raises(ValueError, match='same sign'):
        catwoman.TransitModel(make_params(rp=-0.1), np.array([0.]))
