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


def test_true_anomaly():
    t = np.linspace(-0.2, 0.2, 101)
    params = make_params()
    f = catwoman.TransitModel(params, t).get_true_anomaly()
    assert np.sin(f) == pytest.approx(np.sin(2*np.pi*t/3.), abs=1e-12)
