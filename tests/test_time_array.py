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


def test_layout_and_type_of_times():
    t = np.linspace(-0.2, 0.2, 101)
    params = make_params()
    expected = catwoman.TransitModel(params, t).light_curve(params)
    for times in (np.column_stack([t, t])[:, 0], t.astype('>f8')):
        assert catwoman.TransitModel(params, times).light_curve(params) == pytest.approx(expected, abs=1e-14)
    assert catwoman.TransitModel(params, t[::-1]).light_curve(params) == pytest.approx(expected[::-1], abs=1e-14)
    days = np.arange(-3, 4)
    assert (catwoman.TransitModel(params, days).light_curve(params) ==
            pytest.approx(catwoman.TransitModel(params, days.astype(float)).light_curve(params), abs=1e-14))
    # single precision used to crash Python or to hang
    single = catwoman.TransitModel(params, t.astype('f4')).light_curve(params)
    assert single == pytest.approx(expected, abs=1e-5)
