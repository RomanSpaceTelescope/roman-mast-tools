import numpy as np
import pytest

pytest.importorskip('roman_gdps_optical_model')
import roman_gdps as g


def test_trace_one_source():
    m = g.load_model(n_wl=10)
    ptg = dict(ptg_ra=10.0, ptg_dec=0.0, ptg_pa=0.0, va_scale=1.0)
    t = g.trace_sources(m, [10.0], [0.0], ptg, orders=['0', '1'])
    assert len(t) == 20 and set(t['order']) == {'0', '1'}
    assert np.allclose(t['wavelength'][:10], np.linspace(0.9, 2.0, 10))
    assert np.all(np.isfinite(t['x_sca'])) and np.all(np.isfinite(t['y_sca']))
