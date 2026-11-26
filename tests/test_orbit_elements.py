# tests/test_orbit_elements.py
import numpy as np
import pytest
import pycosmos as pc

def test_orbit_elements_evolution(leo_orbit, mu):
    """a и e должны быть постоянны, углы — предсказуемо меняться."""
    kep = leo_orbit
    r0, v0 = pc.kep_to_dec(kep, mu)

    T = 2 * np.pi * np.sqrt(kep.a**3 / mu)
    times = np.linspace(0.0, T, 300)

    a_hist, e_hist = [], []
    inc_hist, raan_hist, argp_hist, nu_hist = [], [], [], []

    for t in times:
        r, v = pc.predict(r0, v0, 0.0, t, mu)
        k = pc.dec_to_kep(r, v, mu)

        a_hist.append(k.a)
        e_hist.append(k.e)
        inc_hist.append(k.inc)
        raan_hist.append(k.raan)
        argp_hist.append(k.argp)
        nu_hist.append(k.nu)

    a_hist = np.asarray(a_hist)
    e_hist = np.asarray(e_hist)

    np.testing.assert_allclose(a_hist, kep.a, rtol=1e-8)
    np.testing.assert_allclose(e_hist, kep.e, rtol=1e-7, atol=1e-10)

    np.testing.assert_allclose(inc_hist, kep.inc, rtol=1e-8, atol=1e-10)
    np.testing.assert_allclose(raan_hist, kep.raan, rtol=1e-8, atol=1e-10)

    nu_unwrapped = np.unwrap(np.asarray(nu_hist))
    assert abs(nu_unwrapped[-1] - nu_unwrapped[0] - 2 * np.pi) < 0.2