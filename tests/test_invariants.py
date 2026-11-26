# tests/test_invariants.py
import numpy as np
import pytest
import pycosmos as pc

def specific_energy(r, v, mu):
    """Удельная энергия ε = v²/2 − μ/r."""
    return 0.5 * np.dot(v, v) - mu / np.linalg.norm(r)

def specific_angular_momentum(r, v):
    """Удельный момент h = r × v."""
    return np.cross(r, v)

@pytest.mark.parametrize("orbit_fixture", ["leo_orbit", "eccentric_orbit"])
def test_invariants_conserved(request, orbit_fixture, mu):
    kep = request.getfixturevalue(orbit_fixture)

    r0, v0 = pc.kep_to_dec(kep, mu)
    eps0 = specific_energy(r0, v0, mu)
    h0 = specific_angular_momentum(r0, v0)
    h0_norm = np.linalg.norm(h0)

    T = 2 * np.pi * np.sqrt(kep.a**3 / mu)
    times = np.linspace(0.0, T, 500)

    eps_rel_err = []
    h_rel_err = []
    for t in times:
        r, v = pc.predict(r0, v0, 0.0, t, mu)
        eps = specific_energy(r, v, mu)
        h = specific_angular_momentum(r, v)

        eps_rel_err.append(abs(eps - eps0) / abs(eps0))
        h_rel_err.append(np.linalg.norm(h - h0) / h0_norm)

    eps_rel_err = np.asarray(eps_rel_err)
    h_rel_err = np.asarray(h_rel_err)

    assert eps_rel_err.max() < 1e-8, f"energy drift = {eps_rel_err.max():.3e}"
    assert h_rel_err.max() < 1e-8, f"momentum drift = {h_rel_err.max():.3e}"