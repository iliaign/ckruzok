import os
import numpy as np
import pytest
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pycosmos as pc

OUT = os.path.join(os.path.dirname(__file__), "artifacts")
os.makedirs(OUT, exist_ok=True)


def specific_energy(r, v, mu):
    """Удельная энергия ε = v²/2 − μ/r."""
    return 0.5 * np.dot(v, v) - mu / np.linalg.norm(r)


def specific_angular_momentum(r, v):
    """Удельный момент h = r × v."""
    return np.cross(r, v)


@pytest.mark.parametrize("orbit_fixture,label",
                         [("leo_orbit", "LEO e=0.01"),
                          ("eccentric_orbit", "e=0.4")])
def test_invariants_conserved(request, orbit_fixture, label, mu):
    kep = request.getfixturevalue(orbit_fixture)

    r0, v0 = pc.kep_to_dec(kep, mu)
    eps0 = specific_energy(r0, v0, mu)
    h0 = specific_angular_momentum(r0, v0)
    h0_norm = np.linalg.norm(h0)

    T = 2 * np.pi * np.sqrt(kep.a**3 / mu)
    times = np.linspace(0.0, T, 500)

    eps_rel_err = []
    h_rel_err = []
    hx_err, hy_err, hz_err = [], [], []

    for t in times:
        r, v = pc.predict(r0, v0, 0.0, t, mu)
        eps = specific_energy(r, v, mu)
        h = specific_angular_momentum(r, v)

        eps_rel_err.append(abs(eps - eps0) / abs(eps0))
        h_rel_err.append(np.linalg.norm(h - h0) / h0_norm)
        hx_err.append(h[0] - h0[0])
        hy_err.append(h[1] - h0[1])
        hz_err.append(h[2] - h0[2])

    eps_rel_err = np.asarray(eps_rel_err)
    h_rel_err = np.asarray(h_rel_err)

    assert eps_rel_err.max() < 1e-8, f"energy drift = {eps_rel_err.max():.3e}"
    assert h_rel_err.max() < 1e-8, f"momentum drift = {h_rel_err.max():.3e}"

    # --- графики ---
    t_norm = times / T

    fig, ax = plt.subplots(2, 1, figsize=(10, 8), sharex=True)
    fig.suptitle(f"Invariants drift — {label}")

    ax[0].plot(t_norm, eps_rel_err)
    ax[0].set_ylabel("|Δε| / |ε₀|")
    ax[0].set_title("Relative energy drift")
    ax[0].set_yscale("log")

    ax[1].plot(t_norm, h_rel_err, label="|Δh| / |h₀|")
    ax[1].plot(t_norm, np.abs(hx_err) / h0_norm, "--", label="|Δhx| / |h₀|")
    ax[1].plot(t_norm, np.abs(hy_err) / h0_norm, "--", label="|Δhy| / |h₀|")
    ax[1].plot(t_norm, np.abs(hz_err) / h0_norm, "--", label="|Δhz| / |h₀|")
    ax[1].set_ylabel("relative drift")
    ax[1].set_xlabel("t / T")
    ax[1].set_title("Relative angular momentum drift")
    ax[1].set_yscale("log")
    ax[1].legend()

    for a_ in ax:
        a_.grid(True, which="both", alpha=0.3)

    fig.tight_layout()
    fig.savefig(os.path.join(OUT, f"invariants_{orbit_fixture}.png"), dpi=130)
    plt.close(fig)