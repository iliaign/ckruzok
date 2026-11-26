# tests/test_plots.py
import os
import numpy as np
import pytest
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pycosmos as pc

OUT = os.path.join(os.path.dirname(__file__), "artifacts")
os.makedirs(OUT, exist_ok=True)

@pytest.mark.parametrize("fixture_name,label",
                         [("leo_orbit", "LEO e=0.01"), ("eccentric_orbit", "e=0.4")])
def test_plot_invariants(request, fixture_name, label, mu):
    kep = request.getfixturevalue(fixture_name)
    r0, v0 = pc.kep_to_dec(kep, mu)

    T = 2 * np.pi * np.sqrt(kep.a**3 / mu)
    t = np.linspace(0.0, T, 800)

    eps, hx, hy, hz, a, e = [], [], [], [], [], []
    inc, raan, argp, nu = [], [], [], []

    eps0 = 0.5 * np.dot(v0, v0) - mu / np.linalg.norm(r0)
    h0 = np.cross(r0, v0)

    for ti in t:
        r, v = pc.predict(r0, v0, 0.0, ti, mu)
        eps.append(0.5 * np.dot(v, v) - mu / np.linalg.norm(r))
        h = np.cross(r, v)
        hx.append(h[0]); hy.append(h[1]); hz.append(h[2])
        k = pc.dec_to_kep(r, v, mu)
        a.append(k.a); e.append(k.e)
        inc.append(k.inc); raan.append(k.raan)
        argp.append(k.argp); nu.append(k.nu)

    t_norm = t / T
    fig, ax = plt.subplots(3, 2, figsize=(12, 10), sharex=True)
    fig.suptitle(f"Invariants & elements — {label}")

    ax[0, 0].plot(t_norm, (np.array(eps) - eps0) / abs(eps0))
    ax[0, 0].set_ylabel("Δε/|ε₀|"); ax[0, 0].set_title("Energy drift")

    ax[0, 1].plot(t_norm, np.array(hx) - h0[0], label="hx")
    ax[0, 1].plot(t_norm, np.array(hy) - h0[1], label="hy")
    ax[0, 1].plot(t_norm, np.array(hz) - h0[2], label="hz")
    ax[0, 1].set_title("Angular momentum drift"); ax[0, 1].legend()

    ax[1, 0].plot(t_norm, a); ax[1, 0].set_ylabel("a [m]"); ax[1, 0].set_title("Semi-major axis")
    ax[1, 1].plot(t_norm, e); ax[1, 1].set_ylabel("e"); ax[1, 1].set_title("Eccentricity")

    ax[2, 0].plot(t_norm, np.rad2deg(inc), label="inc")
    ax[2, 0].plot(t_norm, np.rad2deg(raan), label="raan")
    ax[2, 1].plot(t_norm, np.rad2deg(argp), label="argp")
    ax[2, 1].plot(t_norm, np.unwrap(nu), label="nu (unwrapped)")
    ax[2, 0].set_title("Inclination / RAAN [deg]"); ax[2, 0].legend()
    ax[2, 1].set_title("argp / nu [rad]"); ax[2, 1].legend()

    for a_ in ax.flat:
        a_.grid(True)
        a_.set_xlabel("t / T")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, f"invariants_{fixture_name}.png"), dpi=130)
    plt.close(fig)