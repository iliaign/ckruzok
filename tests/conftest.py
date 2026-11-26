# tests/conftest.py
import numpy as np
import pytest

MU_EARTH = 3.986004418e14  # м^3/с^2

@pytest.fixture
def mu():
    return MU_EARTH

@pytest.fixture
def leo_orbit():
    """Эллиптическая орбита: a=7000 км, e=0.01, наклонение 51.6°."""
    import pycosmos as pc
    return pc.Kepler(
        a=7000e3,
        e=0.01,
        inc=np.deg2rad(51.6),
        raan=np.deg2rad(30.0),
        argp=np.deg2rad(45.0),
        nu=np.deg2rad(10.0),
    )

@pytest.fixture
def eccentric_orbit():
    """Сильно вытянутая орбита для проверки инвариантов."""
    import pycosmos as pc
    return pc.Kepler(
        a=12000e3,
        e=0.4,
        inc=np.deg2rad(63.4),
        raan=np.deg2rad(120.0),
        argp=np.deg2rad(270.0),
        nu=np.deg2rad(0.0),
    )