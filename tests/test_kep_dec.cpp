// tests/test_kep_dec.cpp
#include <cmath>
#include <gtest/gtest.h>
#include <limits>
#include <numbers>
#include <tuple>

#include "dec_to_kep.hpp"
#include "kep_to_dec.hpp"
#include "kepler.hpp"

namespace
{

constexpr double MU = 398600.4418; // км^3/с^2
constexpr double PI = std::numbers::pi;
constexpr double TWO_PI = 2 * PI;
constexpr double ZERO = 0.0;
constexpr double UNIT = 1.0;

// ---------- Допуски ----------
constexpr double EPS = std::numeric_limits<double>::epsilon();
constexpr double DIRECT = 16;
constexpr double CHAIN = 10e3;

constexpr double tol(double scale, double ulps)
{
    return ulps * EPS * scale;
}

double wrap(double x)
{
    return std::remainder(x, TWO_PI);
}

// ---------- Круговая экваториальная орбита ----------
constexpr double CIRC_A = 7000.0;

// ---------- Орбита для проверки перицентра ----------
constexpr double PERI_A = 10000.0;
constexpr double PERI_E = 0.3;
constexpr double PERI_INC = 0.5;
constexpr double PERI_RAAN = 1.0;
constexpr double PERI_ARGP = 0.7;
constexpr double PERI_NU = 0.0; // перицентр

// ---------- Орбита для проверки сохранения энергии и момента ----------
constexpr double CONS_A = 12000.0;
constexpr double CONS_E = 0.2;
constexpr double CONS_INC = 0.9;
constexpr double CONS_RAAN = 2.0;
constexpr double CONS_ARGP = 1.2;
constexpr double CONS_NU = 1.0;

// ---------- Орбита для проверки наклонения ----------
constexpr double INCL_A = 8000.0;
constexpr double INCL_E = 0.1;
constexpr double INCL_INC = 0.8;
constexpr double INCL_RAAN = 0.3;
constexpr double INCL_ARGP = 0.4;
constexpr double INCL_NU = 0.5;

// ---------- Набор орбит для round-trip (невырожденные: e > 0, inc != 0) ----------
const Kepler ORBIT_LEO{7000.0, 0.01, 0.5, 1.0, 0.5, 0.3};
const Kepler ORBIT_MEDIUM{10000.0, 0.3, 1.0, 2.0, 1.5, 2.5};
const Kepler ORBIT_MOLNIYA{26560.0, 0.7, 1.1, 4.0, 3.0, 5.0};
const Kepler ORBIT_GEO{42164.0, 0.05, 0.1, 0.2, 6.0, 1.0};

} // namespace

TEST(KepToDec, CircularEquatorial)
{
    const double vc = std::sqrt(MU / CIRC_A);
    const auto [r, v] = convert(Kepler{CIRC_A, ZERO, ZERO, ZERO, ZERO, ZERO}, MU);

    ASSERT_NEAR(r.x(), CIRC_A, tol(CIRC_A, DIRECT));
    ASSERT_NEAR(r.y(), ZERO, tol(CIRC_A, DIRECT));
    ASSERT_NEAR(r.z(), ZERO, tol(CIRC_A, DIRECT));
    ASSERT_NEAR(v.x(), ZERO, tol(vc, DIRECT));
    ASSERT_NEAR(v.y(), vc, tol(vc, DIRECT));
    ASSERT_NEAR(v.z(), ZERO, tol(vc, DIRECT));
}

TEST(KepToDec, PeriapsisRadiusAndSpeed)
{
    const auto [r, v] = convert(Kepler{PERI_A, PERI_E, PERI_INC, PERI_RAAN, PERI_ARGP, PERI_NU}, MU);

    const double rp = PERI_A * (UNIT - PERI_E);
    const double vp = std::sqrt(MU * (UNIT + PERI_E) / rp);

    ASSERT_NEAR(r.norm(), rp, tol(rp, DIRECT));
    ASSERT_NEAR(v.norm(), vp, tol(vp, DIRECT));
    ASSERT_NEAR(r.dot(v), ZERO, tol(rp * vp, DIRECT)); // в перицентре r ⟂ v
}

TEST(KepToDec, ConservesEnergyAndMomentum)
{
    const auto [r, v] = convert(Kepler{CONS_A, CONS_E, CONS_INC, CONS_RAAN, CONS_ARGP, CONS_NU}, MU);

    const double energy = 0.5 * v.squaredNorm() - MU / r.norm();
    const double energy_exact = -MU / (2 * CONS_A);
    ASSERT_NEAR(energy, energy_exact, tol(MU / r.norm(), DIRECT));

    const double h_exact = std::sqrt(MU * CONS_A * (UNIT - CONS_E * CONS_E));
    ASSERT_NEAR(r.cross(v).norm(), h_exact, tol(h_exact, DIRECT));
}

TEST(KepToDec, InclinationIsAngleOfMomentumToZ)
{
    const auto [r, v] = convert(Kepler{INCL_A, INCL_E, INCL_INC, INCL_RAAN, INCL_ARGP, INCL_NU}, MU);
    const Eigen::Vector3d h = r.cross(v);

    ASSERT_NEAR(std::acos(h.z() / h.norm()), INCL_INC, tol(UNIT, DIRECT));
}

TEST(DecToKep, KnownCircularOrbit)
{
    const Eigen::Vector3d r(CIRC_A, ZERO, ZERO);
    const Eigen::Vector3d v(ZERO, std::sqrt(MU / CIRC_A), ZERO);
    const Kepler k = convert(r, v, MU);

    ASSERT_FALSE(std::isnan(k.e));
    ASSERT_FALSE(std::isnan(k.inc));
    ASSERT_NEAR(k.a, CIRC_A, tol(CIRC_A, DIRECT));
    ASSERT_NEAR(k.e, ZERO, tol(UNIT, DIRECT));
    ASSERT_NEAR(k.inc, ZERO, tol(UNIT, DIRECT));
}

class RoundTrip : public ::testing::TestWithParam<Kepler>
{
};

TEST_P(RoundTrip, KepDecKep)
{
    const Kepler k0 = GetParam();
    const auto [r, v] = convert(k0, MU);
    const Kepler k1 = convert(r, v, MU);

    ASSERT_NEAR(k1.a, k0.a, tol(k0.a, CHAIN));
    ASSERT_NEAR(k1.e, k0.e, tol(UNIT, CHAIN));
    ASSERT_NEAR(wrap(k1.inc - k0.inc), ZERO, tol(PI, CHAIN));
    ASSERT_NEAR(wrap(k1.raan - k0.raan), ZERO, tol(PI, CHAIN));
    ASSERT_NEAR(wrap(k1.argp - k0.argp), ZERO, tol(PI, CHAIN));
    ASSERT_NEAR(wrap(k1.nu - k0.nu), ZERO, tol(PI, CHAIN));
}

TEST_P(RoundTrip, DecKepDec)
{
    const auto [r0, v0] = convert(GetParam(), MU);
    const Kepler k = convert(r0, v0, MU);
    const auto [r1, v1] = convert(k, MU);

    ASSERT_NEAR((r1 - r0).norm(), ZERO, tol(r0.norm(), CHAIN));
    ASSERT_NEAR((v1 - v0).norm(), ZERO, tol(v0.norm(), CHAIN));
}

INSTANTIATE_TEST_SUITE_P(Orbits, RoundTrip, ::testing::Values(ORBIT_LEO, ORBIT_MEDIUM, ORBIT_MOLNIYA, ORBIT_GEO));