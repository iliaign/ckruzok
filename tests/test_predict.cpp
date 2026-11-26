
#include <cmath>
#include <gtest/gtest.h>
#include <limits>
#include <numbers>
#include <tuple>

#include <Eigen/Dense>

#include "ean_mean.hpp"
#include "ecsrt_v_ist.hpp"
#include "ist_v_ecrt.hpp"
#include "mean_motion.hpp"
#include "predict.hpp"
#include "solve_kepler.hpp"

namespace
{

constexpr double MU = 398600.4418; // км^3/с^2
constexpr double PI = std::numbers::pi;
constexpr double TWO_PI = 2.0 * PI;

constexpr double ZERO = 0.0;
constexpr double UNIT = 1.0;

// ---------- Допуски ----------

constexpr double EPS = std::numeric_limits<double>::epsilon();
constexpr double DIRECT = 16.0;
constexpr double CHAIN = 10e3;

constexpr double tol(double scale, double ulps)
{
    return ulps * EPS * scale;
}

// ---------- Параметры круговой орбиты ----------

constexpr double CIRC_RADIUS = 7000.0;

const double CIRC_SPEED = std::sqrt(MU / CIRC_RADIUS);
const double CIRC_MEAN_MOTION = std::sqrt(MU / (CIRC_RADIUS * CIRC_RADIUS * CIRC_RADIUS));

const double CIRC_PERIOD = TWO_PI / CIRC_MEAN_MOTION;

// ---------- Параметры проверки аномалий ----------

constexpr double ECCENTRICITY = 0.5;
constexpr double ECCENTRIC_ANOMALY = 1.0;
constexpr double TRUE_ANOMALY = 1.0;

// ---------- Параметры решения уравнения Кеплера ----------

constexpr double MEAN_ANOMALY = 1.0;
constexpr double KEPLER_ECCENTRICITY = 0.6;

// ---------- Начальное состояние для predict ----------

const Eigen::Vector3d R0(CIRC_RADIUS, ZERO, ZERO);
const Eigen::Vector3d V0(ZERO, CIRC_SPEED, ZERO);

} // namespace

// --------------------------------------------------
// ean_mean
// --------------------------------------------------

TEST(PredictLib, EanMeanCircularOrbit)
{
    ASSERT_NEAR(ean_mean(ECCENTRIC_ANOMALY, ZERO), ECCENTRIC_ANOMALY, tol(PI, DIRECT));
}

TEST(PredictLib, EanMeanKnownValue)
{
    const double expected = ECCENTRIC_ANOMALY - ECCENTRICITY * std::sin(ECCENTRIC_ANOMALY);

    ASSERT_NEAR(ean_mean(ECCENTRIC_ANOMALY, ECCENTRICITY), expected, tol(PI, DIRECT));
}

// --------------------------------------------------
// ecsrt_v_ist
// --------------------------------------------------

TEST(PredictLib, EcsrtVIstCircularOrbit)
{
    ASSERT_NEAR(ecsrt_v_ist(ECCENTRIC_ANOMALY, ZERO), ECCENTRIC_ANOMALY, tol(PI, DIRECT));
}

TEST(PredictLib, EcsrtVIstKnownValue)
{
    const double expected =
        TWO_PI * ZERO + 2.0 * std::atan2(std::sqrt(UNIT + ECCENTRICITY) * std::sin(ECCENTRIC_ANOMALY / 2.0),
                                         std::sqrt(UNIT - ECCENTRICITY) * std::cos(ECCENTRIC_ANOMALY / 2.0));

    ASSERT_NEAR(ecsrt_v_ist(ECCENTRIC_ANOMALY, ECCENTRICITY), expected, tol(PI, DIRECT));
}

// --------------------------------------------------
// ist_v_ecrt
// --------------------------------------------------

TEST(PredictLib, IstVEcrtCircularOrbit)
{
    ASSERT_NEAR(ist_v_ecrt(TRUE_ANOMALY, ZERO), TRUE_ANOMALY, tol(PI, DIRECT));
}

TEST(PredictLib, IstVEcrtKnownValue)
{
    const double expected = 2.0 * std::atan2(std::sqrt(UNIT - ECCENTRICITY) * std::sin(TRUE_ANOMALY / 2.0),
                                             std::sqrt(UNIT + ECCENTRICITY) * std::cos(TRUE_ANOMALY / 2.0));

    ASSERT_NEAR(ist_v_ecrt(TRUE_ANOMALY, ECCENTRICITY), expected, tol(PI, DIRECT));
}

// --------------------------------------------------
// mean_motion
// --------------------------------------------------

TEST(PredictLib, MeanMotionKnownValue)
{
    const double expected = std::sqrt(MU / std::pow(CIRC_RADIUS, 3));

    ASSERT_NEAR(mean_motion(CIRC_RADIUS, MU), expected, tol(CIRC_MEAN_MOTION, DIRECT));
}

// --------------------------------------------------
// solve_kepler
// --------------------------------------------------

TEST(PredictLib, SolveKeplerCircularOrbit)
{
    ASSERT_NEAR(solve_kepler(MEAN_ANOMALY, ZERO), MEAN_ANOMALY, tol(PI, DIRECT));
}

TEST(PredictLib, SolveKeplerSatisfiesEquation)
{
    const double E = solve_kepler(MEAN_ANOMALY, KEPLER_ECCENTRICITY);

    const double residual = E - KEPLER_ECCENTRICITY * std::sin(E) - MEAN_ANOMALY;

    ASSERT_NEAR(residual, ZERO, tol(PI, DIRECT));
}

// --------------------------------------------------
// predict
// --------------------------------------------------

TEST(PredictLib, PredictZeroTimeStep)
{
    const auto [r, v] = predict(R0, V0, ZERO, ZERO, MU);

    ASSERT_NEAR((r - R0).norm(), ZERO, tol(R0.norm(), DIRECT));

    ASSERT_NEAR((v - V0).norm(), ZERO, tol(V0.norm(), DIRECT));
}

TEST(PredictLib, PredictCircularOrbitQuarterPeriod)
{
    const auto [r, v] = predict(R0, V0, ZERO, CIRC_PERIOD / 4.0, MU);

    const Eigen::Vector3d expected_r(ZERO, CIRC_RADIUS, ZERO);
    const Eigen::Vector3d expected_v(-CIRC_SPEED, ZERO, ZERO);

    ASSERT_NEAR((r - expected_r).norm(), ZERO, tol(CIRC_RADIUS, CHAIN));

    ASSERT_NEAR((v - expected_v).norm(), ZERO, tol(CIRC_SPEED, CHAIN));
}

TEST(PredictLib, PredictCircularOrbitPreservesRadius)
{
    const auto [r, v] = predict(R0, V0, ZERO, CIRC_PERIOD / 4.0, MU);

    ASSERT_NEAR(r.norm(), CIRC_RADIUS, tol(CIRC_RADIUS, CHAIN));

    ASSERT_NEAR(v.norm(), CIRC_SPEED, tol(CIRC_SPEED, CHAIN));
}

TEST(PredictLib, PredictOnePeriodReturnsInitialState)
{
    const auto [r, v] = predict(R0, V0, ZERO, CIRC_PERIOD, MU);

    ASSERT_NEAR((r - R0).norm(), ZERO, tol(CIRC_RADIUS, CHAIN));

    ASSERT_NEAR((v - V0).norm(), ZERO, tol(CIRC_SPEED, CHAIN));
}

TEST(PredictLib, PredictConservesEnergy)
{
    const auto [r, v] = predict(R0, V0, ZERO, CIRC_PERIOD / 4.0, MU);

    const double energy_initial = 0.5 * V0.squaredNorm() - MU / R0.norm();

    const double energy_final = 0.5 * v.squaredNorm() - MU / r.norm();

    const double energy_scale = 0.5 * V0.squaredNorm() + MU / R0.norm();

    ASSERT_NEAR(energy_final, energy_initial, tol(energy_scale, CHAIN));
}

TEST(PredictLib, PredictConservesAngularMomentum)
{
    const auto [r, v] = predict(R0, V0, ZERO, CIRC_PERIOD / 4.0, MU);

    const Eigen::Vector3d h_initial = R0.cross(V0);
    const Eigen::Vector3d h_final = r.cross(v);

    ASSERT_NEAR((h_final - h_initial).norm(), ZERO, tol(h_initial.norm(), CHAIN));
}
