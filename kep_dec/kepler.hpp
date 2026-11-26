#pragma once

struct Kepler
{
    double a{};
    double e{};
    double inc{};
    double raan{};
    double argp{};
    double nu{};

    Kepler() = default;
    Kepler(double a, double e, double inc, double raan, double argp, double nu)
        : a(a), e(e), inc(inc), raan(raan), argp(argp), nu(nu)
    {
    }
};