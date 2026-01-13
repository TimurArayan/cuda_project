#pragma once
#include <cmath>

constexpr double pi = 3.141592653589793;

// геометрия
constexpr double L = 9.1e-2;
constexpr double Rin = 0.9e-3;
constexpr double A0 = pi * Rin * Rin;

// наклон
constexpr double theta = 0;

// кровь
constexpr double rho = 1060.0;
constexpr double c0 = 10.0;
constexpr double beta = 2.0 * rho * c0 * c0 / (Rin * 1.77245385091);
constexpr double Pext = 0.0;

// вязкость
constexpr double mu = 3.5e-3;
constexpr double KR = 8.0 * pi * mu / rho;

// Windkessel
constexpr double R1 = rho * c0 / A0;
constexpr double R2 = 474.2 * 1.33322e8 - R1;
constexpr double C  = 0.37e-2 * 7.5006e-9;
constexpr double P_venous = 0.0;

// численные параметры и параметры сетки
constexpr double CFL = 1;

constexpr int Nx = 50000;
constexpr double dx = L / (Nx - 1);

constexpr double t0 = 0;
constexpr double t_end = 0.8;
