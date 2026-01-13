#include "boundary.h"
#include "physics.h"
#include "parameters.h"
#include <algorithm>
#include <cmath>

void inlet_from_pressure(
    const double* U_int,
    double Pin,
    double* ghostL
){
    double A_int = std::max(U_int[0], 1e-12);
    double Q_int = U_int[1];

    double u_int, c_int;
    wave_speed(A_int, Q_int, u_int, c_int);

    // приходящая характеристика (ТОЧНО как в Python)
    double Wminus = u_int - 4.0 * c_int;

    // давление -> площадь
    double A_in =
        std::pow(std::sqrt(A0) + (Pin - Pext) / beta, 2.0);
    A_in = std::max(A_in, 1e-12);

    // скорость волны на входе — ТОЧНО ТАК ЖЕ
    double c_in = std::sqrt((beta / (2.0 * rho)) * std::sqrt(A_in));

    // восстановление скорости
    double u_in = Wminus + 4.0 * c_in;

    ghostL[0] = A_in;
    ghostL[1] = A_in * u_in;
}



void outlet_windkessel_rhs(
    const double* U_int,
    double Pc,
    double* ghostR,
    double& dPc_dt
){
    double A = std::max(U_int[0], 1e-12);
    double Q = U_int[1];

    double u, c;
    wave_speed(A, Q, u, c);
    double Wplus = u + 4.0 * c;

    dPc_dt = (Q - (Pc - P_venous) / R2) / C;

    for(int it = 0; it < 5; ++it){
        double uA, cA;
        wave_speed(A, 0.0, uA, cA);

        double Qg = A * (Wplus - 4.0 * cA);
        double F = P_of_A(A) - Pc - R1 * Qg;

        double eps = 1e-8 * A;
        double Ae = A + eps;

        double ue, ce;
        wave_speed(Ae, 0.0, ue, ce);
        double Qe = Ae * (Wplus - 4.0 * ce);
        double Fe = P_of_A(Ae) - Pc - R1 * Qe;

        double dF = (Fe - F) / eps;
        A -= F / dF;
        A = std::max(A, 1e-12);
    }

    double uo, co;
    wave_speed(A, 0.0, uo, co);

    ghostR[0] = A;
    ghostR[1] = A * (Wplus - 4.0 * co);
}
