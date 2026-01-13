#include "initial_condition.h"
#include "parameters.h"
#include "pin.h"
#include "physics.h"
#include <cmath>
#include <vector>
#include <algorithm>


// ---- интеграция давления ----
static void integrate_pressure(
    double Q,
    const double* x,
    int Nx,
    std::vector<double>& P
)
{
    P[0] = Pin(0.0);

    for (int i = 1; i < Nx; ++i) {
        double dx = x[i] - x[i - 1];
        double A  = std::max(A_from_P(P[i - 1]), 1e-12);

        double dPdx =
            rho * (-KR * Q / (A * A) + 9.81 * std::sin(theta));

        P[i] = P[i - 1] + dPdx * dx;
    }
}

// ---- основная функция ----
void compute_initial_conditions(
    const double* x,
    int Nx,
    double* U,
    double& Pc
)
{
    std::vector<double> P(Nx);

    // --- начальная догадка (как в Python) ---
    double Pin0 = Pin(0.0);
    double Q = Pin0 / (R1 + R2);
    Pc = Pin0;

    // --- простой Newton (5 итераций, как у тебя) ---
    for (int it = 0; it < 20; ++it) {
        integrate_pressure(Q, x, Nx, P);

        double F1 = Q - (Pc - P_venous) / R2;
        double F2 = P.back() - (Pc + R1 * Q);

        // численные производные
        double eps = 1e-6 * std::max(1.0, std::abs(Q));

        double Qe = Q + eps;
        std::vector<double> Pe(Nx);
        integrate_pressure(Qe, x, Nx, Pe);

        double F1e = Qe - (Pc - P_venous) / R2;
        double F2e = Pe.back() - (Pc + R1 * Qe);

        double dF1dQ = (F1e - F1) / eps;
        double dF2dQ = (F2e - F2) / eps;

        double dF1dPc = -1.0 / R2;
        double dF2dPc = -1.0;

        // решаем 2×2
        double det = dF1dQ * dF2dPc - dF1dPc * dF2dQ;

        if (std::abs(det) < 1e-14) break;

        double dQ  = (-F1 * dF2dPc + F2 * dF1dPc) / det;
        double dPc = (-dF1dQ * F2 + dF2dQ * F1) / det;

        Q  += dQ;
        Pc += dPc;
    }

    // --- финальное давление и поля ---
    integrate_pressure(Q, x, Nx, P);

    for (int i = 0; i < Nx; ++i) {
        double A = std::max(A_from_P(P[i]), 1e-12);
        U[2*i]     = A;
        U[2*i + 1] = Q;
    }
}

State make_initial_state(const double* x, int Nx)
{
    State s;
    s.U = new double[2 * Nx];
    s.Pc = 0.0;

    compute_initial_conditions(x, Nx, s.U, s.Pc);
    return s;
}
