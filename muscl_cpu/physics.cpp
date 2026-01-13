#include "physics.h"
#include "parameters.h"
#include <algorithm>
#include <cmath>

double P_of_A(double A)
{
    A = std::max(A, 1e-12);
    return Pext + beta * (std::sqrt(A) - std::sqrt(A0));
}

double dPdA(double A)
{
    A = std::max(A, 1e-12);
    return beta / (2.0 * std::sqrt(A));
}

void wave_speed(double A, double Q, double& u, double& c)
{
    A = std::max(A, 1e-12);
    u = Q / A;
    c = std::sqrt((beta / (2.0 * rho)) * std::sqrt(A));
}

void U_to_W(double A, double Q, double& W1, double& W2)
{
    double u, c;
    wave_speed(A, Q, u, c);
    W1 = u + 4.0 * c;
    W2 = u - 4.0 * c;
}

void W_to_U(double W1, double W2, double& A, double& Q)
{
    double u = 0.5 * (W1 + W2);
    double c = 0.125 * (W1 - W2);
    c = std::max(c, 0.0);

    A = std::pow((c * c * 2.0 * rho) / beta, 2);
    Q = A * u;
}

double A_from_P(double P)
{
    double s = std::sqrt(A0) + (P - Pext) / beta;
    return std::max(s * s, 1e-12);
}

