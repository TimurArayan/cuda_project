#pragma once

double P_of_A(double A);

double dPdA(double A);

void wave_speed(
    double A, double Q,
    double& u, double& c
);

void U_to_W(
    double A, double Q,
    double& W1, double& W2
);

void W_to_U(
    double W1, double W2,
    double& A, double& Q
);

double A_from_P(double P);

