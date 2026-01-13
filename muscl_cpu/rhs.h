#pragma once

void compute_rhs(
    const double* U,
    const double* ghostL,
    const double* ghostR,
    double* rhs,
    int Nx,
    double dx
);
