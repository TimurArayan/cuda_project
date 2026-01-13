#pragma once
#include "state.h"

void compute_initial_conditions(
    const double* x,
    int Nx,
    double* U,
    double& Pc
);

State make_initial_state(const double* x, int Nx);
