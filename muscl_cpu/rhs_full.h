#pragma once
#include "state.h"

void compute_rhs_full(
    const State& state,
    double t,
    double dx,
    double* rhsU,
    double& rhsPc
);
