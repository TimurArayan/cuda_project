#pragma once

#include "state.h"
#include "rhs_cuda.h"

void compute_rhs_full(
    const State& state,
    RhsCudaContext& ctx,
    double t,
    double dx,
    double* rhsU,
    double& rhsPc
);
