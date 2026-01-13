#pragma once

#include "state.h"
#include "rhs_cuda.h"

void rk3_step(
    State& state,
    RhsCudaContext& ctx,
    double t,
    double dx,
    double dt
);
