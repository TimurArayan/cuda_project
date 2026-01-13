#pragma once

struct State;

void rk3_step(
    State& state,
    double t,
    double dx,
    double dt
);
