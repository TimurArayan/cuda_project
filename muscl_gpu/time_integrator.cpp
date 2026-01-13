#include "time_integrator.h"
#include "rhs_full.h"
#include "parameters.h"

void rk3_step(
    State& state,
    RhsCudaContext& ctx,
    double t,
    double dx,
    double dt
){
    static double kU[2*Nx];
    static double U1[2*Nx];
    static double U2[2*Nx];
    double kPc, Pc1, Pc2;

    // ---------- stage 1 ----------
    compute_rhs_full(state, ctx, t, dx, kU, kPc);

    for (int i = 0; i < 2*Nx; ++i)
        U1[i] = state.U[i] + dt * kU[i];
    Pc1 = state.Pc + dt * kPc;

    State s1{U1, Pc1};

    // ---------- stage 2 ----------
    compute_rhs_full(s1, ctx, t + dt, dx, kU, kPc);

    for (int i = 0; i < 2*Nx; ++i)
        U2[i] = 0.75 * state.U[i]
              + 0.25 * (U1[i] + dt * kU[i]);
    Pc2 = 0.75 * state.Pc
        + 0.25 * (Pc1 + dt * kPc);

    State s2{U2, Pc2};

    // ---------- stage 3 ----------
    compute_rhs_full(s2, ctx, t + 0.5 * dt, dx, kU, kPc);

    for (int i = 0; i < 2*Nx; ++i)
        state.U[i] =
            (1.0/3.0) * state.U[i]
          + (2.0/3.0) * (U2[i] + dt * kU[i]);

    state.Pc =
        (1.0/3.0) * state.Pc
      + (2.0/3.0) * (Pc2 + dt * kPc);
}
