#include "rhs_full.h"
#include "boundary.h"
#include "parameters.h"
#include "pin.h"

void compute_rhs_full(
    const State& state,
    RhsCudaContext& ctx,
    double t,
    double dx,
    double* rhsU,
    double& rhsPc
){
    double ghostL[2], ghostR[2];

    inlet_from_pressure(state.U, Pin(t), ghostL);
    outlet_windkessel_rhs(
        state.U + 2*(Nx-1),
        state.Pc,
        ghostR,
        rhsPc
    );

    compute_rhs_cuda(
        ctx,
        state.U,
        ghostL,
        ghostR,
        rhsU,
        Nx,
        dx
    );
}
