#pragma once

struct RhsCudaContext
{
    double *d_U_ext, *d_UL, *d_UR, *d_F, *d_U, *d_rhs;
};

void rhs_cuda_init(RhsCudaContext& ctx, int Nx);
void rhs_cuda_free(RhsCudaContext& ctx);

void compute_rhs_cuda(
    RhsCudaContext& ctx,
    const double* U,
    const double* ghostL,
    const double* ghostR,
    double* rhs,
    int Nx,
    double dx
);
