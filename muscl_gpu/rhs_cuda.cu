#include "rhs_cuda.h"
#include "reconstruction_cuda.h"
#include "flux_cuda.h"
#include "parameters.h"

#include <cuda_runtime.h>
#include <cmath>

__global__
static void rhs_kernel(
    const double* F,
    const double* U,
    double* rhs,
    int Nx,
    double dx
){
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= Nx) return;

    double A = fmax(U[2*i], 1e-12);

    rhs[2*i] =
        -(F[2*(i+1)] - F[2*i]) / dx;

    rhs[2*i + 1] =
        -(F[2*(i+1)+1] - F[2*i+1]) / dx
        - KR * U[2*i+1] / A;
}

void rhs_cuda_init(RhsCudaContext& ctx, int Nx)
{
    cudaMalloc(&ctx.d_U_ext, 2*(Nx+2)*sizeof(double));
    cudaMalloc(&ctx.d_UL,    2*(Nx+1)*sizeof(double));
    cudaMalloc(&ctx.d_UR,    2*(Nx+1)*sizeof(double));
    cudaMalloc(&ctx.d_F,     2*(Nx+1)*sizeof(double));
    cudaMalloc(&ctx.d_U,     2*Nx*sizeof(double));
    cudaMalloc(&ctx.d_rhs,   2*Nx*sizeof(double));
}

void rhs_cuda_free(RhsCudaContext& ctx)
{
    cudaFree(ctx.d_U_ext);
    cudaFree(ctx.d_UL);
    cudaFree(ctx.d_UR);
    cudaFree(ctx.d_F);
    cudaFree(ctx.d_U);
    cudaFree(ctx.d_rhs);
}

void compute_rhs_cuda(
    RhsCudaContext& ctx,
    const double* U,
    const double* ghostL,
    const double* ghostR,
    double* rhs,
    int Nx,
    double dx
){
    // pack U_ext (как в монолите!)
    int N_ext = 2*(Nx+2);
    double* h_U_ext = new double[N_ext];

    h_U_ext[0] = ghostL[0];
    h_U_ext[1] = ghostL[1];
    h_U_ext[2*(Nx+1)]   = ghostR[0];
    h_U_ext[2*(Nx+1)+1] = ghostR[1];

    for (int i = 0; i < Nx; ++i)
    {
        h_U_ext[2*(i+1)]   = U[2*i];
        h_U_ext[2*(i+1)+1] = U[2*i+1];
    }

    cudaMemcpy(ctx.d_U_ext, h_U_ext,
               N_ext*sizeof(double),
               cudaMemcpyHostToDevice);

    cudaMemcpy(ctx.d_U, U,
               2*Nx*sizeof(double),
               cudaMemcpyHostToDevice);

    delete[] h_U_ext;

    muscl_cuda(ctx.d_U_ext, ctx.d_UL, ctx.d_UR, Nx);
    flux_cuda (ctx.d_UL,    ctx.d_UR, ctx.d_F,  Nx);

    int block = 128;
    int grid  = (Nx + block) / block;
    rhs_kernel<<<grid, block>>>(ctx.d_F, ctx.d_U, ctx.d_rhs, Nx, dx);

    cudaMemcpy(rhs, ctx.d_rhs,
               2*Nx*sizeof(double),
               cudaMemcpyDeviceToHost);
}
