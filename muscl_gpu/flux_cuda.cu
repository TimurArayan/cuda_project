#include "flux_cuda.h"
#include "parameters.h"
#include <cuda_runtime.h>
#include <cmath>

__device__ inline
void wave_speed(double A, double Q, double& u, double& c)
{
    A = fmax(A, 1e-12);
    u = Q / A;
    c = sqrt(beta / (2.0 * rho) * sqrt(A));
}

__global__
static void flux_kernel(
    const double* UL,
    const double* UR,
    double* F,
    int Nx
){
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i > Nx) return;

    double AL = fmax(UL[2*i], 1e-12);
    double AR = fmax(UR[2*i], 1e-12);
    double QL = UL[2*i + 1];
    double QR = UR[2*i + 1];

    double FL0 = QL;
    double FR0 = QR;

    double FL1 = QL*QL/AL + beta/(3.0*rho)*pow(AL,1.5);
    double FR1 = QR*QR/AR + beta/(3.0*rho)*pow(AR,1.5);

    double uL,cL,uR,cR;
    wave_speed(AL, QL, uL, cL);
    wave_speed(AR, QR, uR, cR);

    double smax = fmax(fabs(uL)+cL, fabs(uR)+cR);

    F[2*i]     = 0.5*(FL0 + FR0) - 0.5*smax*(AR - AL);
    F[2*i + 1] = 0.5*(FL1 + FR1) - 0.5*smax*(QR - QL);
}

void flux_cuda(
    const double* d_UL,
    const double* d_UR,
    double* d_F,
    int Nx
){
    int block = 128;
    int grid  = (Nx + block) / block;
    flux_kernel<<<grid, block>>>(d_UL, d_UR, d_F, Nx);
}
