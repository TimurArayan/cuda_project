#include "reconstruction_cuda.h"
#include <cuda_runtime.h>
#include <cmath>

__device__ inline
double minmod(double a, double b)
{
    if (a * b <= 0.0) return 0.0;
    return fabs(a) < fabs(b) ? a : b;
}

__global__
static void muscl_kernel(
    const double* U_ext,
    double* UL,
    double* UR,
    int Nx
){
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i > Nx) return;

    for (int v = 0; v < 2; ++v)
    {
        if (i == 0)
        {
            UL[v] = U_ext[v];
            UR[v] = U_ext[2 + v];
        }
        else if (i == Nx)
        {
            UL[2*Nx + v] = U_ext[2*Nx + v];
            UR[2*Nx + v] = U_ext[2*(Nx+1) + v];
        }
        else
        {
            double dL = U_ext[2*i + v]     - U_ext[2*(i-1) + v];
            double dR = U_ext[2*(i+1) + v] - U_ext[2*i + v];
            double s  = minmod(dL, dR);

            UL[2*i + v] = U_ext[2*i + v]     + 0.5 * s;
            UR[2*i + v] = U_ext[2*(i+1) + v] - 0.5 * s;
        }
    }
}

void muscl_cuda(
    const double* d_U_ext,
    double* d_UL,
    double* d_UR,
    int Nx
){
    int block = 128;
    int grid  = (Nx + block) / block;
    muscl_kernel<<<grid, block>>>(d_U_ext, d_UL, d_UR, Nx);
}
