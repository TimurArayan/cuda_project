#include "reconstruction.h"
#include "limiter.h"
#include <algorithm>

#define U(i,j)   U_ext[2*(i) + (j)]
#define UL_(i,j) UL[2*(i) + (j)]
#define UR_(i,j) UR[2*(i) + (j)]

void muscl_reconstruct(
    const double* U_ext,
    double* UL,
    double* UR,
    int Nx
){
    for (int i = 1; i < Nx; ++i)
    {
        for (int v = 0; v < 2; ++v)
        {
            double dL = U_ext[2*i + v]     - U_ext[2*(i-1) + v];
            double dR = U_ext[2*(i+1) + v] - U_ext[2*i + v];
            double s  = minmod(dL, dR);

            UL[2*i + v] = U_ext[2*i + v]     + 0.5 * s;
            UR[2*i + v] = U_ext[2*(i+1) + v] - 0.5 * s;
        }
    }

    for (int v = 0; v < 2; ++v)
    {
        UL[v]             = U_ext[v];
        UR[v]             = U_ext[2 + v];
        UL[2*Nx + v]      = U_ext[2*Nx + v];
        UR[2*Nx + v]      = U_ext[2*(Nx+1) + v];
    }
}

