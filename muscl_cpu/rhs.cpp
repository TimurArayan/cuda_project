#include "rhs.h"
#include "reconstruction.h"
#include "flux.h"
#include "parameters.h"
#include <vector>
#include <algorithm>

void compute_rhs(
    const double* U,
    const double* ghostL,
    const double* ghostR,
    double* rhs,
    int Nx,
    double dx
){
    std::vector<double> U_ext(2*(Nx+2));
    std::vector<double> UL(2*(Nx+1));
    std::vector<double> UR(2*(Nx+1));
    std::vector<double> F(2*(Nx+1));

    // ghost cells
    U_ext[0] = ghostL[0];
    U_ext[1] = ghostL[1];
    U_ext[2*(Nx+1)]   = ghostR[0];
    U_ext[2*(Nx+1)+1] = ghostR[1];

    for(int i=0;i<Nx;i++){
        U_ext[2*(i+1)]   = U[2*i];
        U_ext[2*(i+1)+1] = U[2*i+1];
    }

    // MUSCL
    muscl_reconstruct(U_ext.data(), UL.data(), UR.data(), Nx);

    // потоки
    for(int i=0;i<=Nx;i++){
        rusanov_flux(&UL[2*i], &UR[2*i], &F[2*i]);
    }

    // divergence
    for(int i=0;i<Nx;i++){
        rhs[2*i]   = -(F[2*(i+1)]   - F[2*i])   / dx;
        rhs[2*i+1] = -(F[2*(i+1)+1] - F[2*i+1]) / dx;
    }

    // источник
    for(int i=0;i<Nx;i++){
        rhs[2*i+1] -= KR * U[2*i+1] / U[2*i];
    }
}

