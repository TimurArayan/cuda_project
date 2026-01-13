#pragma once

void muscl_reconstruct(
    const double* U_ext, // [2*(Nx+2)]
    double* UL,          // [2*(Nx+1)]
    double* UR,          // [2*(Nx+1)]
    int Nx
);
