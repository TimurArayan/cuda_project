#pragma once

void muscl_cuda(
    const double* d_U_ext,
    double* d_UL,
    double* d_UR,
    int Nx
);
