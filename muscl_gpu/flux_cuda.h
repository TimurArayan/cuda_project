#pragma once

void flux_cuda(
    const double* d_UL,
    const double* d_UR,
    double* d_F,
    int Nx
);
