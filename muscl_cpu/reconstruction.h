#pragma once

void muscl_reconstruct(
    const double* U_ext, 
    double* UL,          
    double* UR,         
    int Nx
);
