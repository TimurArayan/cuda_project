#pragma once

void rusanov_flux(
    const double* UL,   // [2]
    const double* UR,   // [2]
    double* F           // [2]
);
