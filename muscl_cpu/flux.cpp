#include "flux.h"
#include "physics.h"
#include "parameters.h"
#include <algorithm>
#include <cmath>

void rusanov_flux(
    const double* UL,
    const double* UR,
    double* F
){
    double AL = std::max(UL[0], 1e-12);
    double QL = UL[1];

    double AR = std::max(UR[0], 1e-12);
    double QR = UR[1];

    // --- physical fluxes ---
    double FL0 = QL;
    double FL1 = QL*QL / AL
               + (beta / (3.0 * rho)) * std::pow(AL, 1.5);

    double FR0 = QR;
    double FR1 = QR*QR / AR
               + (beta / (3.0 * rho)) * std::pow(AR, 1.5);

    // --- wave speeds ---
    double uL, cL, uR, cR;
    wave_speed(AL, QL, uL, cL);
    wave_speed(AR, QR, uR, cR);

    double smax = std::max(std::abs(uL) + cL,
                           std::abs(uR) + cR);

    // --- Rusanov flux ---
    F[0] = 0.5 * (FL0 + FR0) - 0.5 * smax * (AR - AL);
    F[1] = 0.5 * (FL1 + FR1) - 0.5 * smax * (QR - QL);
}

