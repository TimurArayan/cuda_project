#pragma once
#include "state.h"

void inlet_from_pressure(
    const double* U_int,
    double Pin,
    double* ghostL
);

void outlet_windkessel_rhs(
    const double* U_int,
    double Pc,
    double* ghostR,
    double& dPc_dt
);
