#include "compute_dt.h"
#include "physics.h"
#include "parameters.h"
#include <algorithm>
#include <cmath>

double compute_dt(
    const double* U,
    int Nx,
    double dx
){
    double max_speed = 0.0;

    for (int i = 0; i < Nx; ++i)
    {
        double A = U[2*i];
        double Q = U[2*i + 1];

        double u, c;
        wave_speed(A, Q, u, c);

        max_speed = std::max(max_speed, std::abs(u) + c);
    }



    return CFL * dx / max_speed;
}
