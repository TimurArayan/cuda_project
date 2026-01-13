#include "solution.h"
#include "solver.h"
#include "parameters.h"
#include "initial_condition.h"
#include "time_integrator.h"
#include "physics.h"
#include "compute_dt.h"

#include <iostream>
#include <fstream>
#include <chrono>

#ifdef USE_CUDA
#include <cuda_runtime.h>
#endif

Solution solve()
{
    using clock = std::chrono::high_resolution_clock;

    // =========================
    // TIMING INIT
    // =========================
    double rhs_time_total = 0.0;
    int n_steps = 0;


    auto t_total_start = clock::now();

    // ---------- сетка ----------
    Solution sol;
    sol.x.resize(Nx);
    for (int i = 0; i < Nx; ++i)
        sol.x[i] = i * dx;

    // ---------- состояние ----------
    State state = make_initial_state(sol.x.data(), Nx);
    compute_initial_conditions(sol.x.data(), Nx, state.U, state.Pc);

    double t = t0;
    int it = 0;
    const int save_every = 100;

    while (t < t_end)
    {
        if (it % save_every == 0)
        {
            Snapshot snap;
            snap.t = t;
            snap.A.resize(Nx);
            snap.Q.resize(Nx);
            snap.P.resize(Nx);

            for (int i = 0; i < Nx; ++i)
            {
                double A = state.U[2*i];
                double Q = state.U[2*i + 1];
                snap.A[i] = A;
                snap.Q[i] = Q;
                snap.P[i] = P_of_A(A);
            }

            sol.snapshots.push_back(std::move(snap));
        }

        double dt = compute_dt(state.U, Nx, dx);
        if (t + dt > t_end)
            dt = t_end - t;


        // ВЫПОЛНЕНИЕ ШАГА (RK3) + ЗАМЕР ВРЕМЕНИ
        auto t_rhs_start = clock::now();
        rk3_step(state, t, dx, dt);
        auto t_rhs_end = clock::now();

        rhs_time_total +=
            std::chrono::duration<double>(t_rhs_end - t_rhs_start).count();


        t += dt;
        ++it;
        ++n_steps;

        if (it % 1000 == 0)
        {
            std::cout
                << "it = " << it
                << ", t = " << t
                << ", dt = " << dt
                << ", A[mid] = " << state.U[2*(Nx/2)]
                << ", Q[mid] = " << state.U[2*(Nx/2)+1]
                << std::endl;
        }
    }

    auto t_total_end = clock::now();
    double total_time =
        std::chrono::duration<double>(t_total_end - t_total_start).count();

#ifdef USE_CUDA
    cudaEventDestroy(rhs_start);
    cudaEventDestroy(rhs_stop);
#endif

    // =========================
    // SAVE TIMING
    // =========================
#ifdef USE_CUDA
    const char* fname = "timing_gpu.txt";
#else
    const char* fname = "timing_cpu.txt";
#endif

    std::ofstream f(fname);
    f << "Nx           = " << Nx << "\n";
    f << "Steps        = " << n_steps << "\n";
    f << "Total time   = " << total_time << " s\n";
    f << "RHS total    = " << rhs_time_total << " s\n";
    f << "RHS avg      = " << rhs_time_total / n_steps << " s\n";
    f << "Step avg     = " << total_time / n_steps << " s\n";
    f.close();

    return sol;
}
