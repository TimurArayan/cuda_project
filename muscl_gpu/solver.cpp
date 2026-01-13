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

#include <cuda_runtime.h>
#include "rhs_cuda.h"

Solution solve()
{
    using clock = std::chrono::high_resolution_clock;

    double rhs_time_total = 0.0;
    int n_steps = 0;

    // ---------------- CUDA timing ----------------
    cudaEvent_t rhs_start, rhs_stop;
    cudaEventCreate(&rhs_start);
    cudaEventCreate(&rhs_stop);

    // ---------------- CUDA RHS context ----------------
    RhsCudaContext rhs_ctx;
    rhs_cuda_init(rhs_ctx, Nx);

    auto t_total_start = clock::now();

    // ---------------- grid ----------------
    Solution sol;
    sol.x.resize(Nx);
    for (int i = 0; i < Nx; ++i)
        sol.x[i] = i * dx;

    // ---------------- state ----------------
    State state = make_initial_state(sol.x.data(), Nx);
    compute_initial_conditions(sol.x.data(), Nx, state.U, state.Pc);

    double t = t0;
    int it = 0;
    const int save_every = 100;

    // ================= TIME LOOP =================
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

        // -------- RK3 + RHS timing --------
        cudaEventRecord(rhs_start);
        rk3_step(state, rhs_ctx, t, dx, dt);
        cudaEventRecord(rhs_stop);
        cudaEventSynchronize(rhs_stop);

        float ms = 0.0f;
        cudaEventElapsedTime(&ms, rhs_start, rhs_stop);
        rhs_time_total += 1e-3 * ms;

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

    // ---------------- cleanup ----------------
    rhs_cuda_free(rhs_ctx);
    cudaEventDestroy(rhs_start);
    cudaEventDestroy(rhs_stop);

    auto t_total_end = clock::now();
    double total_time =
        std::chrono::duration<double>(t_total_end - t_total_start).count();

    // ---------------- save timing ----------------
    std::ofstream f("timing_gpu.txt");
    f << "Nx           = " << Nx << "\n";
    f << "Steps        = " << n_steps << "\n";
    f << "Total time   = " << total_time << " s\n";
    f << "RHS total    = " << rhs_time_total << " s\n";
    f << "RHS avg      = " << rhs_time_total / n_steps << " s\n";
    f << "Step avg     = " << total_time / n_steps << " s\n";
    f.close();

    return sol;
}
