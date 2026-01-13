#include "io.h"
#include <fstream>
#include <iomanip>

void save_solution_csv(const Solution& sol, const char* filename)
{
    std::ofstream f(filename);
    f << std::setprecision(10);

    f << "t,x,A,Q,P\n";

    for (const auto& snap : sol.snapshots)
    {
        for (int i = 0; i < sol.x.size(); ++i)
        {
            f
                << snap.t << ","
                << sol.x[i] << ","
                << snap.A[i] << ","
                << snap.Q[i] << ","
                << snap.P[i] << "\n";
        }
    }
}
