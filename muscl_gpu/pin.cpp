#include "pin.h"
#include <vector>
#include <cmath>
#include <algorithm>

static const double mmHg_to_Pa = 133.322;

// табличные данные (из Python)
static const std::vector<double> times = {
    0.0, 0.038, 0.069, 0.101, 0.134, 0.166, 0.175, 0.185, 0.2,
    0.219, 0.242, 0.268, 0.299, 0.322, 0.344, 0.361, 0.372,
    0.389, 0.411, 0.435, 0.459, 0.489, 0.52, 0.549, 0.581,
    0.613, 0.645, 0.691, 0.731, 0.766, 0.8
};

static const std::vector<double> p_mmHg = {
    85.664, 84.52, 83.377, 82.69, 81.275, 80.021, 86.036, 94.356,
    101.904, 108.766, 114.485, 118.602, 119.974, 118.831,
    115.628, 110.825, 106.25, 108.766, 109.91, 109.681,
    108.766, 106.708, 104.42, 102.362, 100.074, 97.787,
    95.728, 92.755, 89.781, 87.494, 85.664
};

double Pin(double t)
{
    const double heart_rate = 75.0;
    const double systolic = 104.0;
    const double diastolic = 76.6;

    double period = 60.0 / heart_rate;
    double tau = std::fmod(t, period) / period;   // [0,1)
    double tau_scaled = tau * 0.8 - 0.2;
    if (tau_scaled < 0.0)
        tau_scaled += 0.8;

    // линейная интерполяция
    auto it = std::upper_bound(times.begin(), times.end(), tau_scaled);
    int i = std::max(1, int(it - times.begin())) - 1;

    double t0 = times[i];
    double t1 = times[i+1];
    double p0 = p_mmHg[i];
    double p1 = p_mmHg[i+1];

    double p_std = p0 + (p1 - p0) * (tau_scaled - t0) / (t1 - t0);

    // масштабирование под нужные давления
    double std_sys = 120.0;
    double std_dias = 80.0;
    double p = diastolic + (p_std - std_dias)
               * (systolic - diastolic) / (std_sys - std_dias);

    return p * mmHg_to_Pa;
}
