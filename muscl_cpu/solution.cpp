#pragma once
#include <vector>

struct Snapshot {
    double t;
    std::vector<double> A;
    std::vector<double> Q;
    std::vector<double> P;
};

struct Solution {
    std::vector<double> x;
    std::vector<Snapshot> snapshots;
};
