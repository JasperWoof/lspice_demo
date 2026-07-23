#ifndef LSPICE_TRANSIENT_SOLVER_H
#define LSPICE_TRANSIENT_SOLVER_H

#include <list>
#include <string>
#include <vector>

#include "mna.h"

struct TransientAnalysisOptions {
    double step = 0.0;
    double stop = 0.0;
    double start = 0.0;
    bool useInitialConditions = false;
};

struct TransientPoint {
    double time = 0.0;
    std::vector<double> solution;
};

struct TransientAnalysisResult {
    bool completed = false;
    CircuitIndex index;
    std::vector<TransientPoint> points;
    std::string errorMessage;
};

TransientAnalysisResult solveLinearTransient(const std::list<Element>& circuit,
                                             const TransientAnalysisOptions& options);

#endif
