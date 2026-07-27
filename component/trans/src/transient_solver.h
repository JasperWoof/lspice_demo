#ifndef LSPICE_TRANSIENT_SOLVER_H
#define LSPICE_TRANSIENT_SOLVER_H

#include <list>
#include <string>
#include <vector>

#include "mna.h"
#include "transient_method.h"

struct TransientAnalysisOptions {
    double step = 0.0;
    double stop = 0.0;
    double start = 0.0;
    bool useInitialConditions = false;
    TransientIntegrationMethod method =
        TransientIntegrationMethod::BackwardEuler;
    double initialStep = 0.0;
    double minimumStep = 0.0;
    double maximumStep = 0.0;
    double relativeTolerance = 1e-2;
    double voltageAbsoluteTolerance = 1e-4;
    double currentAbsoluteTolerance = 1e-12;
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
