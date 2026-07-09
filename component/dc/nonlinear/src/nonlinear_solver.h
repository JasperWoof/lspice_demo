#ifndef LSPICE_NONLINEAR_SOLVER_H
#define LSPICE_NONLINEAR_SOLVER_H

#include <list>
#include <string>
#include <vector>

#include "../../linear/src/mna.h"
#include "../../linear/src/parse.h"

struct NonlinearSolverOptions {
    int maxIterations = 100;
    double relativeTolerance = 1e-6;
    double voltageTolerance = 1e-9;
    double currentTolerance = 1e-12;
    double temperature = 300.0;
    bool limitVoltageStep = true;
    double maxVoltageStep = 0.5;
    bool printIterations = true;
    std::vector<std::string> traceVariables;
};

struct NonlinearSolveResult {
    bool converged = false;
    int iterations = 0;
    double maxUpdate = 0.0;
    CircuitIndex index;
    std::vector<double> solution;
};

NonlinearSolveResult solveNonlinearDc(const std::list<Element>& circuit,
                                      const NonlinearSolverOptions& options = {});

void printNonlinearSolution(const NonlinearSolveResult& result);

#endif
