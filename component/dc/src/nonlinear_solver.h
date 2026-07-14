#ifndef LSPICE_NONLINEAR_SOLVER_H
#define LSPICE_NONLINEAR_SOLVER_H

#include <list>

#include "dc_convergence.h"

// nonlinear_solver 负责：
//   1. 检查电路并建立 CircuitIndex / model library；
//   2. 按 NR -> Damped NR -> Source Stepping -> Gmin Stepping 编排策略；
//   3. 对外返回统一的 nonlinear DC 结果。
// 具体迭代算法位于 dc_convergence.cpp。

using NonlinearSolverOptions = DcConvergenceOptions;

struct NonlinearSolveResult {
    bool converged = false;
    int iterations = 0;
    double maxUpdate = 0.0;
    CircuitIndex index;
    std::vector<double> solution;
    std::string strategy;
    std::string errorMessage;
};

NonlinearSolveResult solveNonlinearDc(
    const std::list<Element>& circuit,
    const NonlinearSolverOptions& options = {});

void printNonlinearSolution(const NonlinearSolveResult& result);

#endif
