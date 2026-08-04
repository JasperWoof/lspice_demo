#ifndef LSPICE_NONLINEAR_SOLVER_H
#define LSPICE_NONLINEAR_SOLVER_H

#include <list>
#include <limits>

#include "dc_convergence.h"

// nonlinear_solver 负责：
//   1. 检查电路并建立 CircuitIndex / model library；
//   2. 按开关编排 NR / Damped NR / Source Stepping / Gmin / Homotopy；
//   3. 对外返回统一的 nonlinear DC 结果。
// 具体迭代算法位于 dc_convergence.cpp。

using NonlinearSolverOptions = DcConvergenceOptions;

struct NonlinearSolveResult {
    bool converged = false;
    int iterations = 0;
    double maxUpdate = 0.0;
    double residualNorm = std::numeric_limits<double>::infinity();
    CircuitIndex index;
    std::vector<double> solution;
    std::string strategy;
    std::string errorMessage;
};

struct NonlinearMultiSolveResult {
    bool completed = false;
    int iterations = 0;
    int acceptedSteps = 0;
    CircuitIndex index;
    std::vector<std::vector<double>> solutions;
    std::vector<double> residualNorms;
    std::vector<double> arcLengths;
    std::vector<int> stepIndices;
    std::string strategy;
    std::string errorMessage;
};

NonlinearSolveResult solveNonlinearDc(
    const std::list<Element>& circuit,
    const NonlinearSolverOptions& options = {});

// 已完成 parseArguments 时直接使用这个入口，避免重复语义解析。
NonlinearSolveResult solveNonlinearDc(
    const ParsedArguments& arguments,
    const NonlinearSolverOptions& options = {});

NonlinearMultiSolveResult solveNonlinearDcMultiStable(
    const std::list<Element>& circuit,
    const NonlinearSolverOptions& options = {});

void printNonlinearSolution(const NonlinearSolveResult& result);

void printNonlinearMultiSolution(const NonlinearMultiSolveResult& result);

#endif
