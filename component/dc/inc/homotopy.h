#ifndef LSPICE_HOMOTOPY_H
#define LSPICE_HOMOTOPY_H

#include <vector>

#include "dc_convergence.h"

// Homotopy + pseudo-arclength continuation.
//
// 代码分成两层，对应两份笔记：
//
//   1. homotopy学习笔记：
//      构造 row-reordered fixed-point homotopy 方程
//
//          h(x,t) = t * P*f(x) + (1 - t) * I * (x - x0)
//
//      其中 P 是电压源相关方程行重排。
//
//   2. arclength学习笔记：
//      把 z = [x; t] 看成曲线变量，用切向量 predictor +
//      超平面 corrector 沿 h(x,t)=0 追踪到 t=1。

struct HomotopyCorrectorResult {
    std::vector<double> x;
    double t = 0.0;
    bool converged = false;
    bool directionOk = true;
    int newtonIterations = 0;
};

struct HomotopySolutionRecord {
    std::vector<double> solution;
    double residualNorm = std::numeric_limits<double>::infinity();
    double arcLength = 0.0;
    double tAtCrossing = 0.0;
    int stepIndex = 0;
    int finalNewtonIterations = 0;
};

struct HomotopyMultiSolutionResult {
    bool completed = false;
    int iterations = 0;
    int acceptedSteps = 0;
    std::vector<HomotopySolutionRecord> solutions;
    std::string strategy;
    std::string errorMessage;
};

SparseMatrix buildHomotopyA(const CircuitIndex& index,
                            const std::vector<int>& rowOrder);

// --- Homotopy 方程构造：来自 homotopy学习笔记 ---

std::vector<double> evalHomotopyResidual(
    const DcConvergenceProblem& problem,
    const SparseMatrix& homotopyA,
    const std::vector<double>& x0,
    const std::vector<double>& x,
    double t);

SparseMatrix evalHomotopyJacobianX(
    const DcConvergenceProblem& problem,
    const SparseMatrix& homotopyA,
    const std::vector<double>& x,
    double t);

std::vector<double> evalHomotopyJacobianT(
    const DcConvergenceProblem& problem,
    const SparseMatrix& homotopyA,
    const std::vector<double>& x0,
    const std::vector<double>& x);

// --- 曲线追踪：来自 arclength学习笔记 ---

std::vector<double> computeHomotopyTangent(
    const DcConvergenceProblem& problem,
    const SparseMatrix& homotopyA,
    const std::vector<double>& x0,
    const std::vector<double>& x,
    double t,
    const std::vector<double>& oldTangent,
    SparseLuFactorization& factorization);

HomotopyCorrectorResult solveHomotopyCorrector(
    const DcConvergenceProblem& problem,
    const SparseMatrix& homotopyA,
    const std::vector<double>& x0,
    const std::vector<double>& zPred,
    const std::vector<double>& tangent,
    int stepIndex,
    const DcConvergenceOptions::HomotopyOptions& options,
    SparseLuFactorization& factorization);

DcConvergenceResult solveHomotopyArclength(
    const DcConvergenceProblem& problem,
    const std::vector<double>& initialX,
    const DcConvergenceOptions& options);

HomotopyMultiSolutionResult traceHomotopyArclengthSolutions(
    const DcConvergenceProblem& problem,
    const std::vector<double>& initialX,
    const DcConvergenceOptions& options);

#endif
