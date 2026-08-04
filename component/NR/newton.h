#ifndef LSPICE_NR_NEWTON_H
#define LSPICE_NR_NEWTON_H

#include <functional>
#include <limits>
#include <string>
#include <vector>

#include "../SparseLU/sparse_lu.h"
#include "../mna/inc/nonlinear_mna.h"

// NR 本身不关心 DC 或 transient。调用者只提供“当前 x 下本轮 MNA 如何
// 生成”；其余的 CSC/SparseLU、Armijo 和收敛判断都在本层统一完成。
struct NewtonProblem {
    const CircuitIndex& index;
    std::function<MnaSystem(const std::vector<double>&)> generateSystem;
};

struct NewtonOptions {
    int maxIterations = 100;
    double relativeTolerance = 1e-6;
    double voltageTolerance = 1e-9;
    double currentTolerance = 1e-12;
    double armijoCoefficient = 1e-4;
    double backtrackingFactor = 0.5;
    double minimumLineSearchScale = 1e-8;
    double residualTolerance = std::numeric_limits<double>::infinity();
    SparseLuOptions sparseLu;

    std::function<void(int iteration,
                       double updateRatio,
                       double residualNorm,
                       double updateScale,
                       const std::vector<double>& solution)> reportIteration;
};

struct NewtonResult {
    bool converged = false;
    int iterations = 0;
    double maxUpdate = 0.0;
    double residualNorm = std::numeric_limits<double>::infinity();
    std::vector<double> solution;
    std::string errorMessage;
};

// 不需要 Newton 的线性 transient 时间步也复用同一条 CSC -> SparseLU 路径。
std::vector<double> solveLinearMna(const MnaSystem& system,
                                   const SparseLuOptions& options = {});

NewtonResult solveNewton(const NewtonProblem& problem,
                         const std::vector<double>& initialX,
                         const NewtonOptions& options,
                         bool damped);

#endif
