#ifndef LSPICE_DC_CONVERGENCE_H
#define LSPICE_DC_CONVERGENCE_H

#include <list>
#include <limits>
#include <string>
#include <vector>

#include "nonlinear_mna.h"

// DC 收敛算法的参数。nonlinear_solver 只负责按策略顺序调用这些算法。
struct DcConvergenceOptions {
    int maxIterations = 100;

    double relativeTolerance = 1e-6;
    double voltageTolerance = 1e-9;
    double currentTolerance = 1e-12;
    double temperature = 300.0;

    // Damped NR 的 Armijo backtracking 参数。
    double armijoCoefficient = 1e-4;
    double backtrackingFactor = 0.5;
    double minimumLineSearchScale = 1e-8;

    // 单工作点 DC 策略模式；Auto 保持默认 fallback 流程。
    enum class StrategyMode {
        Auto,
        NewtonOnly,
        DampedNewtonOnly,
        SourceSteppingOnly,
        JunctionGminSteppingOnly,
        HomotopyOnly
    };
    StrategyMode strategyMode = StrategyMode::Auto;

    // 自动 fallback 流程里的可选策略开关。
    bool enableSourceStepping = true;

    // Source stepping。
    double sourceStepInitial = 0.1;
    double sourceStepGrowth = 10.0;
    double sourceStepMin = 1e-3;
    int sourceStepGrowthIterationLimit = 10;

    // Junction Gmin stepping；这里不包含 node-to-ground Gmin。
    bool enableGminStepping = true;
    double junctionGminInitial = 1e-3;
    double junctionGminTarget = 1e-12;
    double junctionGminReduction = 0.005;

    struct HomotopyOptions {
        bool enable = true;

        int maxArclengthSteps = 500;
        double stepInitial = 0.1;
        double stepMin = 1e-6;
        double stepMax = 1.0;
        double stepGrowthFactor = 1.5;
        double stepReductionFactor = 0.5;
        int maxConsecutiveFailures = 10;

        int correctorMaxIter = 20;
        double correctorTol = 1e-8;
        double targetT = 1.0;
        //上限是32个解，也就是说最多32个稳态+暂态
        int maxSolutions = 32;
        double duplicateSolutionTolerance = 1e-6;

        bool printProgress = true;
        bool printCorrectorIterations = true;
    };

    HomotopyOptions homotopy;

    bool printIterations = true;
    std::vector<std::string> traceVariables;
};

// 底层 DC 问题：MNA、器件模型和网表已经准备好，收敛层只负责迭代控制。
struct DcConvergenceProblem {
    const std::list<Element>& circuit;
    const CircuitIndex& index;
    const NonlinearModelLibrary& models;
    NonlinearMnaOptions mnaOptions;
};

struct DcConvergenceResult {
    bool converged = false;
    int iterations = 0;
    double maxUpdate = 0.0;
    double residualNorm = std::numeric_limits<double>::infinity();
    std::vector<double> solution;
    std::string strategy;
    std::string errorMessage;
};

// 单次固定 sourceScale / junctionGmin 下的 NR 尝试。
DcConvergenceResult solveNewtonAttempt(const DcConvergenceProblem& problem,
                                       const std::vector<double>& initialX,
                                       const DcConvergenceOptions& options,
                                       bool damped,
                                       double sourceScale = 1.0,
                                       double junctionGmin = -1.0,
                                       const std::string& strategy = "NR");

DcConvergenceResult solveDampedNewton(const DcConvergenceProblem& problem,
                                      const std::vector<double>& initialX,
                                      const DcConvergenceOptions& options);

DcConvergenceResult solveSourceStepping(const DcConvergenceProblem& problem,
                                        const std::vector<double>& initialX,
                                        const DcConvergenceOptions& options);

DcConvergenceResult solveJunctionGminStepping(const DcConvergenceProblem& problem,
                                              const std::vector<double>& initialX,
                                              const DcConvergenceOptions& options);

#endif
