#ifndef LSPICE_DC_CONVERGENCE_H
#define LSPICE_DC_CONVERGENCE_H

#include <list>
#include <limits>
#include <string>
#include <vector>

#include "../../mna/inc/nonlinear_mna.h"
#include "../../NR/newton.h"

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
        GroundGminSteppingOnly,
        CeptaOnly,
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

    // Junction Gmin stepping；只作用于 diode/MOS PN 结。
    bool enableGminStepping = true;
    double junctionGminInitial = 1e-3;
    double junctionGminTarget = 1e-12;
    double junctionGminReduction = 0.005;

    // Node-to-ground Gmin stepping；作用于所有非地节点电压未知量。
    bool enableGroundGminStepping = true;
    double groundGminInitial = 1e-3;
    double groundGminTarget = 1e-12;
    double groundGminReduction = 0.005;

    // CEPTA：RVC 并联于独立电流源、BJT 与 MOS 的指定电流型支路；GVL
    // 串联于独立电压源。Rv/Gv 随 pseudo-time 指数增大，最终分别开路/短路。
    struct CeptaOptions {
        int maxSteps = 100;
        double stepInitial = 0.5;
        double stepMin = 1e-8;
        double stepMax = 1e6;
        double stepGrowthFactor = 2.0;
        double stepReductionFactor = 0.5;
        // 单个 pseudo-step 的内层 NR 足够轻松时才放大 h；成功但更费力
        // 的步骤保持 h，失败才缩小 h。
        int stepGrowthIterationLimit = 7;
        double pseudoCapacitance = 3e-7;
        double initialSeriesResistance = 2.5e4;
        double pseudoInductance = 3e-5;
        double initialParallelConductance = 4e-5;
        // Rv/Gv 的指数时间常数 T；保持为独立的伪时间量，而不随 h0 改变。
        double timeConstant = 10.0;
    };

    CeptaOptions cepta;

    struct HomotopyOptions {
        bool enable = true;

        int maxArclengthSteps = 500;
        double stepInitial = 0.1;
        double stepMin = 1e-8;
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

    // 非空时作为 DC / homotopy 的初始未知量向量；顺序与 CircuitIndex
    // 的 variableNames 一致。
    std::vector<double> initialGuess;

    // 所有固定 pattern 的 NR 线性方程均复用这一组 KLU 设置。
    SparseLuOptions sparseLu;
};

// 底层 DC 问题：parser 已完成语义绑定，线性 MNA base 也已生成。
// 收敛层在每轮 NR 中只补 D/Q/M 的 companion stamp。
struct DcConvergenceProblem {
    const InstanceArguments& instances;
    const MnaSystem& linearBase;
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

// 将一次子策略尝试的迭代统计和最终状态并入总结果。
void accumulateResult(DcConvergenceResult& total,
                      const DcConvergenceResult& attempt);

// 单次固定 sourceScale / junctionGmin / groundGmin 下的 NR 尝试。
DcConvergenceResult solveNewtonAttempt(const DcConvergenceProblem& problem,
                                       const std::vector<double>& initialX,
                                       const DcConvergenceOptions& options,
                                       bool damped,
                                       double sourceScale = 1.0,
                                       double junctionGmin = -1.0,
                                       double groundGmin = 0.0,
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

DcConvergenceResult solveGroundGminStepping(const DcConvergenceProblem& problem,
                                            const std::vector<double>& initialX,
                                            const DcConvergenceOptions& options);

#endif
