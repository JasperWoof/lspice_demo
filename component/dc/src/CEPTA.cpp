#include "CEPTA.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>

using namespace std;

namespace {

struct RvcPseudoElement {
    int node = -1;
    double capacitance = 0.0;
    double initialResistance = 0.0;
    double previousCurrent = 0.0;
};

double l2Norm(const vector<double>& values) {
    double squaredNorm = 0.0;
    for (double value : values) {
        squaredNorm += value * value;
    }
    return sqrt(squaredNorm);
}

double dcResidualNorm(const DcConvergenceProblem& problem,
                      const vector<double>& x,
                      const DcConvergenceOptions& options) {
    NonlinearMnaOptions mnaOptions = problem.mnaOptions;
    mnaOptions.temperature = options.temperature;
    MnaSystem system = generateNonlinearMnaForIteration(
        problem.linearBase, problem.instances, x, mnaOptions);
    return l2Norm(computeMnaResidual(system, x));
}

// 随时间增大的指数函数，表示电阻随时间的增加而增加。
double rvcResistance(const RvcPseudoElement& element,
                     double pseudoTime,
                     double timeConstant) {
    return element.initialResistance * exp(pseudoTime / timeConstant);
}

void stampRvcPseudoElements(MnaSystem& system,
                            const vector<RvcPseudoElement>& elements,
                            const vector<double>& previousX,
                            double step,
                            double pseudoTime,
                            double timeConstant) {
    // 每条 RVC 从一个节点接到地。令端口电压为 v、支路电流 i 的正方向
    // 为“节点流向地”，C0 为固定 pseudo-C，Rv(t) 为随 pseudo-time 增大的
    // pseudo-R。对 RVC 方程作 Backward Euler：
    //
    //   [ h/C0 + Rv_{n+1} + h * dRv/dt|_{n+1} ] i_{n+1}
    //       = v_{n+1} - v_n + Rv_{n+1} i_n.
    //
    // 当前 Rv(t) = Rv0 exp(t/T)，故 dRv/dt = Rv/T。记中括号为 Req，则
    // 这条支路的 Norton companion 为：
    //
    //   i_{n+1} = G_eq v_{n+1} + I_history,
    //   G_eq     = 1 / Req,
    //   I_history = G_eq (-v_n + Rv_{n+1} i_n).
    //
    // 因为 i 的方向是节点流向地，它在节点 KCL 中是正项。因此 MNA 写成
    // A*x=b 时应有 A(node,node)+=G_eq、b(node)-=I_history。
    for (const RvcPseudoElement& element : elements) {
        double resistance = rvcResistance(element, pseudoTime, timeConstant);
        double resistanceEq = step / element.capacitance + resistance +
                              step * resistance / timeConstant; //求导直接用解析解
        double conductance = 1.0 / resistanceEq;
        double historyCurrent =
            (-previousX[static_cast<size_t>(element.node)] +
             resistance * element.previousCurrent) * conductance;

        // i_RVC = G_eq * v + I_history，方向为节点流向地。
        addToMatrix(system.A, element.node, element.node, conductance);
        addToRhs(system.b, element.node, -historyCurrent);
    }
}

void updateRvcCurrents(vector<RvcPseudoElement>& elements,
                       const vector<double>& previousX,
                       const vector<double>& nextX,
                       double step,
                       double pseudoTime,
                       double timeConstant) {
    for (RvcPseudoElement& element : elements) {
        double resistance = rvcResistance(element, pseudoTime, timeConstant);
        double resistanceEq = step / element.capacitance + resistance +
                              step * resistance / timeConstant;
        // 内层 NR 已求出 v_{n+1} 后，用同一条 BE 离散式保存 i_{n+1}；
        // 它会在下一条 pseudo-time 步中作为上式的 i_n 历史项。
        element.previousCurrent =
            (nextX[static_cast<size_t>(element.node)] -
             previousX[static_cast<size_t>(element.node)] +
             resistance * element.previousCurrent) / resistanceEq;
    }
}

string stepLabel(double pseudoTime) {
    ostringstream out;
    out << "CEPTA tau=" << scientific << setprecision(3) << pseudoTime;
    return out.str();
}

} // namespace

DcConvergenceResult solveCepta(const DcConvergenceProblem& problem,
                               const vector<double>& initialX,
                               const DcConvergenceOptions& options) {
    DcConvergenceResult result;
    result.strategy = "CEPTA";
    result.solution = initialX;

    double residual = dcResidualNorm(problem, initialX, options);
    result.residualNorm = residual;
    if (residual <= options.currentTolerance) {
        result.converged = true;
        return result;
    }

    vector<RvcPseudoElement> elements;
    for (const auto& node : problem.linearBase.index.nodeToIndex) {
        elements.push_back({node.second, options.cepta.pseudoCapacitance,
                            options.cepta.initialSeriesResistance, 0.0});
    }

    double step = options.cepta.stepInitial;
    double pseudoTime = 0.0;
    double timeConstant =
        options.cepta.resistanceTimeConstant * options.cepta.stepInitial;
    vector<double> x = initialX;

    for (int outerStep = 0; outerStep < options.cepta.maxSteps; ++outerStep) {
        double trialPseudoTime = pseudoTime + step;
        vector<RvcPseudoElement> trialElements = elements;
        NewtonProblem newtonProblem{
            problem.linearBase.index,
            [&](const vector<double>& trialX) {
                NonlinearMnaOptions mnaOptions = problem.mnaOptions;
                mnaOptions.temperature = options.temperature;
                MnaSystem system = generateNonlinearMnaForIteration(
                    problem.linearBase, problem.instances, trialX, mnaOptions);
                stampRvcPseudoElements(system, trialElements, x, step,
                                       trialPseudoTime, timeConstant);
                return system;
            }};
        NewtonOptions newtonOptions;
        newtonOptions.maxIterations = options.maxIterations;
        newtonOptions.relativeTolerance = options.relativeTolerance;
        newtonOptions.voltageTolerance = options.voltageTolerance;
        newtonOptions.currentTolerance = options.currentTolerance;
        newtonOptions.armijoCoefficient = options.armijoCoefficient;
        newtonOptions.backtrackingFactor = options.backtrackingFactor;
        newtonOptions.minimumLineSearchScale = options.minimumLineSearchScale;
        newtonOptions.sparseLu = options.sparseLu;
        if (options.printIterations) {
            newtonOptions.reportIteration =
                [&](int iteration, double updateRatio, double residualNorm,
                    double updateScale, const vector<double>&) {
                    cout << "[" << stepLabel(trialPseudoTime) << "] iter "
                         << setw(3) << iteration
                         << "  max_update/tol = " << setprecision(8)
                         << updateRatio << "  residual_l2 = " << residualNorm
                         << endl;
                    if (updateScale < 1.0) {
                        cout << "         Armijo alpha = " << setprecision(8)
                             << updateScale << endl;
                    }
                };
        }
        // 内部每一次NR迭代
        NewtonResult attempt = solveNewton(newtonProblem, x, newtonOptions,
                                           true);
        result.iterations += attempt.iterations;
        result.maxUpdate = attempt.maxUpdate;
        if (!attempt.converged) {
            step *= options.cepta.stepReductionFactor;
            if (step < options.cepta.stepMin) {
                result.solution = attempt.solution;
                result.residualNorm = dcResidualNorm(problem, attempt.solution,
                                                     options);
                result.errorMessage = attempt.errorMessage;
                return result;
            }
            continue;
        }

        double trialResidual = dcResidualNorm(problem, attempt.solution, options);
        result.solution = attempt.solution;
        result.residualNorm = trialResidual;
        updateRvcCurrents(trialElements, x, attempt.solution, step,
                          trialPseudoTime, timeConstant);
        elements = move(trialElements);
        x = attempt.solution;
        pseudoTime = trialPseudoTime;

        if (trialResidual <= options.currentTolerance) {
            result.converged = true;
            return result;
        }

        // CEPTA 不估计波形 LTE；h 的唯一依据是本步 nonlinear corrector 的
        // 工作量。少于等于 7 轮说明当前 pseudo-circuit 很容易解，可以加速
        // Rv 的退出；更多轮但仍成功时保持 h，避免成功即翻倍而跳得过远。
        if (attempt.iterations <= options.cepta.stepGrowthIterationLimit) {
            step = min(options.cepta.stepMax,
                       step * options.cepta.stepGrowthFactor);
        }
    }

    result.errorMessage = "CEPTA 达到最大 pseudo-time 步数";
    return result;
}
