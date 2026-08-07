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
    int positiveNode = -1;
    int negativeNode = -1;
    double capacitance = 0.0;
    double initialResistance = 0.0;
    double previousCurrent = 0.0;
};

struct GvlPseudoElement {
    int branchCurrent = -1;
    double inductance = 0.0;
    double initialConductance = 0.0;
    double previousCurrent = 0.0;
    double previousVoltage = 0.0;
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

// 随时间增大的指数函数，表示并联电导随时间的增加而增加。
double gvlConductance(const GvlPseudoElement& element,
                      double pseudoTime,
                      double timeConstant) {
    return element.initialConductance * exp(pseudoTime / timeConstant);
}

double voltageAtIndex(const vector<double>& x, int index) {
    return index < 0 ? 0.0 : x[static_cast<size_t>(index)];
}

//伪元件两端电压差
double voltageAcross(const vector<double>& x, const RvcPseudoElement& element) {
    return voltageAtIndex(x, element.positiveNode) -
           voltageAtIndex(x, element.negativeNode);
}

void stampRvcPseudoElements(MnaSystem& system,
                            const vector<RvcPseudoElement>& elements,
                            const vector<double>& previousX,
                            double step,
                            double pseudoTime,
                            double timeConstant) {
    // 每条 RVC 并在一个电流型支路两端。令端口电压 v=Vp-Vm、支路电流 i
    // 正方向为 p -> m，C0 为固定 pseudo-C，Rv(t) 为随 pseudo-time 增大的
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
    // 因为 i 的方向为 p -> m，它在 p/m 的 KCL 中是正/负项。故这是一条
    // 普通两端 Norton companion，而不是把所有节点一律接地。
    for (const RvcPseudoElement& element : elements) {
        double resistance = rvcResistance(element, pseudoTime, timeConstant);
        double resistanceEq = step / element.capacitance + resistance +
                              step * resistance / timeConstant; //求导直接用解析解
        double conductance = 1.0 / resistanceEq;
        double historyCurrent =
            (-voltageAcross(previousX, element) +
             resistance * element.previousCurrent) * conductance;

        // i_RVC = G_eq * (Vp-Vm) + I_history，方向 p -> m。
        addToMatrix(system.A, element.positiveNode, element.positiveNode,
                    conductance);
        addToMatrix(system.A, element.positiveNode, element.negativeNode,
                    -conductance);
        addToMatrix(system.A, element.negativeNode, element.positiveNode,
                    -conductance);
        addToMatrix(system.A, element.negativeNode, element.negativeNode,
                    conductance);
        addToRhs(system.b, element.positiveNode, -historyCurrent);
        addToRhs(system.b, element.negativeNode, historyCurrent);
    }
}

void updateRvcPseudoElements(vector<RvcPseudoElement>& elements,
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
            (voltageAcross(nextX, element) - voltageAcross(previousX, element) +
             resistance * element.previousCurrent) / resistanceEq;
    }
}

void stampGvlPseudoElements(MnaSystem& system,
                            const vector<GvlPseudoElement>& elements,
                            double step,
                            double pseudoTime,
                            double timeConstant) {
    // 对 GVL（L0 || Gv）令 u 为 GVL 两端压降、i 为串联支路电流。由
    // u=L0*d(i-Gv*u)/dτ 并在 τ_{n+1} 作 Backward Euler，可得
    //
    // [h/L0 + Gv + h*dGv/dτ] u_{n+1}
    //     = i_{n+1} - i_n + Gv*u_n.
    //
    // 因而 u=R_eq*i+V_history。GVL 串在原 V 源的正端，原方程
    // Vp-Vm=Vs 变为 Vp-Vm=Vs+u；线性 base 已 stamp 前者，所以这里只需
    // 在电压源支路方程补 -R_eq*I(V) 与 V_history。
    for (const GvlPseudoElement& element : elements) {
        double conductance = gvlConductance(element, pseudoTime, timeConstant);
        double resistanceEq =
            1.0 / (step / element.inductance + conductance +
                   step * conductance / timeConstant);
        double historyVoltage = resistanceEq *
                                (-element.previousCurrent +
                                 conductance * element.previousVoltage);

        addToMatrix(system.A, element.branchCurrent, element.branchCurrent,
                    -resistanceEq);
        addToRhs(system.b, element.branchCurrent, historyVoltage);
    }
}

void updateGvlPseudoElements(vector<GvlPseudoElement>& elements,
                             const vector<double>& nextX,
                             double step,
                             double pseudoTime,
                             double timeConstant) {
    for (GvlPseudoElement& element : elements) {
        double conductance = gvlConductance(element, pseudoTime, timeConstant);
        double resistanceEq =
            1.0 / (step / element.inductance + conductance +
                   step * conductance / timeConstant);
        double historyVoltage = resistanceEq *
                                (-element.previousCurrent +
                                 conductance * element.previousVoltage);
        double nextCurrent = nextX[static_cast<size_t>(element.branchCurrent)];
        element.previousVoltage = resistanceEq * nextCurrent + historyVoltage;
        element.previousCurrent = nextCurrent;
    }
}

void appendRvcPseudoElement(vector<RvcPseudoElement>& elements,
                            const CircuitIndex& index,
                            const string& positiveNode,
                            const string& negativeNode,
                            const DcConvergenceOptions::CeptaOptions& options) {
    int positive = lookupNodeIndex(index, positiveNode);
    int negative = lookupNodeIndex(index, negativeNode);
    if (positive == negative) {
        return;
    }
    elements.push_back({positive, negative, options.pseudoCapacitance,
                        options.initialSeriesResistance, 0.0});
}

void appendGvlPseudoElement(vector<GvlPseudoElement>& elements,
                            const CircuitIndex& index,
                            const LinearInstance& voltageSource,
                            const DcConvergenceOptions::CeptaOptions& options) {
    elements.push_back({lookupBranchIndex(index, voltageSource.name),
                        options.pseudoInductance,
                        options.initialParallelConductance,
                        0.0, 0.0});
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

    vector<RvcPseudoElement> rvcElements;
    vector<GvlPseudoElement> gvlElements;
    const CircuitIndex& index = problem.linearBase.index;

    // Fig. 3-1(d)-(g)：GVL 只串入独立电压源；RVC 只并到独立电流源，
    // BJT 的 B-C/B-E 非线性支路，以及 MOS 的 G-D'/G-S' 支路。二极管及
    // 任意普通节点均不因 CEPTA 被额外接一只对地 pseudo-C。
    for (const LinearInstance& element : problem.instances.linear) {
        if (element.type == 'V') {
            appendGvlPseudoElement(gvlElements, index, element, options.cepta);
        } else if (element.type == 'I') {
            appendRvcPseudoElement(rvcElements, index, element.nodes[0],
                                   element.nodes[1], options.cepta);
        }
    }
    for (const BjtInstance& bjt : problem.instances.bjts) {
        appendRvcPseudoElement(rvcElements, index, bjt.base, bjt.collector,
                               options.cepta);
        appendRvcPseudoElement(rvcElements, index, bjt.base, bjt.emitter,
                               options.cepta);
    }
    for (const Mos1Instance& mos : problem.instances.mos1) {
        appendRvcPseudoElement(rvcElements, index, mos.gate, mos.drainPrime,
                               options.cepta);
        appendRvcPseudoElement(rvcElements, index, mos.gate, mos.sourcePrime,
                               options.cepta);
    }
    for (const Mos2Instance& mos : problem.instances.mos2) {
        appendRvcPseudoElement(rvcElements, index, mos.gate, mos.drainPrime,
                               options.cepta);
        appendRvcPseudoElement(rvcElements, index, mos.gate, mos.sourcePrime,
                               options.cepta);
    }

    double step = options.cepta.stepInitial;
    double pseudoTime = 0.0;
    double timeConstant = options.cepta.timeConstant;
    vector<double> x = initialX;

    for (int outerStep = 0; outerStep < options.cepta.maxSteps; ++outerStep) {
        double trialPseudoTime = pseudoTime + step;
        vector<RvcPseudoElement> trialRvcElements = rvcElements;
        vector<GvlPseudoElement> trialGvlElements = gvlElements;
        NewtonProblem newtonProblem{
            problem.linearBase.index,
            [&](const vector<double>& trialX) {
                NonlinearMnaOptions mnaOptions = problem.mnaOptions;
                mnaOptions.temperature = options.temperature;
                MnaSystem system = generateNonlinearMnaForIteration(
                    problem.linearBase, problem.instances, trialX, mnaOptions);
                stampRvcPseudoElements(system, trialRvcElements, x, step,
                                       trialPseudoTime, timeConstant);
                stampGvlPseudoElements(system, trialGvlElements, step,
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
        updateRvcPseudoElements(trialRvcElements, x, attempt.solution, step,
                                trialPseudoTime, timeConstant);
        updateGvlPseudoElements(trialGvlElements, attempt.solution, step,
                                trialPseudoTime, timeConstant);
        rvcElements = move(trialRvcElements);
        gvlElements = move(trialGvlElements);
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
