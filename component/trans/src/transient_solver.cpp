#include "transient_solver.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "lu.h"
#include "nonlinear_mna.h"
#include "nonlinear_parse.h"
#include "nonlinear_solver.h"
#include "transient_mna.h"
#include "transient_parse.h"
#include "transient_state.h"

using namespace std;

namespace {

// 暂用统一的 residual L2 阈值，防止仅因阻尼后的更新量很小而误判收敛。
// 更完整的版本应按 KCL（A）和 KVL（V）行分别归一化。
constexpr double kTransientResidualTolerance = 1e-3;
// Armijo 回溯不接受几乎等于零的更新。低于此值说明当前 Newton 方向并不能
// 有效降低残差，应交给外层缩小 transient 步长后重试。
constexpr double kTransientMinimumDamping = 1e-6;

struct TransientStepSolveResult {
    bool converged = false;
    int iterations = 0;
    double maxUpdate = 0.0;
    double residualNorm = numeric_limits<double>::infinity();
    vector<double> solution;
    string errorMessage;
};

string preciseNumber(double value) {
    ostringstream out;
    out.precision(17);
    out << value;
    return out.str();
}
//默认是BE，识别为trepezoidal的时候则用梯形
const char* integrationMethodName(TransientIntegrationMethod method) {
    return method == TransientIntegrationMethod::Trapezoidal ? "TR" : "BE";
}

vector<double> solveSystem(const MnaSystem& system) {
    DenseMatrix denseA = sparseToDense(system.A);
    return solveByGaussRowPivoting(denseA, system.b);
}

bool isVoltageVariableName(const string& variableName) {
    return variableName.size() >= 3 &&
           variableName[0] == 'V' &&
           variableName[1] == '(';
}

bool hasNonlinearDevice(const list<Element>& circuit) {
    for (const Element& e : circuit) {
        if (e.type == 'D' || e.type == 'Q' || e.type == 'M') {
            return true;
        }
    }
    return false;
}

bool isFiniteVector(const vector<double>& values) {
    for (double value : values) {
        if (!isfinite(value)) {
            return false;
        }
    }
    return true;
}
// 从这里开始到meritFunctionForTransient全部是为了兼容dampedNR加上去，基本是复制过来的
// 后续这种地方全部优化，现在MNA都是要一次生成一次，太浪费
double toleranceForVariable(const string& variableName,
                            double oldValue,
                            double newValue) {
// 节点电压变量:
//   absTol = 1e-9
// 支路电流变量:
//   absTol = 1e-12
    double absTol = isVoltageVariableName(variableName) ? 1e-9 : 1e-12;

    double scale = max(fabs(oldValue), fabs(newValue));
    return absTol + 1e-6 * scale;
}

double maxNormalizedUpdate(const CircuitIndex& index,
                           const vector<double>& oldX,
                           const vector<double>& newX) {
    if (oldX.size() != newX.size() ||
        oldX.size() != index.variableNames.size()) {
        throw runtime_error("transient 收敛检查时解向量长度不一致");
    }

    double maxRatio = 0.0;
    for (size_t i = 0; i < newX.size(); i++) {
        double tol = toleranceForVariable(index.variableNames[i],
                                          oldX[i], newX[i]);
        maxRatio = max(maxRatio, fabs(newX[i] - oldX[i]) / tol);
    }
    return maxRatio;
}

double residualNormForTransient(const list<Element>& circuit,
                                const CircuitIndex& index,
                                const NonlinearModelLibrary& models,
                                const TransientState& state,
                                const vector<double>& x,
                                double time,
                                double timeStep,
                                TransientIntegrationMethod method,
                                const NonlinearMnaOptions& mnaOptions) {
    MnaSystem system = generateNonlinearTransientMnaForIteration(
        circuit, index, models, state, x, time, timeStep, method, mnaOptions);
    vector<double> residual = computeMnaResidual(system, x);
    double squaredNorm = 0.0;
    for (double value : residual) {
        squaredNorm += value * value;
    }
    return sqrt(squaredNorm);
}

double meritFunctionForTransient(const list<Element>& circuit,
                                 const CircuitIndex& index,
                                 const NonlinearModelLibrary& models,
                                 const TransientState& state,
                                 const vector<double>& x,
                                 double time,
                                 double timeStep,
                                 TransientIntegrationMethod method,
                                 const NonlinearMnaOptions& mnaOptions) {
    double norm = residualNormForTransient(circuit, index, models, state, x,
                                           time, timeStep, method, mnaOptions);
    return 0.5 * norm * norm;
}

vector<double> solveInitialOperatingPoint(const list<Element>& circuit) {
    NonlinearSolverOptions dcOptions;

    NonlinearSolveResult op = solveNonlinearDc(circuit, dcOptions);
    if (!op.converged) {
        throw runtime_error("transient 初始 operating point 未收敛: " +
                            op.errorMessage);
    }
    return op.solution;
}

TransientStepSolveResult solveNonlinearTransientAttempt(
    const list<Element>& circuit,
    const CircuitIndex& index,
    const NonlinearModelLibrary& models,
    const TransientState& state,
    const vector<double>& initialX,
    double time,
    double timeStep,
    TransientIntegrationMethod method,
    const NonlinearMnaOptions& mnaOptions,
    bool damped) {
    TransientStepSolveResult result;
    result.solution = initialX;
    vector<double> x = initialX;

    for (int iter = 1; iter <= 100; iter++) {
        try {
            MnaSystem system = generateNonlinearTransientMnaForIteration(
                circuit, index, models, state, x, time, timeStep,
                method, mnaOptions);
            DenseMatrix denseA = sparseToDense(system.A);
            vector<double> candidate =
                solveByGaussRowPivoting(denseA, system.b);
            if (!isFiniteVector(candidate)) {
                result.errorMessage = "transient Newton 解向量出现非有限值";
                return result;
            }

            vector<double> next = candidate;
            if (damped) {
                double phiOld = meritFunctionForTransient(
                    circuit, index, models, state, x, time, timeStep,
                    method, mnaOptions);
                double directionalDerivative = -2.0 * phiOld;
                double alpha = 1.0;
                bool accepted = false;
                while (alpha >= kTransientMinimumDamping) {
                    for (size_t i = 0; i < next.size(); i++) {
                        next[i] = x[i] + alpha * (candidate[i] - x[i]);
                    }
                    if (!isFiniteVector(next)) {
                        alpha *= 0.5;
                        continue;
                    }
                    double phiTrial = meritFunctionForTransient(
                        circuit, index, models, state, next, time, timeStep,
                        method, mnaOptions);
                    if (isfinite(phiTrial) &&
                        phiTrial <= phiOld + 1e-4 * alpha *
                                        directionalDerivative) {
                        accepted = true;
                        break;
                    }
                    alpha *= 0.5;
                }
                if (!accepted) {
                    result.errorMessage =
                        "transient Armijo line search 找不到可接受步长";
                    return result;
                }
            }

            double updateRatio = maxNormalizedUpdate(index, x, next);
            double norm = residualNormForTransient(
                circuit, index, models, state, next, time, timeStep,
                method, mnaOptions);

            result.iterations = iter;
            result.maxUpdate = updateRatio;
            result.residualNorm = norm;
            result.solution = next;
            if (updateRatio <= 1.0 && isfinite(norm) &&
                norm <= kTransientResidualTolerance) {
                result.converged = true;
                return result;
            }
            x = next;
        } catch (const exception& ex) {
            result.solution = x;
            result.errorMessage = ex.what();
            return result;
        }
    }

    result.errorMessage = "transient Newton 达到最大迭代次数";
    return result;
}

TransientStepSolveResult solveNonlinearTransientStep(
    const list<Element>& circuit,
    const CircuitIndex& index,
    const NonlinearModelLibrary& models,
    const TransientState& state,
    const vector<double>& initialX,
    double time,
    double timeStep,
    TransientIntegrationMethod method,
    const NonlinearMnaOptions& mnaOptions) {
    TransientStepSolveResult attempt = solveNonlinearTransientAttempt(
        circuit, index, models, state, initialX, time, timeStep, method,
        mnaOptions, false);
    if (attempt.converged) {
        return attempt;
    }

    attempt = solveNonlinearTransientAttempt(
        circuit, index, models, state, initialX, time, timeStep, method,
        mnaOptions, true);
    return attempt;
}

struct LteEstimate {
    bool available = false;
    double normalizedError = 0.0;
};

size_t requiredAcceptedPointsForLte(TransientIntegrationMethod method) {
    return method == TransientIntegrationMethod::BackwardEuler ? 2 : 3;
}

double derivativeFromActualTimes(const vector<double>& times,
                                 const vector<double>& values) {
    // 本函数要求的量是该多项式的 n 阶导数：
    //   p^(n)(t) = n! * f[t_0, t_1, ..., t_n]
    // 其中 f[...] 是 n 阶差商。这个表达式不要求时间步长相等，因此可直接
    // 用于自适应步长产生的非均匀历史时间节点。
    // 本solver采用导数估计LTE
    if (times.size() != values.size() || times.size() < 2) {
        throw runtime_error("LTE divided difference 的节点数量不合法");
    }

    // 初始第 0 阶差商：
    //   divided[i] = f[t_i] = f_i
    // 后面的循环会原地将它逐阶替换为更高阶的差商。
    vector<double> divided = values;
    const size_t degree = times.size() - 1;
    for (size_t order = 1; order <= degree; order++) {
        for (size_t i = 0; i + order < times.size(); i++) {
            double denominator = times[i + order] - times[i];
            if (!(denominator > 0.0)) {
                throw runtime_error("LTE 历史时间节点必须严格递增");
            }

            // 差商递推公式：
            //
            //   f[t_i, ..., t_(i+order)]
            //     = (f[t_(i+1), ..., t_(i+order)]
            //        - f[t_i, ..., t_(i+order-1)])
            //       / (t_(i+order) - t_i)
            //
            // 在进入本次赋值前：
            //   divided[i]     = f[t_i, ..., t_(i+order-1)]
            //   divided[i + 1] = f[t_(i+1), ..., t_(i+order)]
            //
            // 因此赋值后 divided[i] 就成为 order 阶差商。内层循环从前向后
            // 执行，确保读取 divided[i + 1] 时它仍是上一阶的结果。
            divided[i] =
                (divided[i + 1] - divided[i]) / denominator;
        }
    }

    // 循环结束时 divided[0] = f[t_0, ..., t_n]，即 n 阶差商。
    // Newton 插值多项式的最高次项系数就是这个差商，故其 n 阶导数为
    // n! 倍的最高次项系数。
    double factorial = 1.0;
    for (size_t i = 2; i <= degree; i++) {
        factorial *= static_cast<double>(i);
    }
    return factorial * divided[0];
}

double lteToleranceForVariable(const TransientAnalysisOptions& options,
                               const string& variableName,
                               double previousValue,
                               double candidateValue) {
    double absoluteTolerance =
        isVoltageVariableName(variableName) //电压容差1e-4，电流容差1e-12
            ? options.voltageAbsoluteTolerance
            : options.currentAbsoluteTolerance;
    double scale = max(fabs(previousValue), fabs(candidateValue));
    return absoluteTolerance + options.relativeTolerance * scale;
}

LteEstimate estimateLte(const CircuitIndex& index,
                        const vector<bool>& controlledVariables,
                        const vector<TransientPoint>& acceptedPoints,
                        double candidateTime,
                        const vector<double>& candidate,
                        double timeStep,
                        const TransientAnalysisOptions& options) {
    // 用最近的已接受点和本次候选点估算局部截断误差（LTE）。
    // 设 p 为积分方法的阶数，则 LTE 的主误差项为 O(h^(p + 1))，
    // 所以 derivativeOrder = p + 1，也正是所需导数的阶数。
    const size_t derivativeOrder =
        requiredAcceptedPointsForLte(options.method);
    const size_t requiredAccepted = derivativeOrder;
    if (acceptedPoints.size() < requiredAccepted) {
        return {};
    }
    if (candidate.size() != index.variableNames.size()) {
        throw runtime_error("LTE 候选解向量和 MNA index 维度不一致");
    }
    if (controlledVariables.size() != candidate.size()) {
        throw runtime_error("LTE 控制变量掩码和 MNA index 维度不一致");
    }

    // 取 derivativeOrder 个历史点，再加上候选点；总节点数正好足以
    // 通过 divided difference 得到 derivativeOrder 阶导数。
    vector<double> times;
    times.reserve(derivativeOrder + 1);
    size_t first = acceptedPoints.size() - requiredAccepted;
    for (size_t i = first; i < acceptedPoints.size(); i++) {
        times.push_back(acceptedPoints[i].time);
    }
    times.push_back(candidateTime);

    double coefficient =
        options.method == TransientIntegrationMethod::BackwardEuler
            ? 0.5
            : 1.0 / 12.0;
    // 对每个受控变量：
    //
    //   LTE ≈ coefficient * h^derivativeOrder * |x^(derivativeOrder)|
    //
    // 这里的高阶导数由上面的非均匀历史时间节点插值得到。
    double stepPower = pow(timeStep, derivativeOrder);
    double maxRatio = 0.0;

    vector<double> values(times.size(), 0.0);
    for (size_t variable = 0; variable < candidate.size(); variable++) {
        //遍历找到要求LTE的量
        if (!controlledVariables[variable]) {
            continue;
        }
        size_t valueIndex = 0;
        for (size_t i = first; i < acceptedPoints.size(); i++) {
            values[valueIndex++] = acceptedPoints[i].solution[variable];
        }
        values[valueIndex] = candidate[variable];
        // 求出所需的高阶导数
        double derivative = derivativeFromActualTimes(times, values);
        double lte = coefficient * stepPower * fabs(derivative);
        double tolerance = lteToleranceForVariable(
            options, index.variableNames[variable],
            acceptedPoints.back().solution[variable], candidate[variable]);
        // 归一化后以所有受控变量中最差的误差作为本步误差：
        //
        //   normalizedError = max_i(LTE_i / tolerance_i)
        //
        // 调用方据此决定接受（<= 1）还是拒绝（> 1）本次候选步。
        // 如果这里node本身不会变，那么求了差分依然是0,ratio自然也就是0
        maxRatio = max(maxRatio, lte / tolerance);
    }

    return LteEstimate{true, maxRatio};
}

double proposedStep(double timeStep,
                    const LteEstimate& estimate,
                    TransientIntegrationMethod method,
                    bool rejected) {
                        //如果历史点不足，无法估计LTE，则直接返回当前步长
    if (!estimate.available) {
        return timeStep;
    }

    const double exponent =
        method == TransientIntegrationMethod::BackwardEuler // 1/(1+p)
            ? 1.0 / 2.0
            : 1.0 / 3.0;
            //LTE为0的话直接返回2倍步长
    double factor = 2.0;
    if (estimate.normalizedError > 0.0 &&
        isfinite(estimate.normalizedError)) {
        factor = 0.9 * pow(1.0 / estimate.normalizedError, exponent);
    } else if (!isfinite(estimate.normalizedError)) {
        factor = 0.2;
    }

    // rejected 表示候选解已求出，但 normalizedError = LTE / tolerance > 1，
    // 即本步的局部截断误差超限，必须缩步后重试。限制在 [0.1, 0.5]
    // 可保证缩步，同时避免单次缩得过小。
    if (rejected) {
        factor = clamp(factor, 0.1, 0.5);
    } else {
        // 已接受的步允许温和缩小或最多翻倍，避免步长突然剧烈变化。
        factor = clamp(factor, 0.2, 2.0);
    }
    return timeStep * factor;
}

} // namespace

TransientAnalysisResult solveLinearTransient(const list<Element>& circuit,
                                             const TransientAnalysisOptions& options) {
    if (options.step <= 0.0) {
        throw runtime_error("transient step 必须为正");
    }
    if (options.stop < options.start) {
        throw runtime_error("transient stop 不能小于 start");
    }
    if (options.relativeTolerance <= 0.0 ||
        options.voltageAbsoluteTolerance <= 0.0 ||
        options.currentAbsoluteTolerance <= 0.0) {
        throw runtime_error("transient LTE 容差必须为正");
    }

    bool nonlinear = hasNonlinearDevice(circuit);

    CircuitIndex index = buildCircuitIndex(circuit);
    // LTE只对微分变量有意义
    //下面就是找到所有的电压变量和电感支路电流变量，作为要求LTE的微分变量
    vector<bool> lteControlledVariables(index.variableNames.size(), false);
    for (size_t i = 0; i < index.variableNames.size(); i++) {
        lteControlledVariables[i] =
            isVoltageVariableName(index.variableNames[i]);
    }
    for (const Element& e : circuit) {
        if (e.type == 'L') {
            int branch = lookupBranchIndex(index, e.name);
            if (branch >= 0) {
                lteControlledVariables[static_cast<size_t>(branch)] = true;
            }
        }
    }
    NonlinearModelLibrary models;
    NonlinearMnaOptions mnaOptions;
    if (nonlinear) {
        models = buildNonlinearModelLibrary(circuit);
    }
    TransientAnalysisResult result;
    result.index = index;

    // 当前第一版的初始条件规则：
    //
    //   1. 先按 DC 规则求 operating point：
    //      C 开路，L 短路，且不把 C/L 的 IC= 当成 DC 约束。
    //      这个 OP 作为整张电路 t=0 的基准解。
    //
    //   2. 如果 .TRAN 带 UIC：
    //      在 OP 基准上，先应用 .IC V(node)=value / I(branch)=value。
    //      未被 .IC 覆盖的 C/L，再使用元件行上的 IC=。
    //
    //   3. 如果没有 UIC：
    //      直接使用 OP 生成动态历史量，忽略 C/L 的 IC=。
    vector<double> opSolution = solveInitialOperatingPoint(circuit);
    vector<TransientInitialAssignment> assignments =
        collectInitialAssignments(circuit);
    InitialTransientCondition initial =
        initializeTransientCondition(circuit, index, opSolution,
                                     options.useInitialConditions,
                                     assignments);
    vector<double> x = initial.guess;
    TransientState state = initial.state;
    if (nonlinear) {
        updateNonlinearTransientState(circuit, index, models, x, state,
                                      options.method, 0.0,
                                      mnaOptions.temperature);
    }

    result.points.push_back(TransientPoint{options.start, x});

    double span = options.stop - options.start;
    if (span == 0.0) {
        result.completed = true;
        return result;
    }

    double maximumStep =
        options.maximumStep > 0.0 ? options.maximumStep : options.step;
    double initialStep =
        options.initialStep > 0.0
            ? options.initialStep
            : min(maximumStep, span / 100.0);
    double minimumStep =
        options.minimumStep > 0.0
            ? options.minimumStep
            : max(1e-30, maximumStep * 1e-9);
    if (maximumStep <= 0.0 || initialStep <= 0.0 || minimumStep <= 0.0) {
        throw runtime_error("transient 自适应步长参数必须为正");
    }
    if (minimumStep > maximumStep) {
        throw runtime_error("transient minimumStep 不能大于 maximumStep");
    }
    // 第一步，而且确保不会超过源断点
    double nextStep = clamp(initialStep, minimumStep, maximumStep);
    nextStep = min(
        nextStep,
        nextTransientSourceBreakpoint(circuit, options.start, options.stop) -
            options.start);

    double time = options.start;

    vector<TransientPoint> lteHistory = result.points;
    bool restartWithBackwardEuler = true;
    size_t acceptedSteps = 0;
    size_t rejectedSteps = 0;
    double nextProgress = 0.1;
    cerr << "[TRAN] method=" << integrationMethodName(options.method)
         << " start=" << preciseNumber(options.start)
         << " stop=" << preciseNumber(options.stop)
         << " initial_h=" << preciseNumber(nextStep)
         << " max_h=" << preciseNumber(maximumStep) << endl;
    while (time < options.stop) {
        // 算断点
        double sourceBreakpoint =
            nextTransientSourceBreakpoint(circuit, time, options.stop);
        // 计算候选步长，确保不会超过源断点或 stop，默认是+nextStep
        double candidateTime =
            min({time + nextStep, options.stop, sourceBreakpoint});
        double actualStep = candidateTime - time;
        bool hitsSourceBreakpoint =
            sourceBreakpoint < options.stop &&
            candidateTime == sourceBreakpoint;
        if (!(candidateTime > time)) {
            throw runtime_error("transient 步长小到无法推进浮点时间");
        }

        vector<double> candidate;
        bool solveConverged = true;
        string solveError;
        // TR 需要左端点的动态电流/导数；t0 的 UIC 或 OP 通常不具备该
        // 历史量。因此仿真开始及每次源断点后，先走一步 BE 建立历史状态，
        // 后续步骤才恢复 TR。
        TransientIntegrationMethod stepMethod = // TR的第一步是BE，这个是当前这个step的积分方法
            options.method == TransientIntegrationMethod::Trapezoidal &&
                    restartWithBackwardEuler
                ? TransientIntegrationMethod::BackwardEuler
                : options.method;
        try {
            if (nonlinear) {
                TransientStepSolveResult step = solveNonlinearTransientStep(
                    circuit, index, models, state, x, candidateTime,
                    actualStep, stepMethod, mnaOptions);
                solveConverged = step.converged;
                solveError = step.errorMessage;
                candidate = step.solution;
            } else {
                //默认converged = true， 所以直接在后面一起处理
                MnaSystem system = generateLinearTransientMnaForStep(
                    circuit, index, state, candidateTime, actualStep,
                    stepMethod);
                candidate = solveSystem(system);
            }
        } catch (const exception& ex) {
            solveConverged = false;
            solveError = ex.what();
        }

        if (!solveConverged) {
            if (actualStep <= minimumStep * (1.0 + 1e-12)) {
                throw runtime_error("transient step 在 t=" +
                                    preciseNumber(candidateTime) +
                                    " 达到最小步长仍未收敛: " + solveError);
            }
            rejectedSteps++;
            nextStep = max(minimumStep, actualStep * 0.5);
            continue;
        }

        // 判断本步能不能用LTE估计，前提：非断点同时有足够的历史点
        const bool lteAvailable =
            !hitsSourceBreakpoint &&
            lteHistory.size() >= requiredAcceptedPointsForLte(options.method);
        LteEstimate lte;
        if (lteAvailable) {
            lte = estimateLte(index, lteControlledVariables, lteHistory,
                              candidateTime,
                              candidate, actualStep, options);
        }
        if (lteAvailable && lte.normalizedError > 1.0) {
            if (actualStep <= minimumStep * (1.0 + 1e-12)) {
                throw runtime_error(
                    "transient LTE 在 t=" + preciseNumber(candidateTime) +
                    " 达到最小步长仍超限，normalized error=" +
                    preciseNumber(lte.normalizedError));
            }
            nextStep = max(
                minimumStep,
                proposedStep(actualStep, lte, options.method, true)); //rejected，更新步长
            rejectedSteps++;
            continue; //回去重算了，这一步没有继续往前
        }

        x = candidate;
        updateTransientState(circuit, index, x, state, stepMethod,
                             actualStep);
        if (nonlinear) {
            updateNonlinearTransientState(circuit, index, models, x, state,
                                          stepMethod, actualStep,
                                          mnaOptions.temperature);
        }
        time = candidateTime;
        acceptedSteps++;
        result.points.push_back(TransientPoint{time, x});
        if (hitsSourceBreakpoint) {
            // 源在断点处不光滑，断点前的插值历史不能用于断点后的 LTE。
            lteHistory.clear();
        }
        lteHistory.push_back(TransientPoint{time, x});
        restartWithBackwardEuler = hitsSourceBreakpoint;
        nextStep = min(
            maximumStep,
            max(minimumStep,
                proposedStep(actualStep, lte, options.method, false)));
        double progress = (time - options.start) / span;
        //每过进度10%打印一次
        while (progress >= nextProgress && nextProgress <= 1.0) {
            int percent = static_cast<int>(round(nextProgress * 100.0));
            cerr << "[TRAN] " << percent << "%"
                 << " t=" << preciseNumber(time)
                 << " h=" << preciseNumber(actualStep)
                 << " accepted=" << acceptedSteps
                 << " rejected=" << rejectedSteps << endl;
            nextProgress += 0.1;
        }
    }

    result.completed = true;
    return result;
}
