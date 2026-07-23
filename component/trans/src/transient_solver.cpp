#include "transient_solver.h"

#include <algorithm>
#include <cmath>
#include <limits>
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

constexpr double kDefaultNodeGmin = 1e-12;

struct TransientStepSolveResult {
    bool converged = false;
    int iterations = 0;
    double maxUpdate = 0.0;
    double residualNorm = numeric_limits<double>::infinity();
    vector<double> solution;
    string errorMessage;
};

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

double toleranceForVariable(const string& variableName,
                            double oldValue,
                            double newValue) {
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
                                const NonlinearMnaOptions& mnaOptions,
                                double nodeGmin) {
    MnaSystem system = generateNonlinearTransientMnaForIteration(
        circuit, index, models, state, x, time, timeStep, mnaOptions,
        nodeGmin);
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
                                 const NonlinearMnaOptions& mnaOptions,
                                 double nodeGmin) {
    double norm = residualNormForTransient(circuit, index, models, state, x,
                                           time, timeStep, mnaOptions,
                                           nodeGmin);
    return 0.5 * norm * norm;
}

// dc求解，给电容串联这种情况兜底用的
vector<double> solveOperatingPointWithNodeGmin(const list<Element>& circuit,
                                               double gmin) {
    MnaSystem system = generateMNA(circuit);
    for (size_t i = 0; i < system.index.variableNames.size(); i++) {
        if (isVoltageVariableName(system.index.variableNames[i])) {
            addToMatrix(system.A, static_cast<int>(i), static_cast<int>(i), gmin);
        }
    }
    return solveSystem(system);
}

vector<double> solveInitialOperatingPoint(const list<Element>& circuit) {
    NonlinearSolverOptions dcOptions;
    dcOptions.printIterations = false;
    dcOptions.homotopy.printProgress = false;
    dcOptions.homotopy.printCorrectorIterations = false;

    try {
        NonlinearSolveResult op = solveNonlinearDc(circuit, dcOptions);
        if (op.converged) {
            return op.solution;
        }
    } catch (const exception&) {
        // Fall through to node-gmin below. Existing DC gmin stepping only
        // regularizes nonlinear junctions; it does not define floating
        // linear nodes such as capacitor-only islands.
    }

    return solveOperatingPointWithNodeGmin(circuit, kDefaultNodeGmin);
}

MnaSystem buildTransientSystemWithFallback(const list<Element>& circuit,
                                           const CircuitIndex& index,
                                           const TransientState& state,
                                           double time,
                                           double timeStep) {
    // First try the real transient MNA without artificial node-gmin.
    MnaSystem system =
        generateLinearTransientMnaForStep(circuit, index, state, time,
                                          timeStep, 0.0);

    try {
        DenseMatrix denseA = sparseToDense(system.A);
        (void)solveByGaussRowPivoting(denseA, system.b);
        return system;
    } catch (const exception&) {
        // If the step matrix is structurally singular, rebuild the same step
        // with a tiny shunt conductance from every voltage node to ground.
        return generateLinearTransientMnaForStep(
            circuit, index, state, time, timeStep, kDefaultNodeGmin);
    }
}

TransientStepSolveResult solveNonlinearTransientAttempt(
    const list<Element>& circuit,
    const CircuitIndex& index,
    const NonlinearModelLibrary& models,
    const TransientState& state,
    const vector<double>& initialX,
    double time,
    double timeStep,
    const NonlinearMnaOptions& mnaOptions,
    bool damped,
    double nodeGmin) {
    TransientStepSolveResult result;
    result.solution = initialX;
    vector<double> x = initialX;

    for (int iter = 1; iter <= 100; iter++) {
        try {
            MnaSystem system = generateNonlinearTransientMnaForIteration(
                circuit, index, models, state, x, time, timeStep,
                mnaOptions, nodeGmin);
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
                    mnaOptions, nodeGmin);
                double directionalDerivative = -2.0 * phiOld;
                double alpha = 1.0;
                bool accepted = false;
                while (alpha >= 1e-8) {
                    for (size_t i = 0; i < next.size(); i++) {
                        next[i] = x[i] + alpha * (candidate[i] - x[i]);
                    }
                    if (!isFiniteVector(next)) {
                        alpha *= 0.5;
                        continue;
                    }
                    double phiTrial = meritFunctionForTransient(
                        circuit, index, models, state, next, time, timeStep,
                        mnaOptions, nodeGmin);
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
                mnaOptions, nodeGmin);

            result.iterations = iter;
            result.maxUpdate = updateRatio;
            result.residualNorm = norm;
            result.solution = next;
            if (updateRatio <= 1.0) {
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
    const NonlinearMnaOptions& mnaOptions) {
    TransientStepSolveResult attempt = solveNonlinearTransientAttempt(
        circuit, index, models, state, initialX, time, timeStep, mnaOptions,
        false, 0.0);
    if (attempt.converged) {
        return attempt;
    }

    attempt = solveNonlinearTransientAttempt(
        circuit, index, models, state, initialX, time, timeStep, mnaOptions,
        true, 0.0);
    if (attempt.converged) {
        return attempt;
    }

    return solveNonlinearTransientAttempt(
        circuit, index, models, state, initialX, time, timeStep, mnaOptions,
        true, kDefaultNodeGmin);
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

    bool nonlinear = hasNonlinearDevice(circuit);
    if (!nonlinear) {
        checkSupportedLinearTransientCircuit(circuit);
    }

    CircuitIndex index = buildCircuitIndex(circuit);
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
                                      mnaOptions.temperature);
    }

    result.points.push_back(TransientPoint{options.start, x});

    double time = options.start;
    double stopTolerance = max(1e-15, options.step * 1e-9);
    while (time < options.stop - stopTolerance) {
        double actualStep = min(options.step, options.stop - time);
        time += actualStep;

        if (nonlinear) {
            TransientStepSolveResult step = solveNonlinearTransientStep(
                circuit, index, models, state, x, time, actualStep,
                mnaOptions);
            if (!step.converged) {
                throw runtime_error("transient nonlinear step 在 t=" +
                                    to_string(time) + " 未收敛: " +
                                    step.errorMessage);
            }
            x = step.solution;
        } else {
            MnaSystem system =
                buildTransientSystemWithFallback(circuit, index, state, time,
                                                 actualStep);
            x = solveSystem(system);
        }
        updateTransientState(circuit, index, x, state);
        if (nonlinear) {
            updateNonlinearTransientState(circuit, index, models, x, state,
                                          mnaOptions.temperature);
        }
        result.points.push_back(TransientPoint{time, x});
    }

    result.completed = true;
    return result;
}
