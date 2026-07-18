#include "dc_convergence.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>

#include "lu.h"

using namespace std;

namespace {

bool isVoltageUnknown(const string& variableName) {
    return variableName.size() >= 2 && variableName[0] == 'V' &&
           variableName[1] == '(';
}

string formatScientific(double value) {
    ostringstream out;
    out << scientific << setprecision(3) << value;
    return out.str();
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
                            double newValue,
                            const DcConvergenceOptions& options) {
    double absTol = isVoltageUnknown(variableName)
                        ? options.voltageTolerance
                        : options.currentTolerance;
    double scale = max(fabs(oldValue), fabs(newValue));
    return absTol + options.relativeTolerance * scale;
}

double maxNormalizedUpdate(const CircuitIndex& index,
                           const vector<double>& oldX,
                           const vector<double>& newX,
                           const DcConvergenceOptions& options) {
    if (oldX.size() != newX.size() ||
        oldX.size() != index.variableNames.size()) {
        throw runtime_error("收敛检查时解向量长度不一致");
    }

    double maxRatio = 0.0;
    for (size_t i = 0; i < newX.size(); i++) {
        double diff = fabs(newX[i] - oldX[i]);
        double tol = toleranceForVariable(index.variableNames[i],
                                           oldX[i], newX[i], options);
        maxRatio = max(maxRatio, diff / tol);
    }
    return maxRatio;
}

double residualNorm(const DcConvergenceProblem& problem,
                    const vector<double>& x,
                    const DcConvergenceOptions& options,
                    double sourceScale,
                    double junctionGmin) {
    // 复制一份MNA配置，避免修改原来的问题对象
    NonlinearMnaOptions mnaOptions = problem.mnaOptions;
    mnaOptions.temperature = options.temperature;
    mnaOptions.sourceScale = sourceScale;
    mnaOptions.junctionGminOverride = junctionGmin;

    MnaSystem system = generateNonlinearMnaForIteration(
        problem.circuit, problem.index, problem.models, x, mnaOptions);
        
    // 计算残差向量的 L2 范数 ||Ax - b||₂(F的范数)
    // 内层循环: 稀疏矩阵-向量乘法 (SpMV), 沿链表累加该行的所有 A_{row,j} * x_j, 得到 (Ax)_row
    double squaredNorm = 0.0;
    for (int row = 0; row < system.A.n; row++) {
        double lhs = 0.0;
        for (MatrixEntry* entry = system.A.rowHead[row];
             entry != nullptr; entry = entry->next) {
            lhs += entry->value * x[static_cast<size_t>(entry->col)];
        }
        // 计算该行残差: r_row = (Ax)_row - b_row
        double residual = lhs - system.b[static_cast<size_t>(row)];
        // 累加平方范数: ||r||² = Σ r_row²
        squaredNorm += residual * residual;
    }
    return sqrt(squaredNorm);
}

//计算phi(x) = 0.5 * ||r||², 其中 r = Ax - b 是残差向量
double meritFunction(const DcConvergenceProblem& problem,
                     const vector<double>& x,
                     const DcConvergenceOptions& options,
                     double sourceScale,
                     double junctionGmin) {
    double norm = residualNorm(problem, x, options, sourceScale,
                               junctionGmin);
    return 0.5 * norm * norm;
}

void printTrace(const CircuitIndex& index,
                const vector<double>& x,
                const vector<string>& traceVariables) {
    if (traceVariables.empty()) {
        return;
    }

    cout << "         trace";
    for (const string& rawName : traceVariables) {
        string name = toUpperCopy(rawName);
        if (name.size() < 2 || name[1] != '(') {
            name = "V(" + name + ")";
        }
        int variableIndex = -1;
        for (size_t i = 0; i < index.variableNames.size(); i++) {
            if (index.variableNames[i] == name) {
                variableIndex = static_cast<int>(i);
                break;
            }
        }
        if (variableIndex < 0) {
            cout << "  " << name << "=<missing>";
        } else {
            cout << "  " << name << "="
                 << setprecision(10) << x[static_cast<size_t>(variableIndex)];
        }
    }
    cout << endl;
}

void accumulateResult(DcConvergenceResult& total,
                      const DcConvergenceResult& attempt) {
    total.iterations += attempt.iterations;
    total.maxUpdate = attempt.maxUpdate;
    total.residualNorm = attempt.residualNorm;
    total.solution = attempt.solution;
    total.errorMessage = attempt.errorMessage;
}

} // namespace

//在某个条件下完整的牛顿迭代尝试，返回收敛结果
DcConvergenceResult solveNewtonAttempt(const DcConvergenceProblem& problem,
                                       const vector<double>& initialX,
                                       const DcConvergenceOptions& options,
                                       bool damped,
                                       double sourceScale,
                                       double junctionGmin,
                                       const string& strategy) {
    DcConvergenceResult result;
    result.strategy = strategy;
    result.solution = initialX;

    vector<double> x = initialX;
    for (int iter = 1; iter <= options.maxIterations; iter++) {
        try {
            NonlinearMnaOptions mnaOptions = problem.mnaOptions;
            mnaOptions.temperature = options.temperature;
            mnaOptions.sourceScale = sourceScale;
            mnaOptions.junctionGminOverride = junctionGmin;

            MnaSystem system = generateNonlinearMnaForIteration(
                problem.circuit, problem.index, problem.models, x, mnaOptions);
            DenseMatrix denseA = sparseToDense(system.A);
            vector<double> candidate = solveByGaussRowPivoting(denseA, system.b);
            if (!isFiniteVector(candidate)) {
                result.solution = x;
                result.errorMessage = "Newton 解向量出现非有限值";
                return result;
            }

            double updateScale = 1.0;
            vector<double> next = candidate;
            // dampedNR
            if (damped) {
                // Damped NR 不再使用固定 maxVoltageStep，而是只用
                // 真实非线性残差的 Armijo 条件回溯 alpha。
                double phiOld = meritFunction(problem, x, options,
                                              sourceScale, junctionGmin);
                double directionalDerivative = -2.0 * phiOld; // armijo条件里的导数在这里很巧合的是F的范数
                // 计算 Armijo backtracking 的步长缩放因子，α_{新} = α_{旧} × backtrackingFactor
                double backtrackingFactor = options.backtrackingFactor;
                if (backtrackingFactor <= 0.0 ||
                    backtrackingFactor >= 1.0) {
                    backtrackingFactor = 0.5;
                }

                bool accepted = false;
                while (updateScale >= options.minimumLineSearchScale) {
                    next.resize(x.size());
                    for (size_t i = 0; i < next.size(); i++) {
                        next[i] = x[i] +
                                  updateScale * (candidate[i] - x[i]);
                    }
                    if (!isFiniteVector(next)) {
                        updateScale *= backtrackingFactor;
                        continue;
                    }

                    double phiTrial = meritFunction(
                        problem, next, options, sourceScale, junctionGmin);
                    if (!isfinite(phiTrial)) {
                        updateScale *= backtrackingFactor;
                        continue;
                    }
                    // Armijo条件: phi(next) <= phi(x) + c * alpha * directionalDerivative
                    double armijoBound =
                        phiOld + options.armijoCoefficient *
                                     updateScale * directionalDerivative;
                    if (phiTrial <= armijoBound) {
                        accepted = true;
                        break;
                    }
                    updateScale *= backtrackingFactor;
                }

                if (!accepted) {
                    result.solution = x;
                    result.errorMessage =
                        "Armijo line search 找不到可接受的步长";
                    return result;
                }
            }
            if (!isFiniteVector(next)) {
                result.solution = x;
                result.errorMessage = "Newton 更新后解向量出现非有限值";
                return result;
            }
            double updateRatio = maxNormalizedUpdate(problem.index, x, next, options);
            double nextResidualNorm = residualNorm(problem, next, options,
                                                   sourceScale, junctionGmin);
            if (!isfinite(updateRatio)) {
                result.solution = x;
                result.errorMessage = "Newton 更新量出现非有限值";
                return result;
            }

            if (options.printIterations) {
                cout << "[" << strategy << "] iter " << setw(3) << iter
                     << "  max_update/tol = " << setprecision(8)
                     << updateRatio
                     << "  residual_l2 = " << nextResidualNorm << endl;
                if (damped && updateScale < 1.0) {
                    cout << "         Armijo alpha = "
                         << setprecision(8) << updateScale << endl;
                }
                printTrace(problem.index, next, options.traceVariables);
            }

            result.iterations = iter;
            result.maxUpdate = updateRatio;
            result.residualNorm = nextResidualNorm;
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

    return result;
}

DcConvergenceResult solveDampedNewton(const DcConvergenceProblem& problem,
                                      const vector<double>& initialX,
                                      const DcConvergenceOptions& options) {
    return solveNewtonAttempt(problem, initialX, options, true, 1.0, -1.0,
                               "damped NR");
}

DcConvergenceResult solveSourceStepping(const DcConvergenceProblem& problem,
                                        const vector<double>& initialX,
                                        const DcConvergenceOptions& options) {
    DcConvergenceResult result;
    result.strategy = "source stepping";
    result.solution = initialX;

    // 先求所有独立源为零的问题。
    DcConvergenceResult zeroSource = solveNewtonAttempt(
        problem, initialX, options, true, 0.0, -1.0,
        "source stepping lambda=0");
    accumulateResult(result, zeroSource);
    if (!zeroSource.converged) {
        return result;
    }

    vector<double> x = zeroSource.solution;
    double lambda = 0.0;
    double step = max(options.sourceStepInitial, options.sourceStepMin);

    while (lambda < 1.0) {
        double trialLambda = min(1.0, lambda + step); //最大即1.0
        DcConvergenceResult attempt = solveNewtonAttempt(
            problem, x, options, true, trialLambda, -1.0,
            "source stepping lambda=" + to_string(trialLambda));
        accumulateResult(result, attempt);

        if (attempt.converged) {
            x = attempt.solution;
            lambda = trialLambda;
            if (lambda >= 1.0) {
                result.converged = true;
                result.solution = x;
                return result;
            }

            double nextStep = step;
            int growthIterationLimit =
                max(1, options.sourceStepGrowthIterationLimit);
            if (attempt.iterations <= growthIterationLimit) {
                nextStep *= max(1.0, options.sourceStepGrowth);
            }
            step = min(1.0 - lambda,  //防止超过剩余距离
                       max(options.sourceStepMin, nextStep));
        } else {
            step *= 0.5;
            if (step < options.sourceStepMin) {
                result.solution = attempt.solution;
                return result;
            }
        }
    }

    result.converged = true;
    result.solution = x;
    return result;
}

DcConvergenceResult solveJunctionGminStepping(
    const DcConvergenceProblem& problem,
    const vector<double>& initialX,
    const DcConvergenceOptions& options) {
    DcConvergenceResult result;
    result.strategy = "junction gmin stepping";
    result.solution = initialX;

    double target = max(0.0, options.junctionGminTarget);
    double gmin = max(target, options.junctionGminInitial);
    // 每次迭代gmin缩小的倍数
    double reduction = options.junctionGminReduction;
    if (reduction <= 0.0 || reduction >= 1.0) {
        reduction = 0.1;
    }

    vector<double> x = initialX;
    while (true) {
        DcConvergenceResult attempt = solveNewtonAttempt(
            problem, x, options, true, 1.0, gmin,
            "junction gmin=" + formatScientific(gmin));
        accumulateResult(result, attempt);

        if (!attempt.converged) {
            result.solution = attempt.solution;
            return result;
        }

        x = attempt.solution;
        if (gmin <= target) {
            result.converged = true;
            result.solution = x;
            return result;
        }

        gmin = max(target, gmin * reduction);
    }
}
