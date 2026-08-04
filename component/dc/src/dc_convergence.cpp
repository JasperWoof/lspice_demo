#include "dc_convergence.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <optional>
#include <sstream>
#include <stdexcept>

using namespace std;

namespace {

//按科学技术法输出
string formatScientific(double value) {
    ostringstream out;
    out << scientific << setprecision(3) << value;
    return out.str();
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

} // namespace

void accumulateResult(DcConvergenceResult& total,
                      const DcConvergenceResult& attempt) {
    total.iterations += attempt.iterations;
    total.maxUpdate = attempt.maxUpdate;
    total.residualNorm = attempt.residualNorm;
    total.solution = attempt.solution;
    total.errorMessage = attempt.errorMessage;
}

//在某个条件下完整的牛顿迭代尝试，返回收敛结果
DcConvergenceResult solveNewtonAttempt(const DcConvergenceProblem& problem,
                                       const vector<double>& initialX,
                                       const DcConvergenceOptions& options,
                                       bool damped,
                                       double sourceScale,
                                       double junctionGmin,
                                       double groundGmin,
                                       const string& strategy) {
    // 线性矩阵 A 由 solver 在循环外 stamp 一次。source stepping 每阶段
    // 仅缩放独立源 RHS；常规 NR 和 gmin stepping 直接复用该 base。
    const MnaSystem* linearBase = &problem.linearBase;
    optional<MnaSystem> scaledLinearBase;
    if (sourceScale != 1.0) {
        // source stepping 只缩放独立 I/V 源的 RHS；线性矩阵 A 保持不变。
        scaledLinearBase = cloneMnaSystem(problem.linearBase);
        for (double& rhsValue : scaledLinearBase->b) {
            rhsValue *= sourceScale;
        }
        linearBase = &*scaledLinearBase;
    }
    DcConvergenceProblem stagedProblem{
        problem.instances, *linearBase, problem.mnaOptions};
    NewtonProblem newtonProblem{
        stagedProblem.linearBase.index,
        [&](const vector<double>& x) {
            NonlinearMnaOptions mnaOptions = stagedProblem.mnaOptions;
            mnaOptions.temperature = options.temperature;
            mnaOptions.junctionGminOverride = junctionGmin;
            mnaOptions.groundGmin = groundGmin;
            return generateNonlinearMnaForIteration(
                stagedProblem.linearBase, stagedProblem.instances, x, mnaOptions);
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
                double updateScale, const vector<double>& solution) {
                cout << "[" << strategy << "] iter " << setw(3) << iteration
                     << "  max_update/tol = " << setprecision(8)
                     << updateRatio << "  residual_l2 = " << residualNorm
                     << endl;
                if (damped && updateScale < 1.0) {
                    cout << "         Armijo alpha = " << setprecision(8)
                         << updateScale << endl;
                }
                printTrace(stagedProblem.linearBase.index, solution,
                           options.traceVariables);
            };
    }
    NewtonResult newton = solveNewton(newtonProblem, initialX, newtonOptions,
                                      damped);
    DcConvergenceResult result;
    result.converged = newton.converged;
    result.iterations = newton.iterations;
    result.maxUpdate = newton.maxUpdate;
    result.residualNorm = newton.residualNorm;
    result.solution = newton.solution;
    result.strategy = strategy;
    result.errorMessage = newton.errorMessage;
    return result;
}

DcConvergenceResult solveDampedNewton(const DcConvergenceProblem& problem,
                                      const vector<double>& initialX,
                                      const DcConvergenceOptions& options) {
    return solveNewtonAttempt(problem, initialX, options, true, 1.0, -1.0,
                               0.0, "damped NR");
}

DcConvergenceResult solveSourceStepping(const DcConvergenceProblem& problem,
                                        const vector<double>& initialX,
                                        const DcConvergenceOptions& options) {
    DcConvergenceResult result;
    result.strategy = "source stepping";
    result.solution = initialX;

    // 先求所有独立源为零的问题。
    DcConvergenceResult zeroSource = solveNewtonAttempt(
        problem, initialX, options, true, 0.0, -1.0, 0.0,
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
            problem, x, options, true, trialLambda, -1.0, 0.0,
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
            problem, x, options, true, 1.0, gmin, 0.0,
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

DcConvergenceResult solveGroundGminStepping(
    const DcConvergenceProblem& problem,
    const vector<double>& initialX,
    const DcConvergenceOptions& options) {
    DcConvergenceResult result;
    result.strategy = "ground gmin stepping";
    result.solution = initialX;

    double target = max(0.0, options.groundGminTarget);
    double gmin = max(target, options.groundGminInitial);
    double reduction = options.groundGminReduction;
    if (reduction <= 0.0 || reduction >= 1.0) {
        reduction = 0.1;
    }

    vector<double> x = initialX;
    while (true) {
        DcConvergenceResult attempt = solveNewtonAttempt(
            problem, x, options, true, 1.0, -1.0, gmin,
            "ground gmin=" + formatScientific(gmin));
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
