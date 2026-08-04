#include "newton.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

using namespace std;

namespace {

bool isVoltageUnknown(const string& variableName) {
    return variableName.size() >= 2 && variableName[0] == 'V' &&
           variableName[1] == '(';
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
                            const NewtonOptions& options) {
    double absoluteTolerance = isVoltageUnknown(variableName)
                                   ? options.voltageTolerance
                                   : options.currentTolerance;
    return absoluteTolerance +
           options.relativeTolerance * max(fabs(oldValue), fabs(newValue));
}

double maxNormalizedUpdate(const CircuitIndex& index,
                           const vector<double>& oldX,
                           const vector<double>& newX,
                           const NewtonOptions& options) {
    double maximum = 0.0;
    for (size_t i = 0; i < newX.size(); ++i) {
        double tolerance = toleranceForVariable(index.variableNames[i], oldX[i],
                                                newX[i], options);
        maximum = max(maximum, fabs(newX[i] - oldX[i]) / tolerance);
    }
    return maximum;
}

double residualNorm(const NewtonProblem& problem, const vector<double>& x) {
    MnaSystem system = problem.generateSystem(x);
    vector<double> residual = computeMnaResidual(system, x);
    double squaredNorm = 0.0;
    for (double value : residual) {
        squaredNorm += value * value;
    }
    return sqrt(squaredNorm);
}

double meritFunction(const NewtonProblem& problem, const vector<double>& x) {
    double norm = residualNorm(problem, x);
    return 0.5 * norm * norm;
}

} // namespace

vector<double> solveLinearMna(const MnaSystem& system,
                              const SparseLuOptions& options) {
    CscMatrix csc = sparseToCscMatrix(system.A);
    SparseLuFactorization factorization;
    factorization.analyze(csc, options);
    factorization.factorize(csc);
    return factorization.solve(system.b);
}

NewtonResult solveNewton(const NewtonProblem& problem,
                         const vector<double>& initialX,
                         const NewtonOptions& options,
                         bool damped) {
    NewtonResult result;
    result.solution = initialX;
    SparseLuFactorization factorization;
    vector<double> x = initialX;

    for (int iteration = 1; iteration <= options.maxIterations; ++iteration) {
        try {
            MnaSystem system = problem.generateSystem(x);
            CscMatrix csc = sparseToCscMatrix(system.A);
            if (!factorization.hasSymbolicAnalysis()) {
                factorization.analyze(csc, options.sparseLu);
            }
            factorization.factorize(csc);
            vector<double> candidate = factorization.solve(system.b);
            if (!isFiniteVector(candidate)) {
                result.solution = x;
                result.errorMessage = "Newton 解向量出现非有限值";
                return result;
            }

            double updateScale = 1.0;
            vector<double> next = candidate;
            if (damped) {
                double phiOld = meritFunction(problem, x);
                double directionalDerivative = -2.0 * phiOld;
                bool accepted = false;
                while (updateScale >= options.minimumLineSearchScale) {
                    for (size_t i = 0; i < next.size(); ++i) {
                        next[i] = x[i] + updateScale * (candidate[i] - x[i]);
                    }
                    if (!isFiniteVector(next)) {
                        updateScale *= options.backtrackingFactor;
                        continue;
                    }
                    double phiTrial = meritFunction(problem, next);
                    if (isfinite(phiTrial) &&
                        phiTrial <= phiOld + options.armijoCoefficient *
                                          updateScale * directionalDerivative) {
                        accepted = true;
                        break;
                    }
                    updateScale *= options.backtrackingFactor;
                }
                if (!accepted) {
                    result.solution = x;
                    result.errorMessage =
                        "Armijo line search 找不到可接受的步长";
                    return result;
                }
            }

            double updateRatio = maxNormalizedUpdate(problem.index, x, next,
                                                      options);
            double nextResidualNorm = residualNorm(problem, next);
            result.iterations = iteration;
            result.maxUpdate = updateRatio;
            result.residualNorm = nextResidualNorm;
            result.solution = next;

            if (options.reportIteration) {
                options.reportIteration(iteration, updateRatio, nextResidualNorm,
                                        updateScale, next);
            }
            if (updateRatio <= 1.0 &&
                nextResidualNorm <= options.residualTolerance) {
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
    result.errorMessage = "Newton 达到最大迭代次数";
    return result;
}
