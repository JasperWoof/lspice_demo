#include "nonlinear_solver.h"

#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

#include "lu.h"
#include "nonlinear_parse.h"

using namespace std;

namespace {

bool isSupportedNonlinearDcElement(const Element& e) {
    switch (e.type) {
        case '.':
        case 'R':
        case 'C':
        case 'L':
        case 'V':
        case 'I':
        case 'G':
        case 'E':
        case 'F':
        case 'H':
        case 'D':
        case 'M':
            return true;
        default:
            return false;
    }
}

void checkSupportedNonlinearDcCircuit(const list<Element>& circuit) {
    for (const Element& e : circuit) {
        if (!isSupportedNonlinearDcElement(e)) {
            throw runtime_error("nonlinear_solver 暂不支持元件: " + e.name);
        }
        if (e.type == 'Q') {
            throw runtime_error("nonlinear_solver 暂不支持 BJT: " + e.name);
        }
    }
}

bool hasNonlinearDevice(const list<Element>& circuit) {
    for (const Element& e : circuit) {
        if (e.type == 'D' || e.type == 'M' || e.type == 'Q') {
            return true;
        }
    }
    return false;
}

void copyConvergenceResult(NonlinearSolveResult& result,
                           const DcConvergenceResult& convergence) {
    result.converged = convergence.converged;
    result.iterations = convergence.iterations;
    result.maxUpdate = convergence.maxUpdate;
    result.solution = convergence.solution;
    result.strategy = convergence.strategy;
    result.errorMessage = convergence.errorMessage;
}

} // namespace

NonlinearSolveResult solveNonlinearDc(const list<Element>& circuit,
                                      const NonlinearSolverOptions& options) {
    checkSupportedNonlinearDcCircuit(circuit);

    CircuitIndex index = buildCircuitIndex(circuit);
    NonlinearSolveResult result;
    result.index = index;

    if (!hasNonlinearDevice(circuit)) {
        MnaSystem system = generateMNA(circuit);
        DenseMatrix denseA = sparseToDense(system.A);
        result.solution = solveByGaussRowPivoting(denseA, system.b);
        result.converged = true;
        result.strategy = "linear";
        return result;
    }

    NonlinearModelLibrary models = buildNonlinearModelLibrary(circuit);
    NonlinearMnaOptions mnaOptions;
    mnaOptions.temperature = options.temperature;

    DcConvergenceProblem problem{circuit, index, models, mnaOptions};
    vector<double> x(index.variableNames.size(), 0.0);

    // 这里只编排策略顺序，具体循环和步长控制在 dc_convergence.cpp。
    DcConvergenceResult attempt = solveNewtonAttempt(
        problem, x, options, false, 1.0, -1.0, "NR");
    if (attempt.converged) {
        copyConvergenceResult(result, attempt);
        return result;
    }

    attempt = solveDampedNewton(problem, attempt.solution, options);
    if (attempt.converged) {
        copyConvergenceResult(result, attempt);
        return result;
    }

    if (options.enableSourceStepping) {
        attempt = solveSourceStepping(problem, attempt.solution, options);
        if (attempt.converged) {
            copyConvergenceResult(result, attempt);
            return result;
        }
    }

    if (options.enableGminStepping) {
        attempt = solveJunctionGminStepping(problem, attempt.solution, options);
    }

    copyConvergenceResult(result, attempt);
    return result;
}

void printNonlinearSolution(const NonlinearSolveResult& result) {
    cout << "\n--- Nonlinear DC solution ---" << endl;
    cout << "converged: " << (result.converged ? "yes" : "no") << endl;
    cout << "strategy: " << result.strategy << endl;
    cout << "iterations: " << result.iterations << endl;
    cout << "max_update/tol: " << setprecision(8)
         << result.maxUpdate << endl;
    if (!result.errorMessage.empty()) {
        cout << "last error: " << result.errorMessage << endl;
    }

    for (size_t i = 0; i < result.solution.size(); i++) {
        cout << setw(12) << result.index.variableNames[i]
             << " = " << setprecision(10) << result.solution[i] << endl;
    }
}

#ifdef NONLINEAR_SOLVER_MAIN
int main(int argc, char* argv[]) {
    list<Element> circuit;

    try {
        if (argc > 1) {
            ifstream file(argv[1]);
            if (!file) {
                cerr << "无法打开网表文件: " << argv[1] << endl;
                return 1;
            }
            parseNetlist(file, circuit);
        } else {
            cout << "请从 stdin 输入非线性 DC 网表，以 .END 或 END 结束：" << endl;
            parseNetlist(cin, circuit);
        }

        NonlinearSolverOptions options;
        for (int i = 2; i < argc; i++) {
            options.traceVariables.push_back(argv[i]);
        }
        NonlinearSolveResult result = solveNonlinearDc(circuit, options);
        printNonlinearSolution(result);
        return result.converged ? 0 : 2;
    } catch (const exception& ex) {
        cerr << "nonlinear_solver 失败: " << ex.what() << endl;
        return 1;
    }
}
#endif
