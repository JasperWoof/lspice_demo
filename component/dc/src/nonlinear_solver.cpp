#include "nonlinear_solver.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

#include "CEPTA.h"
#include "homotopy.h"
#include "../../SparseLU/sparse_lu.h"
#include "../../parse/inc/argument_parse.h"

using namespace std;

namespace {

bool isSupportedNonlinearDcElement(const Element& e) {
    switch (e.type) {
        case '.': case 'R': case 'C': case 'L': case 'V': case 'I':
        case 'G': case 'E': case 'F': case 'H': case 'D': case 'Q':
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
    }
}

bool hasNonlinearDevice(const InstanceArguments& instances) {
    return !instances.diodes.empty() || !instances.bjts.empty() ||
           !instances.mos1.empty() || !instances.mos2.empty();
}

// 默认初值全为 0；--initial 指定时直接使用调用方按 CircuitIndex 排好的向量。
vector<double> initialXForIndex(const CircuitIndex& index,
                                const vector<double>& initialGuess) {
    if (!initialGuess.empty()) {
        return initialGuess;
    }
    return vector<double>(index.variableNames.size(), 0.0);
}

void copyConvergenceResult(NonlinearSolveResult& result,
                           const DcConvergenceResult& convergence) {
    result.converged = convergence.converged;
    result.iterations = convergence.iterations;
    result.maxUpdate = convergence.maxUpdate;
    result.residualNorm = convergence.residualNorm;
    result.solution = convergence.solution;
    result.strategy = convergence.strategy;
    result.errorMessage = convergence.errorMessage;
}

DcConvergenceResult solveForcedStrategy(
    const DcConvergenceProblem& problem,
    const vector<double>& initialX,
    const NonlinearSolverOptions& options) {
    using StrategyMode = NonlinearSolverOptions::StrategyMode;

    switch (options.strategyMode) {
        case StrategyMode::NewtonOnly:
            return solveNewtonAttempt(
                problem, initialX, options, false, 1.0, -1.0, 0.0, "NR");
        case StrategyMode::DampedNewtonOnly:
            return solveDampedNewton(problem, initialX, options);
        case StrategyMode::SourceSteppingOnly:
            return solveSourceStepping(problem, initialX, options);
        case StrategyMode::JunctionGminSteppingOnly:
            return solveJunctionGminStepping(problem, initialX, options);
        case StrategyMode::GroundGminSteppingOnly:
            return solveGroundGminStepping(problem, initialX, options);
        case StrategyMode::CeptaOnly:
            return solveCepta(problem, initialX, options);
        case StrategyMode::HomotopyOnly:
            return solveHomotopyArclength(problem, initialX, options);
        case StrategyMode::Auto:
            break;
    }

    DcConvergenceResult result;
    result.strategy = "disabled";
    result.solution = initialX;
    result.errorMessage = "内部错误：Auto 模式不应该进入 forced strategy";
    return result;
}

#ifdef NONLINEAR_SOLVER_MAIN
void printUsage(const char* programName) {
    cerr << "usage: " << programName << " [NETLIST]"
         << " [--only nr|damped|source|gmin|ground-gmin|cepta|homotopy|auto]"
         << " [--multi homotopy|--multi-homotopy]"
         << " [--only-nr] [--only-damped-nr] [--only-source]"
         << " [--only-gmin] [--PTA-only] [--only-homotopy] [--auto]"
         << " [--max-steps N] [--max-solutions N]"
         << " [--step-initial X] [--step-min X] [--step-max X]"
         << " [--cepta-h0 X] [--cepta-c0 X] [--cepta-rv0 X]"
         << " [--cepta-l0 X] [--cepta-gv0 X] [--cepta-tau X]"
         << " [--cepta-grow X]"
         << " [--initial X1,X2,...]"
         << " [--verbose]"
         << " [TRACE_VAR ...]" << endl;
}

int parseIntOption(const string& optionName, const char* valueText) {
    try {
        size_t consumed = 0;
        int value = stoi(valueText, &consumed);
        if (consumed != string(valueText).size()) {
            throw invalid_argument("trailing text");
        }
        return value;
    } catch (const exception&) {
        throw runtime_error(optionName + " 需要整数参数");
    }
}

double parseDoubleOption(const string& optionName, const char* valueText) {
    try {
        size_t consumed = 0;
        double value = stod(valueText, &consumed);
        if (consumed != string(valueText).size()) {
            throw invalid_argument("trailing text");
        }
        return value;
    } catch (const exception&) {
        throw runtime_error(optionName + " 需要数值参数");
    }
}

vector<double> parseInitialGuess(const char* valueText) {
    vector<double> values;
    string text = valueText;
    size_t begin = 0;
    while (begin < text.size()) {
        size_t end = text.find(',', begin);
        string token = text.substr(begin, end - begin);
        values.push_back(parseDoubleOption("--initial", token.c_str()));
        if (end == string::npos) {
            break;
        }
        begin = end + 1;
    }
    return values;
}

void setStrategyMode(NonlinearSolverOptions& options,
                     const string& strategyName) {
    string normalizedName = strategyName;
    for (char& ch : normalizedName) {
        ch = static_cast<char>(
            tolower(static_cast<unsigned char>(ch)));
    }

    using StrategyMode = NonlinearSolverOptions::StrategyMode;
    if (normalizedName == "auto" || normalizedName == "all") {
        options.strategyMode = StrategyMode::Auto;
    } else if (normalizedName == "nr") {
        options.strategyMode = StrategyMode::NewtonOnly;
    } else if (normalizedName == "damped" ||
               normalizedName == "damped-nr") {
        options.strategyMode = StrategyMode::DampedNewtonOnly;
    } else if (normalizedName == "source" ||
               normalizedName == "source-stepping") {
        options.strategyMode = StrategyMode::SourceSteppingOnly;
    } else if (normalizedName == "gmin" ||
               normalizedName == "gmin-stepping" ||
               normalizedName == "junction-gmin") {
        options.strategyMode = StrategyMode::JunctionGminSteppingOnly;
    } else if (normalizedName == "ground-gmin" ||
               normalizedName == "ground-gmin-stepping" ||
               normalizedName == "gnd-gmin") {
        options.strategyMode = StrategyMode::GroundGminSteppingOnly;
    } else if (normalizedName == "cepta" || normalizedName == "pta") {
        options.strategyMode = StrategyMode::CeptaOnly;
    } else if (normalizedName == "homotopy") {
        options.strategyMode = StrategyMode::HomotopyOnly;
    } else {
        throw runtime_error("未知 nonlinear DC 策略: " + strategyName);
    }
}

void setMultiMode(NonlinearSolverOptions& options,
                  const string& strategyName,
                  bool& multiMode) {
    string normalizedName = strategyName;
    for (char& ch : normalizedName) {
        ch = static_cast<char>(
            tolower(static_cast<unsigned char>(ch)));
    }

    if (normalizedName != "homotopy") {
        throw runtime_error("未知 nonlinear DC 多解策略: " + strategyName);
    }

    multiMode = true;
    options.homotopy.enable = true;

    // 多解 homotopy 需要在 fold 附近更谨慎；沿用原 multi runner 的默认值。
    options.homotopy.stepInitial = 0.05;
    options.homotopy.stepMax = 0.2;
}

void applyNetlistDcSettings(const DirectiveArguments& directives,
                            NonlinearSolverOptions& options) {
    if (directives.temperatureCelsius.has_value()) {
        options.temperature = *directives.temperatureCelsius + 273.15;
    }
    auto setPositive = [&](const char* name, double& target) {
        auto it = directives.options.find(name);
        if (it == directives.options.end() || it->second.empty()) return;
        double value = parseValue(it->second);
        if (value <= 0.0) throw runtime_error(string(".") + name + " 需要正数");
        target = value;
    };
    setPositive("RELTOL", options.relativeTolerance);
    setPositive("VNTOL", options.voltageTolerance);
    setPositive("ABSTOL", options.currentTolerance);
    auto iterationLimit = directives.options.find("ITL4");
    if (iterationLimit != directives.options.end() && !iterationLimit->second.empty()) {
        options.maxIterations = static_cast<int>(parseValue(iterationLimit->second));
    }
}

void applyPseudoTransientSettings(const PseudoTransientArguments& command,
                                  NonlinearSolverOptions& options) {
    const map<string, double>& values = command.parameters;
    auto copy = [&](const char* name, double& target) {
        auto it = values.find(name);
        if (it != values.end()) target = it->second;
    };
    copy("INITSTEP", options.cepta.stepInitial);
    copy("MINSTEP", options.cepta.stepMin);
    copy("MAXSTEP", options.cepta.stepMax);
    copy("TAU", options.cepta.timeConstant);
    // 历史 .PSTRAN 的 convval 是最终工作点的收敛门限；当前 CEPTA 以
    // target MNA residual 判断结束，故映射到同一条电流/残差容差。
    copy("CONVVAL", options.currentTolerance);
    auto endtime = values.find("ENDTIME");
    if (endtime != values.end() && endtime->second > 0.0 &&
        options.cepta.stepInitial > 0.0) {
        options.cepta.maxSteps = max(
            1, static_cast<int>(ceil(endtime->second / options.cepta.stepInitial)));
    }
}

double solutionVariable(const NonlinearSolveResult& result,
                        const string& requested) {
    string variable = toUpperCopy(requested);
    for (size_t i = 0; i < result.index.variableNames.size(); ++i) {
        if (toUpperCopy(result.index.variableNames[i]) == variable) return result.solution[i];
    }
    return numeric_limits<double>::quiet_NaN();
}

double printedDcValue(const NonlinearSolveResult& result, const string& expression) {
    string normalized = toUpperCopy(expression);
    if (normalized.size() >= 4 && normalized[0] == 'V' && normalized[1] == '(' &&
        normalized.back() == ')') {
        string nodes = normalized.substr(2, normalized.size() - 3);
        size_t comma = nodes.find(',');
        if (comma == string::npos) return solutionVariable(result, "V(" + nodes + ")");
        double positive = solutionVariable(result, "V(" + nodes.substr(0, comma) + ")");
        double negative = solutionVariable(result, "V(" + nodes.substr(comma + 1) + ")");
        if (nodes.substr(0, comma) == "0") positive = 0.0;
        if (nodes.substr(comma + 1) == "0") negative = 0.0;
        return positive - negative;
    }
    if (normalized.size() >= 4 && normalized[0] == 'I' && normalized[1] == '(' &&
        normalized.back() == ')') return solutionVariable(result, normalized);
    throw runtime_error(".PRINT DC 暂只支持 V(node[,node]) 与 I(source): " + expression);
}

int runDcSweep(const ParsedArguments& original,
               const NonlinearSolverOptions& options) {
    if (!original.directives.dcSweep.has_value()) return 1;
    const DcSweepArguments& sweep = *original.directives.dcSweep;
    vector<string> expressions;
    for (const PrintRequest& request : original.directives.printRequests) {
        if (request.analysis == "DC") {
            expressions.insert(expressions.end(), request.expressions.begin(), request.expressions.end());
        }
    }

    bool foundSource = false;
    for (const LinearInstance& instance : original.instances.linear) {
        if (instance.name == sweep.sourceName && (instance.type == 'V' || instance.type == 'I')) {
            foundSource = true;
            break;
        }
    }
    if (!foundSource) throw runtime_error(".DC 找不到独立源: " + sweep.sourceName);

    cout << "# " << sweep.sourceName;
    for (const string& expression : expressions) cout << " " << expression;
    cout << endl;
    bool allConverged = true;
    double tolerance = max({fabs(sweep.start), fabs(sweep.stop), 1.0}) * 1e-12;
    for (int point = 0;; ++point) {
        double value = sweep.start + static_cast<double>(point) * sweep.step;
        if (!(sweep.step > 0.0 ? value <= sweep.stop + tolerance :
                                value >= sweep.stop - tolerance)) {
            break;
        }
        ParsedArguments trial = original;
        for (LinearInstance& instance : trial.instances.linear) {
            if (instance.name == sweep.sourceName && (instance.type == 'V' || instance.type == 'I')) {
                instance.value = value;
                instance.valueText = to_string(value);
            }
        }
        NonlinearSolveResult result = solveNonlinearDc(trial, options);
        allConverged = allConverged && result.converged;
        cout << setprecision(12) << value;
        for (const string& expression : expressions) {
            cout << " " << printedDcValue(result, expression);
        }
        cout << endl;
    }
    return allConverged ? 0 : 2;
}
#endif

} // namespace

NonlinearSolveResult solveNonlinearDc(const list<Element>& circuit,
                                      const NonlinearSolverOptions& options) {
    checkSupportedNonlinearDcCircuit(circuit);
    return solveNonlinearDc(parseArguments(circuit), options);
}

NonlinearSolveResult solveNonlinearDc(const ParsedArguments& arguments,
                                      const NonlinearSolverOptions& options) {
    MnaSystem linearBase = generateMNA(arguments.instances);
    CircuitIndex index = linearBase.index;
    NonlinearSolveResult result;
    result.index = index;

    if (!hasNonlinearDevice(arguments.instances)) {
        result.solution = solveLinearMna(linearBase, options.sparseLu);
        result.converged = true;
        result.strategy = "linear";
        result.residualNorm = 0.0;
        return result;
    }

    NonlinearMnaOptions mnaOptions;
    mnaOptions.temperature = options.temperature;

    DcConvergenceProblem problem{arguments.instances, linearBase, mnaOptions};
    vector<double> initialX = initialXForIndex(index, options.initialGuess);

    using StrategyMode = NonlinearSolverOptions::StrategyMode;
    if (options.strategyMode != StrategyMode::Auto) {
        DcConvergenceResult attempt =
            solveForcedStrategy(problem, initialX, options);
        copyConvergenceResult(result, attempt);
        return result;
    }

    // 这里只编排策略顺序，具体循环和步长控制在 dc_convergence.cpp。
    // 每种 fallback 策略都从同一个冷启动初值开始，避免上一种
    // 失败策略留下的坏工作点污染后续策略。
    DcConvergenceResult attempt = solveNewtonAttempt(
        problem, initialX, options, false, 1.0, -1.0, 0.0, "NR");
    if (attempt.converged) {
        copyConvergenceResult(result, attempt);
        return result;
    }

    attempt = solveDampedNewton(problem, initialX, options);
    if (attempt.converged) {
        copyConvergenceResult(result, attempt);
        return result;
    }

    if (options.enableSourceStepping) {
        attempt = solveSourceStepping(problem, initialX, options);
        if (attempt.converged) {
            copyConvergenceResult(result, attempt);
            return result;
        }
    }

    if (options.enableGminStepping) {
        attempt = solveJunctionGminStepping(problem, initialX, options);
        if (attempt.converged) {
            copyConvergenceResult(result, attempt);
            return result;
        }
    }

    if (options.enableGroundGminStepping) {
        attempt = solveGroundGminStepping(problem, initialX, options);
        if (attempt.converged) {
            copyConvergenceResult(result, attempt);
            return result;
        }
    }

    if (options.homotopy.enable) {
        attempt = solveHomotopyArclength(problem, initialX, options);
    }

    copyConvergenceResult(result, attempt);
    return result;
}

NonlinearMultiSolveResult solveNonlinearDcMultiStable(
    const list<Element>& circuit,
    const NonlinearSolverOptions& options) {
    ParsedArguments parsed = parseArguments(circuit);
    MnaSystem linearBase = generateMNA(parsed.instances);
    CircuitIndex index = linearBase.index;
    NonlinearMultiSolveResult result;
    result.index = index;

    if (!hasNonlinearDevice(parsed.instances)) {
        result.solutions.push_back(solveLinearMna(linearBase, options.sparseLu));
        result.residualNorms.push_back(0.0);
        result.arcLengths.push_back(0.0);
        result.stepIndices.push_back(0);
        result.completed = true;
        result.strategy = "linear";
        return result;
    }

    NonlinearMnaOptions mnaOptions;
    mnaOptions.temperature = options.temperature;

    DcConvergenceProblem problem{parsed.instances, linearBase, mnaOptions};
    vector<double> initialX = initialXForIndex(index, options.initialGuess);

    HomotopyMultiSolutionResult homotopyResult =
        traceHomotopyArclengthSolutions(problem, initialX, options);

    result.completed = homotopyResult.completed;
    result.iterations = homotopyResult.iterations;
    result.acceptedSteps = homotopyResult.acceptedSteps;
    result.strategy = homotopyResult.strategy;
    result.errorMessage = homotopyResult.errorMessage;

    for (const HomotopySolutionRecord& record : homotopyResult.solutions) {
        result.solutions.push_back(record.solution);
        result.residualNorms.push_back(record.residualNorm);
        result.arcLengths.push_back(record.arcLength);
        result.stepIndices.push_back(record.stepIndex);
    }

    return result;
}

void printNonlinearSolution(const NonlinearSolveResult& result) {
    cout << "\n--- Nonlinear DC solution ---" << endl;
    cout << "converged: " << (result.converged ? "yes" : "no") << endl;
    cout << "strategy: " << result.strategy << endl;
    cout << "iterations: " << result.iterations << endl;
    cout << "max_update/tol: " << setprecision(8)
         << result.maxUpdate << endl;
    cout << "residual_l2: " << setprecision(8)
         << result.residualNorm << endl;
    if (!result.errorMessage.empty()) {
        cout << "last error: " << result.errorMessage << endl;
    }

    for (size_t i = 0; i < result.solution.size(); i++) {
        cout << setw(12) << result.index.variableNames[i]
             << " = " << setprecision(10) << result.solution[i] << endl;
    }
}

void printNonlinearMultiSolution(const NonlinearMultiSolveResult& result) {
    cout << "\n--- Nonlinear DC multi-solution ---" << endl;
    cout << "completed: " << (result.completed ? "yes" : "no") << endl;
    cout << "strategy: " << result.strategy << endl;
    cout << "iterations: " << result.iterations << endl;
    cout << "accepted_steps: " << result.acceptedSteps << endl;
    cout << "solutions: " << result.solutions.size() << endl;
    if (!result.errorMessage.empty()) {
        cout << "message: " << result.errorMessage << endl;
    }

    for (size_t k = 0; k < result.solutions.size(); k++) {
        cout << "\nsolution #" << (k + 1)
             << "  residual_l2 = " << setprecision(8)
             << result.residualNorms[k]
             << "  arclength = " << result.arcLengths[k]
             << "  step = " << result.stepIndices[k] << endl;
        for (size_t i = 0; i < result.solutions[k].size(); i++) {
            cout << setw(12) << result.index.variableNames[i]
                 << " = " << setprecision(10)
                 << result.solutions[k][i] << endl;
        }
    }
}

#ifdef NONLINEAR_SOLVER_MAIN
int main(int argc, char* argv[]) {
    list<Element> circuit;

    try {
        if (argc > 1 && string(argv[1]) == "--help") {
            printUsage(argv[0]);
            return 0;
        }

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

        ParsedArguments parsed = parseArguments(circuit);
        NonlinearSolverOptions options;
        // 网表内的 .TEMP/.OPTIONS 是默认值；后面的命令行参数仍可覆盖它们。
        applyNetlistDcSettings(parsed.directives, options);
        bool multiMode = false;
        bool verboseRequested = false;
        bool singleStrategyRequested = false;
        for (int i = 2; i < argc; i++) {
            string arg = argv[i];
            if (arg == "--help") {
                printUsage(argv[0]);
                return 0;
            } else if (arg == "--verbose") {
                verboseRequested = true;
                options.printIterations = true;
            } else if (arg == "--only") {
                if (i + 1 >= argc) {
                    throw runtime_error("--only 缺少策略名");
                }
                singleStrategyRequested = true;
                setStrategyMode(options, argv[++i]);
            } else if (arg == "--multi") {
                if (i + 1 >= argc) {
                    throw runtime_error("--multi 缺少策略名");
                }
                setMultiMode(options, argv[++i], multiMode);
            } else if (arg == "--only-nr") {
                singleStrategyRequested = true;
                setStrategyMode(options, "nr");
            } else if (arg == "--only-damped" ||
                       arg == "--only-damped-nr") {
                singleStrategyRequested = true;
                setStrategyMode(options, "damped");
            } else if (arg == "--only-source" ||
                       arg == "--only-source-stepping") {
                singleStrategyRequested = true;
                setStrategyMode(options, "source");
            } else if (arg == "--only-gmin" ||
                       arg == "--only-gmin-stepping") {
                singleStrategyRequested = true;
                setStrategyMode(options, "gmin");
            } else if (arg == "--PTA-only") {
                singleStrategyRequested = true;
                options.strategyMode = NonlinearSolverOptions::StrategyMode::CeptaOnly;
            } else if (arg == "--only-homotopy") {
                singleStrategyRequested = true;
                setStrategyMode(options, "homotopy");
            } else if (arg == "--multi-homotopy") {
                setMultiMode(options, "homotopy", multiMode);
            } else if (arg == "--auto") {
                singleStrategyRequested = true;
                setStrategyMode(options, "auto");
            } else if (arg == "--max-steps") {
                if (i + 1 >= argc) {
                    throw runtime_error("--max-steps 缺少参数");
                }
                options.homotopy.maxArclengthSteps =
                    parseIntOption(arg, argv[++i]);
            } else if (arg == "--max-solutions") {
                if (i + 1 >= argc) {
                    throw runtime_error("--max-solutions 缺少参数");
                }
                options.homotopy.maxSolutions =
                    parseIntOption(arg, argv[++i]);
            } else if (arg == "--initial") {
                if (i + 1 >= argc) {
                    throw runtime_error("--initial 缺少初值向量");
                }
                options.initialGuess = parseInitialGuess(argv[++i]);
            } else if (arg == "--step-initial") {
                if (i + 1 >= argc) {
                    throw runtime_error("--step-initial 缺少参数");
                }
                options.homotopy.stepInitial =
                    parseDoubleOption(arg, argv[++i]);
            } else if (arg == "--step-min") {
                if (i + 1 >= argc) {
                    throw runtime_error("--step-min 缺少参数");
                }
                options.homotopy.stepMin =
                    parseDoubleOption(arg, argv[++i]);
            } else if (arg == "--step-max") {
                if (i + 1 >= argc) {
                    throw runtime_error("--step-max 缺少参数");
                }
                options.homotopy.stepMax =
                    parseDoubleOption(arg, argv[++i]);
            } else if (arg == "--cepta-h0") {
                if (i + 1 >= argc) {
                    throw runtime_error("--cepta-h0 缺少参数");
                }
                options.cepta.stepInitial =
                    parseDoubleOption(arg, argv[++i]);
            } else if (arg == "--cepta-c0") {
                if (i + 1 >= argc) {
                    throw runtime_error("--cepta-c0 缺少参数");
                }
                options.cepta.pseudoCapacitance =
                    parseDoubleOption(arg, argv[++i]);
            } else if (arg == "--cepta-rv0") {
                if (i + 1 >= argc) {
                    throw runtime_error("--cepta-rv0 缺少参数");
                }
                options.cepta.initialSeriesResistance =
                    parseDoubleOption(arg, argv[++i]);
            } else if (arg == "--cepta-l0") {
                if (i + 1 >= argc) {
                    throw runtime_error("--cepta-l0 缺少参数");
                }
                options.cepta.pseudoInductance =
                    parseDoubleOption(arg, argv[++i]);
            } else if (arg == "--cepta-gv0") {
                if (i + 1 >= argc) {
                    throw runtime_error("--cepta-gv0 缺少参数");
                }
                options.cepta.initialParallelConductance =
                    parseDoubleOption(arg, argv[++i]);
            } else if (arg == "--cepta-tau") {
                if (i + 1 >= argc) {
                    throw runtime_error("--cepta-tau 缺少参数");
                }
                options.cepta.timeConstant =
                    parseDoubleOption(arg, argv[++i]);
            } else if (arg == "--cepta-grow") {
                if (i + 1 >= argc) {
                    throw runtime_error("--cepta-grow 缺少参数");
                }
                options.cepta.stepGrowthFactor =
                    parseDoubleOption(arg, argv[++i]);
            } else if (arg.rfind("--", 0) == 0) {
                throw runtime_error("未知参数: " + arg);
            } else {
                options.traceVariables.push_back(arg);
            }
        }

        if (multiMode) {
            if (singleStrategyRequested) {
                throw runtime_error("--multi 不能和 --only/--auto 单解策略混用");
            }
            if (!verboseRequested) {
                options.printIterations = false;
            }

            NonlinearMultiSolveResult result =
                solveNonlinearDcMultiStable(circuit, options);
            printNonlinearMultiSolution(result);
            return !result.solutions.empty() ? 0 : 2;
        }

        if (parsed.directives.dcSweep.has_value()) {
            if (singleStrategyRequested) {
                // 用户显式指定的策略优先；仍可在 sweep 中正常使用。
            } else if (parsed.directives.pseudoTransient.has_value()) {
                options.strategyMode = NonlinearSolverOptions::StrategyMode::CeptaOnly;
                applyPseudoTransientSettings(*parsed.directives.pseudoTransient, options);
            }
            if (!verboseRequested) options.printIterations = false;
            return runDcSweep(parsed, options);
        }

        if (!singleStrategyRequested && parsed.directives.pseudoTransient.has_value()) {
            options.strategyMode = NonlinearSolverOptions::StrategyMode::CeptaOnly;
            applyPseudoTransientSettings(*parsed.directives.pseudoTransient, options);
        }

        NonlinearSolveResult result = solveNonlinearDc(parsed, options);
        printNonlinearSolution(result);
        return result.converged ? 0 : 2;
    } catch (const exception& ex) {
        cerr << "nonlinear_solver 失败: " << ex.what() << endl;
        return 1;
    }
}
#endif
