#include "nonlinear_solver.h"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

#include "lu.h"
#include "nonlinear_mna.h"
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

bool isVoltageUnknown(const string& variableName) {
    return variableName.size() >= 2 && variableName[0] == 'V' && variableName[1] == '(';
}

double toleranceForVariable(const string& variableName,
                            double oldValue,
                            double newValue,
                            const NonlinearSolverOptions& options) {
    double absTol = isVoltageUnknown(variableName)
                        ? options.voltageTolerance
                        : options.currentTolerance;

    // 组合容差的意图：
    //  接近 0 时由 absTol 兜底，避免相对误差在零附近变得过严；
    //  数值较大时由 relativeTolerance * scale 反映变量本身的量级。
    //  因此这里使用 absTol + relTol*scale，而不是取 min。
    double scale = max(fabs(oldValue), fabs(newValue));
    return absTol + options.relativeTolerance * scale;
}

double maxNormalizedUpdate(const CircuitIndex& index,
                           const vector<double>& oldX,
                           const vector<double>& newX,
                           const NonlinearSolverOptions& options) {
    if (oldX.size() != newX.size() || oldX.size() != index.variableNames.size()) {
        throw runtime_error("收敛检查时解向量长度不一致");
    }

    double maxRatio = 0.0;
    for (size_t i = 0; i < newX.size(); i++) {
        double diff = fabs(newX[i] - oldX[i]);
        double tol = toleranceForVariable(index.variableNames[i], oldX[i], newX[i], options);

        // diff / tol <= 1 等价于 diff <= tol。
        // 返回所有变量里最大的归一化更新量；上层用 <= 1 判断
        // 本轮更新是否已经全部小于各自的容差。
        maxRatio = max(maxRatio, diff / tol);
    }
    return maxRatio;
}

double voltageStepScale(const CircuitIndex& index,
                        const vector<double>& oldX,
                        const vector<double>& candidateX,
                        const NonlinearSolverOptions& options) {
    if (!options.limitVoltageStep || options.maxVoltageStep <= 0.0) {
        return 1.0;
    }

    // 这个函数只负责计算阻尼比例 scale。
    // 做法很粗暴：找出本轮所有电压未知量里最大的 Newton 跳变，
    // 如果它超过 maxVoltageStep，就按比例缩小整步更新。
    double maxVoltageDelta = 0.0;
    for (size_t i = 0; i < candidateX.size(); i++) {
        if (isVoltageUnknown(index.variableNames[i])) {
            maxVoltageDelta = max(maxVoltageDelta, fabs(candidateX[i] - oldX[i]));
        }
    }

    if (maxVoltageDelta <= options.maxVoltageStep) {
        return 1.0;
    }

    // 例如最大电压跳变是 5 V，而每轮最多允许 0.5 V，
    // 那 scale = 0.5 / 5 = 0.1。
    return options.maxVoltageStep / maxVoltageDelta;
}

vector<double> dampedUpdate(const CircuitIndex& index,
                            const vector<double>& oldX,
                            const vector<double>& candidateX,
                            const NonlinearSolverOptions& options,
                            double& scale) {
    if (oldX.size() != candidateX.size()) {
        throw runtime_error("阻尼更新时解向量长度不一致");
    }

    scale = voltageStepScale(index, oldX, candidateX, options);
    vector<double> damped = oldX;
    for (size_t i = 0; i < damped.size(); i++) {
        // voltageStepScale 计算 scale，dampedUpdate 应用 scale。
        // 两者共同实现简单阻尼：
        //     x_next = x_old + scale * (x_candidate - x_old)
        // 这里 scale 是按电压步长算出来的，但会统一作用到所有未知量，
        // 这样可以保留 Newton 更新方向。
        damped[i] = oldX[i] + scale * (candidateX[i] - oldX[i]);
    }
    return damped;
}

void printIterationLine(int iteration, double maxUpdateRatio) {
    cout << "iter " << setw(3) << iteration
         << "  max_update/tol = " << setprecision(8) << maxUpdateRatio << endl;
}

string canonicalTraceVariableName(const string& variableName) {
    string upper = toUpperCopy(variableName);
    if (upper.size() >= 2 && upper[1] == '(') {
        return upper;
    }
    return "V(" + upper + ")";
}

int findVariableIndex(const CircuitIndex& index, const string& variableName) {
    for (size_t i = 0; i < index.variableNames.size(); i++) {
        if (index.variableNames[i] == variableName) {
            return static_cast<int>(i);
        }
    }
    return -1;
}

void printIterationTrace(const CircuitIndex& index,
                         const vector<double>& x,
                         const vector<string>& traceVariables) {
    if (traceVariables.empty()) {
        return;
    }

    cout << "         trace";
    for (const string& rawName : traceVariables) {
        string variableName = canonicalTraceVariableName(rawName);
        int variableIndex = findVariableIndex(index, variableName);
        if (variableIndex < 0) {
            cout << "  " << variableName << "=<missing>";
        } else {
            cout << "  " << variableName << "="
                 << setprecision(10) << x[static_cast<size_t>(variableIndex)];
        }
    }
    cout << endl;
}

} // namespace

NonlinearSolveResult solveNonlinearDc(const list<Element>& circuit,
                                      const NonlinearSolverOptions& options) {
    checkSupportedNonlinearDcCircuit(circuit);

    // 从所有元件实例行登记节点和支路电流，分配 MNA 未知量下标。
    CircuitIndex index = buildCircuitIndex(circuit);

    NonlinearSolveResult result;
    result.index = index;

    // 纯线性电路：直接一次求解，跳过 NR 迭代。
    if (!hasNonlinearDevice(circuit)) {
        MnaSystem system = generateMNA(circuit);
        DenseMatrix denseA = sparseToDense(system.A);
        vector<double> x = solveByGaussRowPivoting(denseA, system.b);
        result.converged = true;
        result.iterations = 0;
        result.solution = x;
        return result;
    }

    // 第一遍扫描：从 .MODEL 行建立模型库（二极管 / MOS 默认参数）。
    NonlinearModelLibrary models = buildNonlinearModelLibrary(circuit);
    // 初始解全零（冷启动）。
    vector<double> x(index.variableNames.size(), 0.0);

    NonlinearMnaOptions mnaOptions;
    mnaOptions.temperature = options.temperature;

    result.solution = x;

    // Newton-Raphson 迭代主循环。
    for (int iter = 1; iter <= options.maxIterations; iter++) {
        // 线性化：二极管/MOS 在当前 bias 点替换为 companion model，
        // 叠加所有线性元件的 stamp，生成该迭代步的 MNA 稀疏系统。
        MnaSystem system = generateNonlinearMnaForIteration(circuit, index, models,
                                                            x, mnaOptions);
        // 求解：稀疏 A 转 dense，Gauss 行 pivot LU 求解。
        DenseMatrix denseA = sparseToDense(system.A);
        vector<double> xCandidate = solveByGaussRowPivoting(denseA, system.b);

        // 阻尼：Newton 步可能过大导致发散，限制每步电压跳变上限。
        double updateScale = 1.0;
        vector<double> xNext = dampedUpdate(index, x, xCandidate, options, updateScale);
        // 收敛判断：每个未知量的变化量除以各自的容差，取最大比值。
        double updateRatio = maxNormalizedUpdate(index, x, xNext, options);

        if (options.printIterations) {
            printIterationLine(iter, updateRatio);
            if (updateScale < 1.0) {
                cout << "         voltage step scale = " << setprecision(8)
                     << updateScale << endl;
            }
            printIterationTrace(index, xNext, options.traceVariables);
        }

        result.iterations = iter;
        result.maxUpdate = updateRatio;
        result.solution = xNext;

        if (updateRatio <= 1.0) {
            result.converged = true;
            return result;
        }

        // 未收敛：用阻尼后的解作为下一轮迭代的起点。
        x = xNext;
    }

    // 达到最大迭代次数仍未收敛。
    result.converged = false;
    return result;
}

void printNonlinearSolution(const NonlinearSolveResult& result) {
    cout << "\n--- Nonlinear DC solution ---" << endl;
    cout << "converged: " << (result.converged ? "yes" : "no") << endl;
    cout << "iterations: " << result.iterations << endl;
    cout << "max_update/tol: " << setprecision(8) << result.maxUpdate << endl;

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
