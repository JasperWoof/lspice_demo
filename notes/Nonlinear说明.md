# Nonlinear Solver 说明

这份笔记对应：

- `component/dc/nonlinear/src/nonlinear_solver.h`
- `component/dc/nonlinear/src/nonlinear_solver.cpp`

目标是把整个 nonlinear DC solver 从入口到每个辅助函数都串起来。先记住一句话：

```text
nonlinear solver 每一轮都用当前解 x 计算 nonlinear device 的 companion model，
然后重新 stamp 出一个线性 MNA 方程 A*x_next=b，
再用已有的线性求解器解出新的 x_next，
最后检查是否收敛。
```

也就是：

```text
网表 circuit
  -> 解析 .MODEL 得到 diode/MOS 参数
  -> 建立固定的 MNA 变量编号 index
  -> 初值 x = 0
  -> 每轮迭代：
       1. 用当前 x 线性化 diode/MOS
       2. 重新 stamp 线性元件 + companion model
       3. 解线性方程 A*xCandidate=b
       4. 对 xCandidate 做阻尼，得到 xNext
       5. 判断 xNext 和 x 是否足够接近
       6. 如果不收敛，x = xNext，继续下一轮
```

---

## 1. 头文件 nonlinear_solver.h

头文件主要声明两个结构体和两个函数。

```cpp
struct NonlinearSolverOptions {
    int maxIterations = 100;
    double relativeTolerance = 1e-6;
    double voltageTolerance = 1e-9;
    double currentTolerance = 1e-12;
    double temperature = 300.0;
    bool limitVoltageStep = true;
    double maxVoltageStep = 0.5;
    bool printIterations = true;
};
```

这个结构体保存 nonlinear solver 的配置。

字段含义：

```text
maxIterations
    最大 Newton 迭代次数。

relativeTolerance
    相对误差容差。

voltageTolerance
    电压变量的绝对误差容差。

currentTolerance
    电流变量的绝对误差容差。

temperature
    器件模型计算时使用的温度，默认 300 K。

limitVoltageStep
    是否限制每轮电压更新的最大步长。

maxVoltageStep
    每轮电压变量最多允许变化多少伏。

printIterations
    是否打印每轮迭代信息。
```

C++ 语法点：

```cpp
int maxIterations = 100;
```

这是成员默认初始化。意思是：

```text
如果用户没有专门设置 maxIterations，它默认就是 100。
```

所以可以这样用：

```cpp
NonlinearSolverOptions options;
```

这时 `options.maxIterations` 自动等于 `100`。

---

```cpp
struct NonlinearSolveResult {
    bool converged = false;
    int iterations = 0;
    double maxUpdate = 0.0;
    CircuitIndex index;
    std::vector<double> solution;
};
```

这个结构体保存 nonlinear solver 的结果。

字段含义：

```text
converged
    是否收敛。

iterations
    实际用了几轮迭代。

maxUpdate
    最后一轮最大的归一化更新量。

index
    MNA 变量编号信息。

solution
    最终解向量。
```

注意：

```cpp
std::vector<double> solution;
```

里面只存数字，不知道每个数字代表什么。必须配合：

```cpp
result.index.variableNames[i]
```

一起看。

例如：

```text
result.index.variableNames[0] = "V(OUT)"
result.solution[0] = 0.6925
```

合起来才是：

```text
V(OUT) = 0.6925
```

---

```cpp
NonlinearSolveResult solveNonlinearDc(const std::list<Element>& circuit,
                                      const NonlinearSolverOptions& options = {});
```

这是主求解函数。

参数：

```text
circuit
    parser 解析出来的网表元素列表。

options
    nonlinear solver 配置。
```

C++ 语法点：

```cpp
const std::list<Element>& circuit
```

拆开看：

```text
std::list<Element>
    一个 Element 链表。

&
    引用传递，不复制整个网表。

const
    函数内部不能修改这个网表。
```

这一句：

```cpp
const NonlinearSolverOptions& options = {}
```

意思是如果调用时没有传 options，就使用默认构造出来的 options。

所以：

```cpp
solveNonlinearDc(circuit);
```

等价于：

```cpp
NonlinearSolverOptions options;
solveNonlinearDc(circuit, options);
```

---

```cpp
void printNonlinearSolution(const NonlinearSolveResult& result);
```

这是打印结果的函数。

它不负责求解，只负责把 `NonlinearSolveResult` 里的东西输出成人能读的形式。

---

## 2. cpp 文件 include 部分

```cpp
#include "nonlinear_solver.h"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

#include "../../linear/src/lu.h"
#include "nonlinear_mna.h"
#include "nonlinear_parse.h"
```

这些 include 说明 nonlinear solver 依赖什么。

标准库：

```text
<cmath>
    fabs 等数学函数。

<fstream>
    ifstream，用来从文件读网表。

<iomanip>
    setw、setprecision，用来格式化输出。

<iostream>
    cout、cerr、cin。

<stdexcept>
    runtime_error、exception。
```

项目内部：

```text
lu.h
    已有的线性方程求解器。

nonlinear_mna.h
    每一轮根据当前 x 生成 nonlinear MNA。

nonlinear_parse.h
    解析 .MODEL，生成 diode/MOS 模型参数。
```

这行：

```cpp
using namespace std;
```

表示后面可以直接写：

```cpp
vector
cout
runtime_error
```

而不用每次写：

```cpp
std::vector
std::cout
std::runtime_error
```

---

## 3. 匿名 namespace

```cpp
namespace {
    ...
}
```

这是匿名命名空间。

它的作用是：里面的函数只在当前 `.cpp` 文件内部可见。

也就是说，下面这些函数都是 solver 内部小工具：

```cpp
isSupportedNonlinearDcElement
checkSupportedNonlinearDcCircuit
isVoltageUnknown
toleranceForVariable
maxNormalizedUpdate
voltageStepScale
dampedUpdate
printIterationLine
```

这些函数不需要暴露给别的文件，所以不用写进 `.h`。

可以把匿名 namespace 理解成：

```text
这个 cpp 文件自己的 private 区域。
```

---

## 4. isSupportedNonlinearDcElement

```cpp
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
```

这个函数判断某个元件类型当前 nonlinear DC solver 是否支持。

支持：

```text
.    控制语句，比如 .MODEL、.END
R    电阻
C    电容
L    电感
V    独立电压源
I    独立电流源
G    VCCS，电压控制电流源
E    VCVS，电压控制电压源
F    CCCS，电流控制电流源
H    CCVS，电流控制电压源
D    diode
M    MOSFET
```

C++ 语法点：

```cpp
switch (e.type)
```

表示根据 `e.type` 的值进入不同分支。

这种写法：

```cpp
case 'R':
case 'C':
case 'L':
    return true;
```

表示这些 case 共用同一个动作。

如果不匹配任何 case，就进入：

```cpp
default:
    return false;
```

---

## 5. checkSupportedNonlinearDcCircuit

```cpp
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
```

这个函数遍历整个网表，检查有没有当前 solver 不支持的元件。

C++ 语法点：

```cpp
for (const Element& e : circuit)
```

这是 range-for，意思是：

```text
对 circuit 中每一个 Element，都临时命名为 e，然后执行循环体。
```

`const Element& e` 表示：

```text
不复制这个 Element，也不修改它。
```

这句：

```cpp
throw runtime_error(...)
```

意思是主动抛出错误。外层 `catch` 会接住这个错误，然后打印失败原因。

小细节：

现在 `Q` 没有出现在 `isSupportedNonlinearDcElement` 的支持列表里，所以遇到 BJT 时，第一个 `if` 已经会报错。后面的 `if (e.type == 'Q')` 实际上到不了。功能上问题不大，只是以后可以调整顺序，让 BJT 报错信息更明确。

---

## 6. isVoltageUnknown

```cpp
bool isVoltageUnknown(const string& variableName) {
    return variableName.size() >= 2 && variableName[0] == 'V' && variableName[1] == '(';
}
```

这个函数判断一个 MNA 未知量是不是节点电压。

例如：

```text
V(OUT)    是电压未知量
V(IN)     是电压未知量
I(VDD)    不是电压未知量，而是电压源支路电流
```

所以：

```cpp
isVoltageUnknown("V(OUT)")  // true
isVoltageUnknown("I(VDD)")  // false
```

为什么要判断这个？

因为收敛检查时，电压和电流不能用同一个绝对容差。

```text
电压可能用 1e-9 V
电流可能用 1e-12 A
```

C++ 语法点：

```cpp
variableName.size() >= 2
```

先确认字符串至少有两个字符，避免后面访问 `variableName[0]` 和 `variableName[1]` 越界。

```cpp
&&
```

逻辑与。三个条件都成立时，整个表达式才为 true。

---

## 7. toleranceForVariable

```cpp
double toleranceForVariable(const string& variableName,
                            double oldValue,
                            double newValue,
                            const NonlinearSolverOptions& options) {
    double absTol = isVoltageUnknown(variableName)
                        ? options.voltageTolerance
                        : options.currentTolerance;
    double scale = max(fabs(oldValue), fabs(newValue));
    return absTol + options.relativeTolerance * scale;
}
```

这个函数计算某个变量自己的收敛容差。

公式是：

```text
tol = absTol + relTol * max(|oldValue|, |newValue|)
```

其中：

```text
absTol
    绝对容差。

relTol
    相对容差。
```

如果变量是电压：

```text
absTol = voltageTolerance
```

如果变量是电流：

```text
absTol = currentTolerance
```

为什么需要相对容差？

因为对很大的量和很小的量，用同一个绝对误差标准不合理。

例如：

```text
1 V 的节点变化 1e-6 V，已经非常小。
1e-12 A 的电流变化 1e-6 A，就非常大。
```

所以使用：

```text
绝对容差 + 相对容差 * 当前量级
```

C++ 语法点：

```cpp
double absTol = condition ? valueIfTrue : valueIfFalse;
```

这是三目运算符，等价于：

```cpp
double absTol;
if (condition) {
    absTol = valueIfTrue;
} else {
    absTol = valueIfFalse;
}
```

这里就是：

```text
如果变量名是 V(...)，用电压容差；
否则用电流容差。
```

---

## 8. maxNormalizedUpdate

```cpp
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
        maxRatio = max(maxRatio, diff / tol);
    }
    return maxRatio;
}
```

这个函数计算本轮迭代最大的归一化更新量。

对于每个变量，先算：

```text
diff = |newX[i] - oldX[i]|
```

然后算该变量自己的容差：

```text
tol = absTol + relTol * max(|oldX[i]|, |newX[i]|)
```

再算：

```text
ratio = diff / tol
```

最后返回所有变量里最大的 ratio。

判断标准：

```text
maxRatio <= 1
```

表示所有变量的更新量都小于自己的容差，认为收敛。

注意这里检查的是：

```text
变量更新量是否足够小。
```

这是一种常见的一阶收敛判断，但还不是完整 SPICE 的全部判断。之后可以补：

```text
KCL residual 检查
device current convergence
pn junction voltage limiting
source stepping
gmin stepping
```

C++ 语法点：

```cpp
size_t i = 0
```

`size_t` 是一种无符号整数类型，经常用来表示数组/vector 的下标和大小。

```cpp
fabs(...)
```

取 double 的绝对值。

```cpp
max(a, b)
```

返回两者中较大的那个。

---

## 9. voltageStepScale

```cpp
double voltageStepScale(const CircuitIndex& index,
                        const vector<double>& oldX,
                        const vector<double>& candidateX,
                        const NonlinearSolverOptions& options) {
    if (!options.limitVoltageStep || options.maxVoltageStep <= 0.0) {
        return 1.0;
    }

    double maxVoltageDelta = 0.0;
    for (size_t i = 0; i < candidateX.size(); i++) {
        if (isVoltageUnknown(index.variableNames[i])) {
            maxVoltageDelta = max(maxVoltageDelta, fabs(candidateX[i] - oldX[i]));
        }
    }

    if (maxVoltageDelta <= options.maxVoltageStep) {
        return 1.0;
    }
    return options.maxVoltageStep / maxVoltageDelta;
}
```

这个函数用于简单阻尼。

完整 Newton 步可能跳得太远，比如二极管节点从 0 V 一步跳到 5 V。对于指数模型，这很容易导致迭代发散。

所以我们限制每一轮电压变量最大变化：

```text
maxVoltageStep = 0.5 V
```

如果本轮候选解变化不大：

```text
maxVoltageDelta <= maxVoltageStep
```

返回：

```text
scale = 1.0
```

表示完整接受 Newton 步。

如果候选解变化过大，比如：

```text
maxVoltageDelta = 5 V
maxVoltageStep = 0.5 V
```

返回：

```text
scale = 0.5 / 5 = 0.1
```

表示本轮只走完整 Newton 步的 10%。

C++ 语法点：

```cpp
if (!options.limitVoltageStep || options.maxVoltageStep <= 0.0)
```

其中：

```text
!
    逻辑非。

||
    逻辑或。
```

意思是：

```text
如果没有开启电压步长限制，或者最大步长设置不合法，就直接返回 1.0。
```

---

## 10. dampedUpdate

```cpp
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
        damped[i] = oldX[i] + scale * (candidateX[i] - oldX[i]);
    }
    return damped;
}
```

这个函数真正生成阻尼后的新解。

数学公式：

```text
xNext = oldX + scale * (candidateX - oldX)
```

如果：

```text
scale = 1
```

那么：

```text
xNext = candidateX
```

这就是完整 Newton 更新。

如果：

```text
scale = 0.1
```

那么：

```text
xNext = 0.9*oldX + 0.1*candidateX
```

这就是阻尼后的 Newton 更新。

C++ 语法点：

```cpp
double& scale
```

这是引用参数。函数内部修改 `scale`，调用者外面的变量也会被修改。

例如调用处：

```cpp
double updateScale = 1.0;
vector<double> xNext = dampedUpdate(index, x, xCandidate, options, updateScale);
```

函数内部执行：

```cpp
scale = 0.1;
```

那么外面的：

```cpp
updateScale
```

也会变成 `0.1`。

这里这样做是为了后面打印：

```text
voltage step scale = 0.1
```

---

## 11. printIterationLine

```cpp
void printIterationLine(int iteration, double maxUpdateRatio) {
    cout << "iter " << setw(3) << iteration
         << "  max_update/tol = " << setprecision(8) << maxUpdateRatio << endl;
}
```

这个函数只负责打印一轮迭代信息。

例如：

```text
iter   1  max_update/tol = 5e+08
```

C++ 语法点：

```cpp
cout << ...
```

是 C++ 输出流。

```cpp
setw(3)
```

表示输出宽度至少 3 格，用来对齐。

```cpp
setprecision(8)
```

设置数字输出精度。

```cpp
endl
```

输出换行，并刷新输出流。

---

## 12. solveNonlinearDc 主函数

这是 nonlinear solver 的核心。

```cpp
NonlinearSolveResult solveNonlinearDc(const list<Element>& circuit,
                                      const NonlinearSolverOptions& options) {
```

输入：

```text
circuit
    已经 parse 好的网表。

options
    solver 配置。
```

输出：

```text
NonlinearSolveResult
```

---

第一步，检查元件支持情况：

```cpp
checkSupportedNonlinearDcCircuit(circuit);
```

如果出现不支持的元件，直接抛出错误。

---

第二步，建立 nonlinear model library：

```cpp
NonlinearModelLibrary models = buildNonlinearModelLibrary(circuit);
```

它会扫描 `.MODEL` 语句，例如：

```spice
.MODEL DM D IS=1e-14 N=1
.MODEL NM NMOS KP=200u VTO=0.5
```

然后生成：

```text
models.diodeModels["DM"]
models.mos1Models["NM"]
```

之后遇到：

```spice
D1 out 0 DM
M1 d g s b NM
```

就可以根据模型名找到参数。

---

第三步，建立固定 MNA index：

```cpp
CircuitIndex index = buildCircuitIndex(circuit);
```

这个函数来自 linear MNA 部分。

它会给所有 MNA 未知量分配编号。

例如：

```text
0 -> V(OUT)
1 -> V(IN)
2 -> I(V1)
```

重要点：

```text
nonlinear solver 中 index 是固定的。
```

每轮迭代会重新生成矩阵 `A` 和右端项 `b`，但是不会改变变量顺序。

这正好对应你的设计：

```text
index 直接保留，每次迭代重新生成一个矩阵填进去。
```

---

第四步，设置初值：

```cpp
vector<double> x(index.variableNames.size(), 0.0);
```

这句创建一个长度等于未知量个数的 vector，并且每个值都是 0。

例如如果有 3 个未知量：

```text
x = [0, 0, 0]
```

C++ 语法点：

```cpp
vector<double> x(n, 0.0);
```

意思是：

```text
创建 n 个 double，每个都初始化成 0.0。
```

---

第五步，设置 MNA 选项：

```cpp
NonlinearMnaOptions mnaOptions;
mnaOptions.temperature = options.temperature;
```

solver 的 options 里有很多设置，但 nonlinear MNA 生成阶段目前只需要温度。

所以把 temperature 传给 `mnaOptions`。

---

第六步，初始化结果：

```cpp
NonlinearSolveResult result;
result.index = index;
result.solution = x;
```

这样即使后面不收敛，`result` 里也有 index 和最后的 solution。

---

第七步，Newton 迭代：

```cpp
for (int iter = 1; iter <= options.maxIterations; iter++) {
    ...
}
```

每一轮代表一次：

```text
x^k -> x^(k+1)
```

---

### 12.1 生成本轮 nonlinear MNA

```cpp
MnaSystem system = generateNonlinearMnaForIteration(circuit, index, models,
                                                    x, mnaOptions);
```

这是每轮最关键的一步。

它做两件事：

```text
1. stamp 所有线性元件。
2. 用当前 x 计算 diode/MOS companion model，并 stamp 这些 companion model。
```

生成的系统是：

```text
A_k * xCandidate = b_k
```

这里的 `A_k` 和 `b_k` 是根据当前旧解 `x` 生成的。

---

### 12.2 稀疏矩阵转稠密矩阵

```cpp
DenseMatrix denseA = sparseToDense(system.A);
```

stamp 时用的是 `SparseMatrix`。

但目前线性求解器 `solveByGaussRowPivoting` 吃的是 `DenseMatrix`，所以这里要转换一下。

以后如果写 sparse solver，这一步可以换掉。

---

### 12.3 解线性方程

```cpp
vector<double> xCandidate = solveByGaussRowPivoting(denseA, system.b);
```

这个函数来自 linear 里的 LU/高斯消元部分。

它解的是：

```text
A_k * xCandidate = b_k
```

得到的是完整 Newton 步的候选解。

注意此时还没有真正接受这个结果。

---

### 12.4 阻尼更新

```cpp
double updateScale = 1.0;
vector<double> xNext = dampedUpdate(index, x, xCandidate, options, updateScale);
```

这一步把完整 Newton 解 `xCandidate` 变成实际采用的新解 `xNext`。

如果电压变化不大：

```text
updateScale = 1
xNext = xCandidate
```

如果电压变化太大：

```text
updateScale < 1
xNext = x + updateScale * (xCandidate - x)
```

这是第一版防止 Newton 发散的简单办法。

---

### 12.5 收敛检查

```cpp
double updateRatio = maxNormalizedUpdate(index, x, xNext, options);
```

它计算：

```text
max_i |xNext[i] - x[i]| / tolerance_i
```

如果：

```text
updateRatio <= 1
```

说明所有变量都满足更新量容差。

---

### 12.6 打印迭代信息

```cpp
if (options.printIterations) {
    printIterationLine(iter, updateRatio);
    if (updateScale < 1.0) {
        cout << "         voltage step scale = " << setprecision(8)
             << updateScale << endl;
    }
}
```

如果配置允许打印，每轮输出：

```text
iter   1  max_update/tol = ...
```

如果这一轮用了阻尼，还会输出：

```text
voltage step scale = ...
```

---

### 12.7 更新 result

```cpp
result.iterations = iter;
result.maxUpdate = updateRatio;
result.solution = xNext;
```

每一轮都把最新状态存入 result。

这样即使最后没有收敛，也可以看到最后一次迭代的解。

---

### 12.8 判断收敛

```cpp
if (updateRatio <= 1.0) {
    result.converged = true;
    return result;
}
```

如果最大归一化更新量小于等于 1，认为收敛，直接返回。

---

### 12.9 没收敛，进入下一轮

```cpp
x = xNext;
```

把当前新解变成下一轮的旧解。

下一轮再用这个新的 `x` 重新生成 nonlinear MNA。

---

如果超过最大迭代次数：

```cpp
result.converged = false;
return result;
```

表示没有收敛。

---

## 13. printNonlinearSolution

```cpp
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
```

这个函数负责把求解结果打印出来。

这句：

```cpp
result.converged ? "yes" : "no"
```

也是三目运算符。

意思是：

```text
如果 converged 为 true，打印 yes；
否则打印 no。
```

最后的循环逐个打印：

```text
变量名 = 变量值
```

例如：

```text
      V(OUT) = 0.6925436275
       I(V1) = -0.004307456
```

---

## 14. 可选 main 函数

```cpp
#ifdef NONLINEAR_SOLVER_MAIN
int main(int argc, char* argv[]) {
    ...
}
#endif
```

这个 `main` 只有在编译时定义了 `NONLINEAR_SOLVER_MAIN` 才会存在。

例如编译时加：

```bash
-DNONLINEAR_SOLVER_MAIN
```

那么这一段就会被编译进去。

如果不加，它就只是一个库文件，供其他程序调用 `solveNonlinearDc`。

---

main 的参数：

```cpp
int main(int argc, char* argv[])
```

含义：

```text
argc
    命令行参数个数。

argv
    命令行参数数组。
```

如果运行：

```bash
./solver test.sp
```

那么：

```text
argc = 2
argv[0] = "./solver"
argv[1] = "test.sp"
```

所以代码里：

```cpp
if (argc > 1) {
    ifstream file(argv[1]);
    ...
    parseNetlist(file, circuit);
}
```

表示如果用户传了文件名，就从文件读取网表。

如果没有传文件名：

```cpp
parseNetlist(cin, circuit);
```

就从终端标准输入读取网表。

---

main 里的求解流程：

```cpp
NonlinearSolverOptions options;
NonlinearSolveResult result = solveNonlinearDc(circuit, options);
printNonlinearSolution(result);
return result.converged ? 0 : 2;
```

含义：

```text
1. 创建默认 solver options。
2. 调用 solveNonlinearDc 求解。
3. 打印求解结果。
4. 如果收敛返回 0，否则返回 2。
```

程序返回码通常约定：

```text
0
    成功。

1
    运行错误，比如文件打不开、矩阵奇异、元件不支持。

2
    程序正常运行完，但 nonlinear solver 没收敛。
```

异常处理：

```cpp
try {
    ...
} catch (const exception& ex) {
    cerr << "nonlinear_solver 失败: " << ex.what() << endl;
    return 1;
}
```

前面如果有：

```cpp
throw runtime_error("...");
```

这里就会捕获到，然后打印错误信息。

---

## 15. 和 nonlinear_parse、nonlinear_mna 的关系

`nonlinear_solver` 本身不直接计算 diode/MOS 公式，也不直接解析 `.MODEL` 参数。

它负责调度。

三者关系：

```text
nonlinear_parse
    从网表 .MODEL 和实例参数中得到 device 参数。

nonlinear_mna
    根据当前 x，把 diode/MOS 变成 companion model 并 stamp 到 A、b。

nonlinear_solver
    控制迭代：生成 MNA、调用线性求解器、阻尼、判断收敛。
```

所以层次是：

```text
parseNetlist
    得到 Element 列表

buildNonlinearModelLibrary
    得到模型参数库

buildCircuitIndex
    得到固定 MNA 变量编号

generateNonlinearMnaForIteration
    用当前 x 生成一轮 A、b

solveByGaussRowPivoting
    解这轮线性方程

dampedUpdate + maxNormalizedUpdate
    控制 Newton 迭代是否继续
```

---

## 16. 当前 solver 的数学形式

对于 nonlinear 方程：

```text
F(x) = 0
```

Newton 法本质上是：

```text
J(x_k) * delta = -F(x_k)
x_(k+1) = x_k + delta
```

但是在 SPICE companion model 的写法里，我们没有显式组装 `J` 和 `F`。

而是每轮直接 stamp 出：

```text
A_k * xCandidate = b_k
```

这里的 `A_k` 就包含 nonlinear device 在当前工作点的导数：

```text
diode: gd = dId/dVd
MOS: gm, gds, gmb, gbs, gbd
```

`b_k` 包含 equivalent current source：

```text
diode: ieq = Id - gd*Vd
MOS: ceqbs, ceqbd, cdreq
```

所以这份代码看起来像每轮都在解一个普通线性电路，其实就是 Newton 线性化。

---

## 17. 当前版本的局限

当前版本是一个合理的第一版 nonlinear DC solver，但还不是完整 SPICE 收敛系统。

已经有：

```text
固定 index
每轮重新 stamp MNA
diode/MOS companion model
LU/高斯消元求解
变量更新量收敛判断
简单电压步长阻尼
```

之后可以增强：

```text
1. residual/KCL 收敛检查
2. diode/MOS pn junction voltage limiting
3. gmin stepping
4. source stepping
5. 更接近 ngspice 的 device convergence test
6. 更完整的 MOS 参数和 instance 参数
7. sparse LU，避免每轮 sparseToDense
```

---

## 18. 最重要的心智模型

可以把每一轮 nonlinear solver 想象成：

```text
当前猜测 x
    |
    v
每个 nonlinear device 看一眼当前电压
    |
    v
把自己伪装成一个线性 companion model
    |
    v
整个电路变成一个线性 MNA
    |
    v
LU 解出下一次猜测
    |
    v
如果变化很小，就收敛；否则继续
```

这就是现在 `nonlinear_solver.cpp` 在做的事情。

