#ifndef LSPICE_NONLINEAR_SOLVER_H
#define LSPICE_NONLINEAR_SOLVER_H

#include <list>
#include <string>
#include <vector>

#include "mna.h"
#include "parse.h"

// nonlinear_solver.h
//
// 这一层负责 DC operating point 的 Newton 迭代控制：
//   1. 建模型库。
//   2. 建固定 CircuitIndex。
//   3. 每轮调用 nonlinear_mna 生成 A、b。
//   4. 调用 LU/高斯消元解线性方程。
//   5. 阻尼更新并判断收敛。

struct NonlinearSolverOptions {
    // 最大 Newton 迭代次数。
    int maxIterations = 100;

    // 收敛容差：
    //   diff <= absTol + relativeTolerance * max(|old|, |new|)
    // 电压未知量使用 voltageTolerance，支路电流未知量使用 currentTolerance。
    double relativeTolerance = 1e-6;
    double voltageTolerance = 1e-9;
    double currentTolerance = 1e-12;

    // 器件模型温度，单位 K。
    double temperature = 300.0;

    // 简单阻尼：限制每轮所有电压未知量中的最大更新步长。
    // scale 按最大电压跳变计算，然后统一作用到整个 x 向量。
    bool limitVoltageStep = true;
    double maxVoltageStep = 0.5;

    // 是否打印每轮迭代信息。
    bool printIterations = true;

    // 调试用：每轮额外打印这些变量。
    // 可以写 "out" 或 "V(OUT)"；默认按节点电压处理。
    std::vector<std::string> traceVariables;
};

struct NonlinearSolveResult {
    // true 表示满足当前版本的变量更新量收敛标准。
    bool converged = false;

    // 实际迭代轮数。
    int iterations = 0;

    // 最后一轮 max(diff/tol)。<= 1 表示所有变量更新量都进入容差。
    double maxUpdate = 0.0;

    // 解向量对应的变量编号表。
    CircuitIndex index;

    // 最终解；如果未收敛，则保存最后一轮 x。
    std::vector<double> solution;
};

// 求解非线性 DC operating point。
NonlinearSolveResult solveNonlinearDc(const std::list<Element>& circuit,
                                      const NonlinearSolverOptions& options = {});

// 按变量名打印 NonlinearSolveResult。
void printNonlinearSolution(const NonlinearSolveResult& result);

#endif
