#ifndef LSPICE_NONLINEAR_MNA_H
#define LSPICE_NONLINEAR_MNA_H

#include <vector>

#include "mna.h"

// nonlinear_mna.h
//
// 这一层负责“某一轮 Newton 迭代”的 MNA 生成：
//   1. 先 stamp 线性元件。
//   2. 用当前解 x 计算 diode/BJT/MOS companion model。
//   3. 把 companion model 作为线性等效元件 stamp 到 A、b。

struct NonlinearMnaOptions {
    // 器件模型计算温度，单位 K。
    double temperature = 300.0;

    // >= 0 时覆盖 diode/MOS PN junction 的 gmin；< 0 使用模型自身参数。
    // 当前简单 Ebers-Moll BJT 只保留参数位，暂未把 gmin 加进结电流。
    double junctionGminOverride = -1.0;

    // > 0 时，在每个非地节点电压未知量的 MNA 对角线上加 node-to-ground
    // gmin。它由 ground-gmin stepping 使用，不影响支路电流未知量。
    double groundGmin = 0.0;
};

// 从当前解向量 x 中取节点电压。
// 地节点返回 0。非地节点通过 CircuitIndex 查找 V(node) 的下标。
double valueAtNode(const CircuitIndex& index,
                   const std::vector<double>& x,
                   const std::string& nodeName);

// 将一只 diode 在当前 x 下线性化，然后 stamp：
//   gd  -> p/m 之间的等效电导
//   ieq -> p -> m 的等效电流源
void stampDiodeCompanion(const CircuitIndex& index,
                         SparseMatrix& A,
                         std::vector<double>& b,
                         const DiodeInstance& diode,
                         const std::vector<double>& x,
                         double temperature);

// 将一只 BJT 在当前 x 下线性化，然后 stamp 简单 Ebers-Moll companion：
//   Qname collector base emitter model
//   行电流为 [Ic, Ib, Ie]，列电压为 [Vc, Vb, Ve]。
void stampBjtCompanion(const CircuitIndex& index,
                       SparseMatrix& A,
                       std::vector<double>& b,
                       const BjtInstance& bjt,
                       const std::vector<double>& x,
                       double temperature);

// 将一只 MOS1 在当前 x 下线性化，然后按伴随模型里的等效元件逐个 stamp：
//   gbd/gbs + ceqbd/ceqbs: bulk PN 结
//   gds + cdreq: channel 输出电导和等效电流源
//   gm/gmb: gate/body 控制的受控电流源
void stampMos1Companion(const CircuitIndex& index,
                        SparseMatrix& A,
                        std::vector<double>& b,
                        const Mos1Instance& mos,
                        const std::vector<double>& x,
                        double temperature);

// MOS2 的非线性本体接在内部 D'/S' 上；RD/RS 也在本函数内作为该模型
// 拓扑的一部分 stamp。
void stampMos2Companion(const CircuitIndex& index,
                        SparseMatrix& A,
                        std::vector<double>& b,
                        const Mos2Instance& mos,
                        const std::vector<double>& x,
                        double temperature);

// 遍历网表，只处理 D/Q/M 非线性器件。
// 线性元件不在这里 stamp，它们已经由 stampLinearCircuit 处理。
void stampNonlinearCompanions(const InstanceArguments& instances,
                              const CircuitIndex& index,
                              SparseMatrix& A,
                              std::vector<double>& b,
                              const std::vector<double>& x,
                              const NonlinearMnaOptions& options = {});

// 为每个非地节点补一个到地导纳：A(V(node), V(node)) += gmin。
// 仅修改节点电压未知量，不修改独立/受控电压源等支路电流未知量。
void stampGroundGmin(const CircuitIndex& index, SparseMatrix& A, double gmin);

// 生成某一轮 Newton 使用的线性方程：
//
//     A_base + A_nonlinear(x_old) 以及 b_base + b_nonlinear(x_old)
//
// linearBase 在 Newton 外生成，且在整个 solve（或一个 source-stepping
// 阶段）中保持只读；每轮先深拷贝它，再 stamp D/Q/M companion。
MnaSystem generateNonlinearMnaForIteration(const MnaSystem& linearBase,
                                           const InstanceArguments& instances,
                                           const std::vector<double>& x,
                                           const NonlinearMnaOptions& options = {});

// 显式计算当前 stamp 点的非线性残差：
//
//     f(x) = A(x) * x - b(x)
//
// A 和 b 必须来自同一个 x 下的 generateNonlinearMnaForIteration。
std::vector<double> computeMnaResidual(const MnaSystem& system,
                                       const std::vector<double>& x);

#endif
