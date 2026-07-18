#ifndef LSPICE_NONLINEAR_MNA_H
#define LSPICE_NONLINEAR_MNA_H

#include <list>
#include <vector>

#include "mna.h"
#include "nonlinear_parse.h"

// nonlinear_mna.h
//
// 这一层负责“某一轮 Newton 迭代”的 MNA 生成：
//   1. 先 stamp 线性元件。
//   2. 用当前解 x 计算 diode/BJT/MOS companion model。
//   3. 把 companion model 作为线性等效元件 stamp 到 A、b。

struct NonlinearMnaOptions {
    // 器件模型计算温度，单位 K。
    double temperature = 300.0;

    // Source stepping 对独立 V/I 源的缩放；其他线性元件不缩放。
    double sourceScale = 1.0;

    // >= 0 时覆盖 diode/MOS PN junction 的 gmin；< 0 使用模型自身参数。
    // 当前简单 Ebers-Moll BJT 只保留参数位，暂未把 gmin 加进结电流。
    double junctionGminOverride = -1.0;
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
                         const Element& diode,
                         const device::DiodeModelParams& params,
                         const std::vector<double>& x,
                         double temperature);

// 将一只 BJT 在当前 x 下线性化，然后 stamp 简单 Ebers-Moll companion：
//   Qname collector base emitter model
//   行电流为 [Ic, Ib, Ie]，列电压为 [Vc, Vb, Ve]。
void stampBjtCompanion(const CircuitIndex& index,
                       SparseMatrix& A,
                       std::vector<double>& b,
                       const Element& bjt,
                       const device::BjtModelParams& params,
                       const std::vector<double>& x,
                       double temperature);

// 将一只 MOS1 在当前 x 下线性化，然后按伴随模型里的等效元件逐个 stamp：
//   gbd/gbs + ceqbd/ceqbs: bulk PN 结
//   gds + cdreq: channel 输出电导和等效电流源
//   gm/gmb: gate/body 控制的受控电流源
void stampMos1Companion(const CircuitIndex& index,
                        SparseMatrix& A,
                        std::vector<double>& b,
                        const Element& mos,
                        const device::Mos1ModelParams& params,
                        const std::vector<double>& x,
                        double temperature);

// 遍历网表，只处理 D/Q/M 非线性器件。
// 线性元件不在这里 stamp，它们已经由 stampLinearCircuit 处理。
void stampNonlinearCompanions(const std::list<Element>& circuit,
                              const CircuitIndex& index,
                              SparseMatrix& A,
                              std::vector<double>& b,
                              const NonlinearModelLibrary& models,
                              const std::vector<double>& x,
                              const NonlinearMnaOptions& options = {});

// 生成某一轮 Newton 使用的线性方程：
//
//     A(x_old) * x_new = b(x_old)
//
// index 在整个 nonlinear solve 中固定；每一轮只重新生成 A 和 b。
MnaSystem generateNonlinearMnaForIteration(const std::list<Element>& circuit,
                                           const CircuitIndex& index,
                                           const NonlinearModelLibrary& models,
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
