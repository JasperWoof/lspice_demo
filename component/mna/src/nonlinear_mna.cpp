#include "nonlinear_mna.h"

#include <stdexcept>

#include "../../device/inc/bjt_model.h"
#include "../../device/inc/diode_model.h"
#include "../../device/inc/mos1_model.h"
#include "../../device/inc/mos2_model.h"

using namespace std;

namespace {

void checkSolutionSize(const CircuitIndex& index, const vector<double>& x) {
    if (x.size() != index.variableNames.size()) {
        throw runtime_error("当前迭代解向量长度和 MNA index 不一致");
    }
}

// 方便后面二极管打stamp
void stampTwoTerminalConductance(SparseMatrix& A, int p, int m, double g) {
    addToMatrix(A, p, p, g);
    addToMatrix(A, p, m, -g);
    addToMatrix(A, m, p, -g);
    addToMatrix(A, m, m, g);
}

void stampCurrentSource(vector<double>& b, int p, int m, double current) {
    addToRhs(b, p, -current);
    addToRhs(b, m, current);
}

void stampControlledCurrentSource(SparseMatrix& A,
                                  int p,
                                  int m,
                                  int cp,
                                  int cm,
                                  double gain) {
    addToMatrix(A, p, cp, gain);
    addToMatrix(A, p, cm, -gain);
    addToMatrix(A, m, cp, -gain);
    addToMatrix(A, m, cm, gain);
}

} // namespace

//找到当前迭代下某个节点名的电压值
double valueAtNode(const CircuitIndex& index,
                   const vector<double>& x,
                   const string& nodeName) {
    checkSolutionSize(index, x);
    int node = lookupNodeIndex(index, nodeName);
    if (node < 0) {
        return 0.0;
    }
    return x[node];
}


void stampDiodeCompanion(const CircuitIndex& index,
                         SparseMatrix& A,
                         vector<double>& b,
                         const DiodeInstance& diode,
                         const vector<double>& x,
                         double temperature) {
    int p = lookupNodeIndex(index, diode.anode);
    int m = lookupNodeIndex(index, diode.cathode);
    double vp = valueAtNode(index, x, diode.anode);
    double vm = valueAtNode(index, x, diode.cathode);

    device::DiodeLinearization lin =
        device::linearizeDiode(vp, vm, diode.params, temperature);

    // 二极管的线性化伴随模型：
    //  等效导纳 gd 连接节点 p 和 m，表示 dI/dV。
    //  等效电流源 ieq 放在 RHS 上，表示线性化残差电流。
    stampTwoTerminalConductance(A, p, m, lin.gd);
    stampCurrentSource(b, p, m, lin.ieq);
}

void stampBjtCompanion(const CircuitIndex& index,
                       SparseMatrix& A,
                       vector<double>& b,
                       const BjtInstance& bjt,
                       const vector<double>& x,
                       double temperature) {
    int c = lookupNodeIndex(index, bjt.collector);
    int base = lookupNodeIndex(index, bjt.base);
    int e = lookupNodeIndex(index, bjt.emitter);

    double vc = valueAtNode(index, x, bjt.collector);
    double vb = valueAtNode(index, x, bjt.base);
    double ve = valueAtNode(index, x, bjt.emitter);

    device::BjtLinearization lin =
        device::linearizeBjt(vc, vb, ve, bjt.params, temperature);

    // 把 Ebers-Moll 写成两个 PN 结：
    //
    //   iBE: B -> E,  iBC: B -> C
    //   Ic = alphaF * iBE - iBC
    //   Ie =        - iBE + alphaR * iBC
    //   Ib = (1-alphaF)*iBE + (1-alphaR)*iBC
    //
    // 因此先 stamp 两个结自身的线性化：
    //
    //   iBE ~= gbe * (Vb-Ve) + ieqBE
    //   iBC ~= gbc * (Vb-Vc) + ieqBC
    //
    // 然后用两个受控源把 alphaF*iBE 从 collector -> base、
    // alphaR*iBC 从 emitter -> base。每个受控源的独立部分也按同一
    // 方向 stamp，三个端口的 KCL 会自动闭合。
    double ieqBE = lin.ibe - lin.gbe * (vb - ve);
    double ieqBC = lin.ibc - lin.gbc * (vb - vc);

    stampTwoTerminalConductance(A, base, e, lin.gbe);
    stampCurrentSource(b, base, e, ieqBE);
    stampControlledCurrentSource(A, c, base, base, e,
                                 lin.alphaF * lin.gbe);
    stampCurrentSource(b, c, base, lin.alphaF * ieqBE);

    stampTwoTerminalConductance(A, base, c, lin.gbc);
    stampCurrentSource(b, base, c, ieqBC);
    stampControlledCurrentSource(A, e, base, base, c,
                                 lin.alphaR * lin.gbc);
    stampCurrentSource(b, e, base, lin.alphaR * ieqBC);
}

void stampMos1Companion(const CircuitIndex& index,
                        SparseMatrix& A,
                        vector<double>& b,
                        const Mos1Instance& mos,
                        const vector<double>& x,
                        double temperature) {
    // MOS1 的外部 D/S 与本体 D'/S' 间的常数串联电阻属于此模型，不放进
    // linear base。无 RD/RS 时 prime 节点别名外部节点，因此无需 stamp。
    double drainResistance = device::mos1DrainSeriesResistance(mos.params);
    double sourceResistance = device::mos1SourceSeriesResistance(mos.params);
    if (drainResistance > 0.0) {
        stampTwoTerminalConductance(A, lookupNodeIndex(index, mos.drain),
                                    lookupNodeIndex(index, mos.drainPrime),
                                    1.0 / drainResistance);
    }
    if (sourceResistance > 0.0) {
        stampTwoTerminalConductance(A, lookupNodeIndex(index, mos.source),
                                    lookupNodeIndex(index, mos.sourcePrime),
                                    1.0 / sourceResistance);
    }

    int d = lookupNodeIndex(index, mos.drainPrime);
    int g = lookupNodeIndex(index, mos.gate);
    int s = lookupNodeIndex(index, mos.sourcePrime);
    int bulk = lookupNodeIndex(index, mos.bulk);

    double vd = valueAtNode(index, x, mos.drainPrime);
    double vg = valueAtNode(index, x, mos.gate);
    double vs = valueAtNode(index, x, mos.sourcePrime);
    double vb = valueAtNode(index, x, mos.bulk);

    device::Mos1Linearization lin =
        device::linearizeMos1(vd, vg, vs, vb, mos.params, temperature);

    // bulk-drain PN 结伴随模型：gbd 电导 + ceqbd 电流源，方向 bulk -> drain。
    stampTwoTerminalConductance(A, bulk, d, lin.gbd);
    stampCurrentSource(b, bulk, d, lin.ceqbd);

    // bulk-source PN 结伴随模型：gbs 电导 + ceqbs 电流源，方向 bulk -> source。
    stampTwoTerminalConductance(A, bulk, s, lin.gbs);
    stampCurrentSource(b, bulk, s, lin.ceqbs);

    // channel 输出电导：gds 接在 drain-source 之间。
    stampTwoTerminalConductance(A, d, s, lin.gds);

    // channel 伴随模型的等效电流源：cdreq 方向 drain -> source。
    // 这里的 cdreq 是 ngspice MOS1 的 current 名字。
    stampCurrentSource(b, d, s, lin.cdreq);

    // 两种方向的坐标都通过真实链表 stamp 出来；未激活方向写零值。
    // addToMatrix 会保留该结构项，因此每轮压缩后的 CSC pattern 不随
    // MOS mode 改变，KLU 可以复用同一轮首建的 symbolic analysis。
    double normalGain = lin.mode >= 0 ? lin.gm : 0.0;
    double normalBulkGain = lin.mode >= 0 ? lin.gmb : 0.0;
    double reverseGain = lin.mode < 0 ? lin.gm : 0.0;
    double reverseBulkGain = lin.mode < 0 ? lin.gmb : 0.0;
    stampControlledCurrentSource(A, d, s, g, s, normalGain);
    stampControlledCurrentSource(A, d, s, bulk, s, normalBulkGain);
    stampControlledCurrentSource(A, s, d, g, d, reverseGain);
    stampControlledCurrentSource(A, s, d, bulk, d, reverseBulkGain);
}

void stampMos2Companion(const CircuitIndex& index,
                        SparseMatrix& A,
                        vector<double>& b,
                        const Mos2Instance& mos,
                        const vector<double>& x,
                        double temperature) {
    // 与 MOS1 相同：RD/RS（或 RSH*NRD/NRS）是 MOS2 模型自身拓扑的一部分。
    double drainResistance = device::mos2DrainSeriesResistance(mos.params);
    double sourceResistance = device::mos2SourceSeriesResistance(mos.params);
    if (drainResistance > 0.0) {
        stampTwoTerminalConductance(A, lookupNodeIndex(index, mos.drain),
                                    lookupNodeIndex(index, mos.drainPrime),
                                    1.0 / drainResistance);
    }
    if (sourceResistance > 0.0) {
        stampTwoTerminalConductance(A, lookupNodeIndex(index, mos.source),
                                    lookupNodeIndex(index, mos.sourcePrime),
                                    1.0 / sourceResistance);
    }

    int d = lookupNodeIndex(index, mos.drainPrime);
    int g = lookupNodeIndex(index, mos.gate);
    int s = lookupNodeIndex(index, mos.sourcePrime);
    int bulk = lookupNodeIndex(index, mos.bulk);

    double vd = valueAtNode(index, x, mos.drainPrime);
    double vg = valueAtNode(index, x, mos.gate);
    double vs = valueAtNode(index, x, mos.sourcePrime);
    double vb = valueAtNode(index, x, mos.bulk);

    device::Mos2Linearization lin =
        device::linearizeMos2(vd, vg, vs, vb, mos.params, temperature);

    stampTwoTerminalConductance(A, bulk, d, lin.gbd);
    stampCurrentSource(b, bulk, d, lin.ceqbd);
    stampTwoTerminalConductance(A, bulk, s, lin.gbs);
    stampCurrentSource(b, bulk, s, lin.ceqbs);
    stampTwoTerminalConductance(A, d, s, lin.gds);
    stampCurrentSource(b, d, s, lin.cdreq);

    double normalGain = lin.mode >= 0 ? lin.gm : 0.0;
    double normalBulkGain = lin.mode >= 0 ? lin.gmb : 0.0;
    double reverseGain = lin.mode < 0 ? lin.gm : 0.0;
    double reverseBulkGain = lin.mode < 0 ? lin.gmb : 0.0;
    stampControlledCurrentSource(A, d, s, g, s, normalGain);
    stampControlledCurrentSource(A, d, s, bulk, s, normalBulkGain);
    stampControlledCurrentSource(A, s, d, g, d, reverseGain);
    stampControlledCurrentSource(A, s, d, bulk, d, reverseBulkGain);
}

void stampNonlinearCompanions(const InstanceArguments& instances,
                              const CircuitIndex& index,
                              SparseMatrix& A,
                              vector<double>& b,
                              const vector<double>& x,
                              const NonlinearMnaOptions& options) {
    for (const DiodeInstance& diode : instances.diodes) {
        DiodeInstance effective = diode;
        if (options.junctionGminOverride >= 0.0) { //为gmin stepping做的适配
            effective.params.gmin = options.junctionGminOverride;
        }
        stampDiodeCompanion(index, A, b, effective, x, options.temperature);
    }
    for (const BjtInstance& bjt : instances.bjts) {
        stampBjtCompanion(index, A, b, bjt, x, options.temperature);
    }
    for (const Mos1Instance& mos : instances.mos1) {
        Mos1Instance effective = mos;
        if (options.junctionGminOverride >= 0.0) {
            effective.params.gmin = options.junctionGminOverride;
        }
        stampMos1Companion(index, A, b, effective, x, options.temperature);
    }
    for (const Mos2Instance& mos : instances.mos2) {
        Mos2Instance effective = mos;
        if (options.junctionGminOverride >= 0.0) {
            effective.params.gmin = options.junctionGminOverride;
        }
        stampMos2Companion(index, A, b, effective, x, options.temperature);
    }
}

void stampGroundGmin(const CircuitIndex& index, SparseMatrix& A, double gmin) {
    if (gmin <= 0.0) {
        return;
    }
    for (const auto& node : index.nodeToIndex) {
        int voltageIndex = node.second;
        addToMatrix(A, voltageIndex, voltageIndex, gmin);
    }
}

// 每次迭代从只读的线性 base 深拷贝，再只 stamp 非线性 companion。
MnaSystem generateNonlinearMnaForIteration(const MnaSystem& linearBase,
                                           const InstanceArguments& instances,
                                           const vector<double>& x,
                                           const NonlinearMnaOptions& options) {
    checkSolutionSize(linearBase.index, x);

    MnaSystem system = cloneMnaSystem(linearBase);
    stampNonlinearCompanions(instances, system.index, system.A, system.b,
                             x, options);
    stampGroundGmin(system.index, system.A, options.groundGmin);
    return system;
}

// 计算 MNA 残差向量 r = Ax - b
vector<double> computeMnaResidual(const MnaSystem& system,
                                  const vector<double>& x) {
    if (x.size() != system.b.size()) {
        throw runtime_error("计算 MNA 残差时解向量长度不一致");
    }

    vector<double> residual(system.b.size(), 0.0);
    // 链表按列扫描，直接累计每个 A(row,col) * x[col]。
    for (int col = 0; col < system.A.n; ++col) {
        for (MatrixEntry* entry = system.A.colHead[static_cast<size_t>(col)];
             entry != nullptr; entry = entry->next) {
            residual[static_cast<size_t>(entry->row)] +=
                entry->value * x[static_cast<size_t>(col)];
        }
    }
    for (size_t row = 0; row < residual.size(); row++) {
        residual[row] -= system.b[row];
    }
    return residual;
}
