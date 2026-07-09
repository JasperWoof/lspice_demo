#include "nonlinear_mna.h"

#include <stdexcept>

#include "../../../device/diode_model.h"
#include "../../../device/mos1_model.h"

using namespace std;

namespace {

void checkSolutionSize(const CircuitIndex& index, const vector<double>& x) {
    if (x.size() != index.variableNames.size()) {
        throw runtime_error("当前迭代解向量长度和 MNA index 不一致");
    }
}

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

} // namespace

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
                         const Element& diode,
                         const device::DiodeModelParams& params,
                         const vector<double>& x,
                         double temperature) {
    if (diode.nodes.size() < 2) {
        throw runtime_error(diode.name + " 缺少二极管节点");
    }

    int p = nodeOf(index, diode, 0);
    int m = nodeOf(index, diode, 1);
    double vp = valueAtNode(index, x, diode.nodes[0]);
    double vm = valueAtNode(index, x, diode.nodes[1]);

    device::DiodeLinearization lin =
        device::linearizeDiode(vp, vm, params, temperature);

    // 二极管的线性化伴随模型：
    //  等效导纳 gd 连接节点 p 和 m，表示 dI/dV。
    //  等效电流源 ieq 放在 RHS 上，表示线性化残差电流。
    stampTwoTerminalConductance(A, p, m, lin.gd);
    stampCurrentSource(b, p, m, lin.ieq);
}

void stampMos1Companion(const CircuitIndex& index,
                        SparseMatrix& A,
                        vector<double>& b,
                        const Element& mos,
                        const device::Mos1ModelParams& params,
                        const vector<double>& x,
                        double temperature) {
    if (mos.nodes.size() < 4) {
        throw runtime_error(mos.name + " 缺少 MOS 节点");
    }

    int d = nodeOf(index, mos, 0);
    int g = nodeOf(index, mos, 1);
    int s = nodeOf(index, mos, 2);
    int bulk = nodeOf(index, mos, 3);

    double vd = valueAtNode(index, x, mos.nodes[0]);
    double vg = valueAtNode(index, x, mos.nodes[1]);
    double vs = valueAtNode(index, x, mos.nodes[2]);
    double vb = valueAtNode(index, x, mos.nodes[3]);

    device::Mos1Linearization lin =
        device::linearizeMos1(vd, vg, vs, vb, params, temperature);

    // Mos1Linearization 里和 DC companion stamp 直接相关的量。
    //
    // 命名约定提醒：
    // ngspice 的 MOS1 代码里，很多 `c...` 前缀表示 current，例如
    // cbs/cbd/cdrain/cdreq/ceqbs，而不是 capacitance。电容相关量通常
    // 叫 cap...、gc...、q...。为了避免在本文件里把 current 和 capacitor
    // 看混，下面 stamp RHS 时会先建立 iEq... 语义别名。
    //
    //   lin.mode:
    //     +1 表示 normal mode，外部 drain 是有效 drain。
    //     -1 表示 reverse mode，外部 source/drain 在沟道公式中互换。
    //
    //   lin.gds:
    //     channel current 对 vds 的偏导，形成 drain-source 小信号电导。
    //
    //   lin.gm:
    //     channel current 对 vgs 或 vgd 的偏导，形成 gate 控制电流源。
    //
    //   lin.gmb:
    //     channel current 对 bulk-source 或 bulk-drain 电压的偏导，
    //     形成 body effect 控制电流源。
    //
    //   lin.gbs / lin.gbd:
    //     bulk-source / bulk-drain PN 结的小信号电导。
    //
    //   lin.ceqbs / lin.ceqbd:
    //     bulk-source / bulk-drain PN 结 companion model 的等效电流源。
    //
    //   lin.cdreq:
    //     channel current companion model 的等效电流源。
    //
    // 注意：这里没有 ceqgs/gcgs、ceqgd/gcgd、ceqgb/gcgb。
    // 这些是 gate-source/gate-drain/gate-bulk 电容在 transient/AC 中
    // 通过电荷积分产生的等效导纳和等效电流源。DC operating point 中
    // MOS gate 绝缘，没有直流 gate current，所以这些项为 0。
    int xnrm = lin.mode >= 0 ? 1 : 0;
    int xrev = lin.mode >= 0 ? 0 : 1;
    double gmSign = static_cast<double>(xnrm - xrev);

    const double iEqBulkSource = lin.ceqbs;
    const double iEqBulkDrain = lin.ceqbd;
    const double iEqChannel = lin.cdreq;

    // RHS：DC 下只有 bulk PN 结和 channel 的等效独立电流源。
    //
    // ngspice MOS1load 完整形式是：
    //
    //   b(g)    += -type * (ceqgs + ceqgb + ceqgd)
    //   b(bulk) += -(ceqbs + ceqbd - type * ceqgb)
    //   b(d)    +=  ceqbd - cdreq + type * ceqgd
    //   b(s)    +=  cdreq + ceqbs + type * ceqgs
    //
    // DC operating point 中 gate 电容项为 0：
    //
    //   ceqgs = ceqgd = ceqgb = 0
    //
    // 所以化简成下面三行，gate 行没有 RHS 贡献。
    addToRhs(b, bulk, -(iEqBulkSource + iEqBulkDrain));
    addToRhs(b, d, iEqBulkDrain - iEqChannel);
    addToRhs(b, s, iEqChannel + iEqBulkSource);

    // 对角导纳项：节点自身的导纳贡献。
    //
    // 完整 MOS1load 还会在这些位置加 gcgs/gcgd/gcgb。DC 下这些
    // gate 电容导纳为 0，所以只剩 gds/gm/gmb/gbs/gbd。
    addToMatrix(A, bulk, bulk, lin.gbd + lin.gbs);
    addToMatrix(A, d, d,
                lin.gds + lin.gbd + xrev * (lin.gm + lin.gmb));
    addToMatrix(A, s, s,
                lin.gds + lin.gbs + xnrm * (lin.gm + lin.gmb));

    // 体-漏、体-源 交叉导纳。
    addToMatrix(A, bulk, d, -lin.gbd);
    addToMatrix(A, bulk, s, -lin.gbs);

    // 漏端：与栅、体、源的耦合导纳。
    //
    // normal mode 时 gm/gmb 从 gate/body 控制 drain->source 电流；
    // reverse mode 时有效 drain/source 反过来，所以 gmSign 会变成 -1。
    addToMatrix(A, d, g, gmSign * lin.gm);
    addToMatrix(A, d, bulk, -lin.gbd + gmSign * lin.gmb);
    addToMatrix(A, d, s,
                -lin.gds - xnrm * (lin.gm + lin.gmb));

    // 源端：与栅、体、漏的耦合导纳。
    addToMatrix(A, s, g, -gmSign * lin.gm);
    addToMatrix(A, s, bulk, -lin.gbs - gmSign * lin.gmb);
    addToMatrix(A, s, d,
                -lin.gds - xrev * (lin.gm + lin.gmb));
}

void stampNonlinearCompanions(const list<Element>& circuit,
                              const CircuitIndex& index,
                              SparseMatrix& A,
                              vector<double>& b,
                              const NonlinearModelLibrary& models,
                              const vector<double>& x,
                              const NonlinearMnaOptions& options) {
    for (const Element& e : circuit) {
        if (e.type == 'D') {
            device::DiodeModelParams params = diodeParamsForInstance(e, models);
            stampDiodeCompanion(index, A, b, e, params, x, options.temperature);
        } else if (e.type == 'M') {
            device::Mos1ModelParams params = mos1ParamsForInstance(e, models);
            stampMos1Companion(index, A, b, e, params, x, options.temperature);
        }
    }
}

MnaSystem generateNonlinearMnaForIteration(const list<Element>& circuit,
                                           const CircuitIndex& index,
                                           const NonlinearModelLibrary& models,
                                           const vector<double>& x,
                                           const NonlinearMnaOptions& options) {
    checkSolutionSize(index, x);

    MnaSystem system(index);
    stampLinearCircuit(circuit, system.index, system.A, system.b);
    stampNonlinearCompanions(circuit, system.index, system.A, system.b,
                             models, x, options);
    return system;
}
