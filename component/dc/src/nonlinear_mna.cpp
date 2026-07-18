#include "nonlinear_mna.h"

#include <stdexcept>

#include "../../device/bjt_model.h"
#include "../../device/diode_model.h"
#include "../../device/mos1_model.h"

using namespace std;

namespace {

// 这个目前存在是因为伴随模型用的是level1的，内部没有节点。后续用更高级的模型时，会删除或修改这个函数。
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

void stampBjtCompanion(const CircuitIndex& index,
                       SparseMatrix& A,
                       vector<double>& b,
                       const Element& bjt,
                       const device::BjtModelParams& params,
                       const vector<double>& x,
                       double temperature) {
    if (bjt.nodes.size() < 3) {
        throw runtime_error(bjt.name + " 缺少 BJT 节点");
    }

    int c = nodeOf(index, bjt, 0);
    int base = nodeOf(index, bjt, 1);
    int e = nodeOf(index, bjt, 2);

    double vc = valueAtNode(index, x, bjt.nodes[0]);
    double vb = valueAtNode(index, x, bjt.nodes[1]);
    double ve = valueAtNode(index, x, bjt.nodes[2]);

    device::BjtLinearization lin =
        device::linearizeBjt(vc, vb, ve, params, temperature);

    int rows[3] = {c, base, e};
    int cols[3] = {c, base, e};
    double voltages[3] = {vc, vb, ve};
    double currents[3] = {lin.ic, lin.ib, lin.ie};

    // BJT companion model is stamped as the direct Taylor form:
    //
    //     F(v_new) ~= J(v0) * v_new + F(v0) - J(v0) * v0
    //
    // MNA stores equations as A*x = b, so the residual A*x-b equals F.
    // Therefore:
    //
    //     A += J(v0)
    //     b += J(v0) * v0 - F(v0)
    //
    // This is equivalent to the usual companion-source construction, but for
    // a three-terminal Ebers-Moll device it keeps the Ic/Ib/Ie signs explicit.
    for (int row = 0; row < 3; row++) {
        double jx = 0.0;
        for (int col = 0; col < 3; col++) {
            double value = lin.jacobian[row][col];
            addToMatrix(A, rows[row], cols[col], value);
            jx += value * voltages[col];
        }
        addToRhs(b, rows[row], jx - currents[row]);
    }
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

    if (lin.mode >= 0) {
        // normal mode：gm 受控电流源，输出 drain -> source，控制 Vgate - Vsource。
        stampControlledCurrentSource(A, d, s, g, s, lin.gm);

        // normal mode：gmb 受控电流源，输出 drain -> source，控制 Vbulk - Vsource。
        stampControlledCurrentSource(A, d, s, bulk, s, lin.gmb);
    } else {
        // reverse mode：gm 受控电流源，输出 source -> drain，控制 Vgate - Vdrain。
        stampControlledCurrentSource(A, s, d, g, d, lin.gm);

        // reverse mode：gmb 受控电流源，输出 source -> drain，控制 Vbulk - Vdrain。
        stampControlledCurrentSource(A, s, d, bulk, d, lin.gmb);
    }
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
            if (options.junctionGminOverride >= 0.0) {
                params.gmin = options.junctionGminOverride;
            }
            stampDiodeCompanion(index, A, b, e, params, x, options.temperature);
        } else if (e.type == 'Q') {
            device::BjtModelParams params = bjtParamsForInstance(e, models);
            stampBjtCompanion(index, A, b, e, params, x, options.temperature);
        } else if (e.type == 'M') {
            device::Mos1ModelParams params = mos1ParamsForInstance(e, models);
            if (options.junctionGminOverride >= 0.0) {
                params.gmin = options.junctionGminOverride;
            }
            stampMos1Companion(index, A, b, e, params, x, options.temperature);
        }
    }
}


//每次迭代就调用这个生成MNA
MnaSystem generateNonlinearMnaForIteration(const list<Element>& circuit,
                                           const CircuitIndex& index,
                                           const NonlinearModelLibrary& models,
                                           const vector<double>& x,
                                           const NonlinearMnaOptions& options) {
    checkSolutionSize(index, x);

    MnaSystem system(index);
    stampLinearCircuit(circuit, system.index, system.A, system.b,
                       options.sourceScale);
    stampNonlinearCompanions(circuit, system.index, system.A, system.b,
                             models, x, options);
    return system;
}

// 计算 MNA 残差向量 r = Ax - b
vector<double> computeMnaResidual(const MnaSystem& system,
                                  const vector<double>& x) {
    if (x.size() != system.b.size()) {
        throw runtime_error("计算 MNA 残差时解向量长度不一致");
    }

    vector<double> residual(system.b.size(), 0.0);
    for (int row = 0; row < system.A.n; row++) {
        double lhs = 0.0;
        for (MatrixEntry* entry = system.A.rowHead[row];
             entry != nullptr; entry = entry->next) {
            lhs += entry->value * x[static_cast<size_t>(entry->col)];
        }
        residual[static_cast<size_t>(row)] =
            lhs - system.b[static_cast<size_t>(row)];
    }
    return residual;
}
