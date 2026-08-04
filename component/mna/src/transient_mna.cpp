#include "transient_mna.h"

#include <algorithm>
#include <stdexcept>
#include <vector>

#include "../../device/inc/bjt_model.h"
#include "../../device/inc/diode_model.h"
#include "../../device/inc/mos1_model.h"
#include "../../device/inc/mos2_model.h"
#include "nonlinear_mna.h"

using namespace std;

namespace {

// 所有“电荷 Q -> 电流 i=dQ/dt”的 companion model 共用的离散积分系数。
// 若小信号电容为 C=dQ/dV，则动态等效电导 G=alpha*C：
//   Backward Euler: alpha=1/h，因此 G=C/h；
//   Trapezoidal:    alpha=2/h，因此 G=2C/h。
// 二极管/BJT/MOS 的结电荷也使用同一规则，只是 C 改为各自的 dQ/dV。
double integrationAlpha(TransientIntegrationMethod method, double timeStep) {
    return method == TransientIntegrationMethod::Trapezoidal
               ? 2.0 / timeStep
               : 1.0 / timeStep;
}

void stampTwoTerminalConductance(const CircuitIndex& index,
                                 SparseMatrix& A,
                                 const LinearInstance& e,
                                 double conductance) {
    int p = lookupNodeIndex(index, e.nodes[0]);
    int m = lookupNodeIndex(index, e.nodes[1]);

    addToMatrix(A, p, p, conductance);
    addToMatrix(A, p, m, -conductance);
    addToMatrix(A, m, p, -conductance);
    addToMatrix(A, m, m, conductance);
}

void stampTwoTerminalConductance(SparseMatrix& A, int p, int m,
                                 double conductance) {
    addToMatrix(A, p, p, conductance);
    addToMatrix(A, p, m, -conductance);
    addToMatrix(A, m, p, -conductance);
    addToMatrix(A, m, m, conductance);
}

void stampCurrentFromPToM(const CircuitIndex& index,
                          vector<double>& b,
                          const LinearInstance& e,
                          double current) {
    int p = lookupNodeIndex(index, e.nodes[0]);
    int m = lookupNodeIndex(index, e.nodes[1]);
    addToRhs(b, p, -current);
    addToRhs(b, m, current);
}

void stampCurrentFromPToM(vector<double>& b, int p, int m, double current) {
    addToRhs(b, p, -current);
    addToRhs(b, m, current);
}

double valueAtIndex(const vector<double>& x, int index) {
    if (index < 0) {
        return 0.0;
    }
    if (index >= static_cast<int>(x.size())) {
        throw runtime_error("transient MNA 解向量维度和 index 不一致");
    }
    return x[static_cast<size_t>(index)];
}

void checkSolutionSize(const CircuitIndex& index, const vector<double>& x) {
    if (x.size() != index.variableNames.size()) {
        throw runtime_error("transient nonlinear 当前迭代解向量长度和 MNA index 不一致");
    }
}

// 电容的 BE/TR Norton companion。两种积分法都先得到共同的 alpha，
// 再统一写成 i=conductance*u+historyCurrent。
void stampCapacitorCompanion(const CircuitIndex& index,
                             SparseMatrix& A,
                             vector<double>& b,
                             const LinearInstance& e,
                             const TransientState& state,
                             double timeStep,
                             TransientIntegrationMethod method) {
    if (e.value < 0.0) {
        throw runtime_error(e.name + " 的电容值不能为负");
    }
    if (timeStep <= 0.0) {
        throw runtime_error("transient timeStep 必须为正");
    }

    // BE: alpha=1/h, G=C/h,   Ihist=-G*u_n.
    // TR: alpha=2/h, G=2C/h, Ihist=-G*u_n-i_n.
    // Current is defined from p to m, u=Vp-Vm.
    double alpha = integrationAlpha(method, timeStep);
    double conductance = alpha * e.value;
    double previousVoltage = 0.0;
    double previousCurrent = 0.0;
    auto it = state.capacitorVoltage.find(e.name);
    if (it != state.capacitorVoltage.end()) {
        previousVoltage = it->second;
    }
    auto currentIt = state.capacitorCurrent.find(e.name);
    if (currentIt != state.capacitorCurrent.end()) {
        previousCurrent = currentIt->second;
    }

    double historyCurrent = -conductance * previousVoltage;
    if (method == TransientIntegrationMethod::Trapezoidal) {
        historyCurrent -= previousCurrent;
    }
    stampTwoTerminalConductance(index, A, e, conductance);
    stampCurrentFromPToM(index, b, e, historyCurrent);
}

// 电感的 BE/TR Norton companion。两种积分法同样写成
// i=conductance*u+historyCurrent；G=1/(alpha*L)。
void stampInductorCompanion(const CircuitIndex& index,
                            SparseMatrix& A,
                            vector<double>& b,
                            const LinearInstance& e,
                            const TransientState& state,
                            double timeStep,
                            TransientIntegrationMethod method) {
    if (e.value < 0.0) {
        throw runtime_error(e.name + " 的电感值不能为负");
    }
    if (timeStep <= 0.0) {
        throw runtime_error("transient timeStep 必须为正");
    }

    // BE: alpha=1/h, G=h/L,   Ihist=i_n.
    // TR: alpha=2/h, G=h/(2L), Ihist=i_n+G*u_n.
    // Current is defined from p to m. No I(L) branch unknown is needed.
    if (e.value == 0.0) {
        throw runtime_error(e.name + " 的电感值为 0，Norton 瞬态模型不支持");
    }
    double alpha = integrationAlpha(method, timeStep);
    double conductance = 1.0 / (alpha * e.value);

    double previousCurrent = 0.0;
    double previousVoltage = 0.0;
    auto currentIt = state.inductorCurrent.find(e.name);
    if (currentIt != state.inductorCurrent.end()) {
        previousCurrent = currentIt->second;
    }
    auto voltageIt = state.inductorVoltage.find(e.name);
    if (voltageIt != state.inductorVoltage.end()) {
        previousVoltage = voltageIt->second;
    }

    double historyCurrent = previousCurrent;
    if (method == TransientIntegrationMethod::Trapezoidal) {
        historyCurrent += conductance * previousVoltage;
    }
    stampTwoTerminalConductance(index, A, e, conductance);
    stampCurrentFromPToM(index, b, e, historyCurrent);
}

//找到这一刻的瞬态源值，并返回一个新的 LinearInstance，value 已经被更新为瞬态源值
LinearInstance withTransientSourceValue(const LinearInstance& e, double time) {
    LinearInstance evaluated = e;
    evaluated.value = transientSourceValue(e, time);
    return evaluated;
}

//每一步的牛顿迭代
void stampTwoTerminalChargeCompanion(SparseMatrix& A,
                                     vector<double>& b,
                                     int p, // p 端的 MNA 节点下标
                                     int m, // m 端的 MNA 节点下标；v=Vp-Vm，i 方向 p->m
                                     double voltage, // 当前 Newton 点 v^k
                                     double charge, // 当前 Newton 点 Q(v^k)
                                     double previousCharge, // 上一 accepted 时间步 Q_n
                                     double previousCurrent, // 上一 accepted 时间步 i_Q,n（仅 TR 使用）
                                     double dChargeDVoltage, // 当前 Newton 点 dQ/dv，即微分电容
                                     double timeStep, // 当前步长 h=t_(n+1)-t_n
                                     TransientIntegrationMethod method) { 
    // Two-terminal BE/TR charge companion, current defined from p -> m:
    //
    //     BE: i_Q(v_{n+1}) = [Q(v_{n+1}) - Q_n] / h
    //     TR: i_Q(v_{n+1}) = 2[Q(v_{n+1}) - Q_n] / h - i_Q,n
    //
    // At the Newton stamp point v^k:
    //
    //     C_Q^k = dQ/dv(v^k)
    // alpha is 1/h for BE and 2/h for TR.  The TR history current is
    // included in i_Q^k below.
    //
    // Linearized companion:
    //
    //     i_Q(v) ~= G_Q^k * v + I_eq^k
    //     I_eq^k = i_Q^k - G_Q^k * v^k
    //
    // MNA stamp:
    //
    //     G_Q^k -> conductance between p and m
    //     I_eq^k -> current source p -> m
    //
    // Thus dQ/dv is capacitance-like at the device interface, and the
    // integration method turns it into d(i_Q)/dv for the linear MNA solve.
    double alpha = integrationAlpha(method, timeStep);
    double historyCurrent =
        method == TransientIntegrationMethod::Trapezoidal
            ? previousCurrent
            : 0.0;
    double dynamicConductance = alpha * dChargeDVoltage;
    double dynamicCurrent =
        alpha * (charge - previousCharge) - historyCurrent;
    double ieq = dynamicCurrent - dynamicConductance * voltage;
    stampTwoTerminalConductance(A, p, m, dynamicConductance);
    stampCurrentFromPToM(b, p, m, ieq);
}

void stampDiodeChargeCompanion(const CircuitIndex& index,
                               SparseMatrix& A,
                               vector<double>& b,
                               const DiodeInstance& diode,
                               const TransientState& state,
                               const vector<double>& x,
                               double temperature,
                               double timeStep,
                               TransientIntegrationMethod method) {
    int p = lookupNodeIndex(index, diode.anode);
    int m = lookupNodeIndex(index, diode.cathode);
    double vp = valueAtIndex(x, p);
    double vm = valueAtIndex(x, m);
    device::DiodeCharge q =
        device::evaluateDiodeCharge(vp, vm, diode.params, temperature);
    double previousCharge = 0.0;
    auto it = state.diodeCharge.find(diode.name);
    if (it != state.diodeCharge.end()) {
        previousCharge = it->second;
    }
    double previousCurrent = 0.0;
    auto currentIt = state.diodeChargeCurrent.find(diode.name);
    if (currentIt != state.diodeChargeCurrent.end()) {
        previousCurrent = currentIt->second;
    }
    stampTwoTerminalChargeCompanion(A, b, p, m, q.vd, q.q,
                                    previousCharge, previousCurrent,
                                    q.dqDvd, timeStep, method);
}

void stampBjtChargeCompanion(const CircuitIndex& index,
                             SparseMatrix& A,
                             vector<double>& b,
                             const BjtInstance& bjt,
                             const TransientState& state,
                             const vector<double>& x,
                             double temperature,
                             double timeStep,
                             TransientIntegrationMethod method) {
    int c = lookupNodeIndex(index, bjt.collector);
    int base = lookupNodeIndex(index, bjt.base);
    int e = lookupNodeIndex(index, bjt.emitter);
    double vc = valueAtIndex(x, c);
    double vb = valueAtIndex(x, base);
    double ve = valueAtIndex(x, e);

    device::BjtCharge q =
        device::evaluateBjtCharge(vc, vb, ve, bjt.params, temperature);
    BjtChargeState previous;
    auto it = state.bjtCharge.find(bjt.name);
    if (it != state.bjtCharge.end()) {
        previous = it->second;
    }

    int type = bjt.params.type >= 0 ? 1 : -1;
    stampTwoTerminalChargeCompanion(A, b, base, e,
                                    vb - ve, type * q.qbe,
                                    type * previous.qbe,
                                    type * previous.ibe,
                                    q.dqbeDvbe, timeStep, method);
    stampTwoTerminalChargeCompanion(A, b, base, c,
                                    vb - vc, type * q.qbc,
                                    type * previous.qbc,
                                    type * previous.ibc,
                                    q.dqbcDvbc, timeStep, method);
}

void stampMosChargeCompanion(const CircuitIndex& index,
                             SparseMatrix& A,
                             vector<double>& b,
                             const Mos1Instance& mos,
                             const TransientState& state,
                             const vector<double>& x,
                             double temperature,
                             double timeStep,
                             TransientIntegrationMethod method) {
    int nodes[4] = {
        lookupNodeIndex(index, mos.drainPrime),
        lookupNodeIndex(index, mos.gate),
        lookupNodeIndex(index, mos.sourcePrime),
        lookupNodeIndex(index, mos.bulk),
    };
    double voltages[4] = {
        valueAtIndex(x, nodes[0]),
        valueAtIndex(x, nodes[1]),
        valueAtIndex(x, nodes[2]),
        valueAtIndex(x, nodes[3]),
    };

    device::Mos1Charge q =
        device::evaluateMos1Charge(voltages[0], voltages[1],
                                   voltages[2], voltages[3],
                                   mos.params, temperature);
    MosChargeState previous;
    auto it = state.mosCharge.find(mos.name);
    if (it != state.mosCharge.end()) {
        previous = it->second;
    }

    for (int row = 0; row < 4; row++) {
        double jx = 0.0;
        for (int col = 0; col < 4; col++) {
            double value =
                integrationAlpha(method, timeStep) *
                q.chargeJacobian[row][col];
            addToMatrix(A, nodes[row], nodes[col], value);
            jx += value * voltages[col];
        }
        double current =
            integrationAlpha(method, timeStep) *
                (q.terminalCharge[row] -
                 previous.terminalCharge[row]) -
            (method == TransientIntegrationMethod::Trapezoidal
                 ? previous.terminalCurrent[row]
                 : 0.0);
        addToRhs(b, nodes[row], jx - current);
    }
}

// Meyer 的 Q 由 device 层按 ngspice 的递推式 q0=q1+C*(v0-v1) 保存。
// 这里和 PN 结一样，把真正的当前/历史 Q 交给通用积分 companion。
void stampMeyerCapacitorCompanion(SparseMatrix& A,
                                  vector<double>& b,
                                  int p,
                                  int m,
                                  double voltage,
                                  double charge,
                                  double previousCharge,
                                  double capacitance,
                                  double previousCurrent,
                                  double timeStep,
                                  TransientIntegrationMethod method) {
    stampTwoTerminalChargeCompanion(
        A, b, p, m, voltage, charge, previousCharge, previousCurrent,
        capacitance, timeStep, method);
}

void stampMos1MeyerCompanions(const CircuitIndex& index,
                              SparseMatrix& A,
                              vector<double>& b,
                              const Mos1Instance& mos,
                              const TransientState& state,
                              const vector<double>& x,
                              double temperature,
                              double timeStep,
                              TransientIntegrationMethod method) {
    const int d = lookupNodeIndex(index, mos.drainPrime);
    const int g = lookupNodeIndex(index, mos.gate);
    const int s = lookupNodeIndex(index, mos.sourcePrime);
    const int bulk = lookupNodeIndex(index, mos.bulk);
    const double vd = valueAtIndex(x, d);
    const double vg = valueAtIndex(x, g);
    const double vs = valueAtIndex(x, s);
    const double vb = valueAtIndex(x, bulk);
    device::Mos1MeyerTransientState previous;
    auto it = state.mos1Meyer.find(mos.name);
    if (it != state.mos1Meyer.end()) {
        previous = it->second;
    }
    const device::Mos1MeyerTransientStep meyer =
        device::evaluateMos1MeyerTransientStep(vd, vg, vs, vb, mos.params,
                                               previous, temperature);
    stampMeyerCapacitorCompanion(A, b, g, s, vg - vs, meyer.state.qgs,
                                 previous.qgs, meyer.capgs, previous.cqgs,
                                 timeStep, method);
    stampMeyerCapacitorCompanion(A, b, g, d, vg - vd, meyer.state.qgd,
                                 previous.qgd, meyer.capgd, previous.cqgd,
                                 timeStep, method);
    stampMeyerCapacitorCompanion(A, b, g, bulk, vg - vb, meyer.state.qgb,
                                 previous.qgb, meyer.capgb, previous.cqgb,
                                 timeStep, method);
}

void stampMos2ChargeCompanion(const CircuitIndex& index,
                              SparseMatrix& A,
                              vector<double>& b,
                              const Mos2Instance& mos,
                              const TransientState& state,
                              const vector<double>& x,
                              double temperature,
                              double timeStep,
                              TransientIntegrationMethod method) {
    int nodes[4] = {
        lookupNodeIndex(index, mos.drainPrime),
        lookupNodeIndex(index, mos.gate),
        lookupNodeIndex(index, mos.sourcePrime),
        lookupNodeIndex(index, mos.bulk),
    };
    double voltages[4] = {
        valueAtIndex(x, nodes[0]), valueAtIndex(x, nodes[1]),
        valueAtIndex(x, nodes[2]), valueAtIndex(x, nodes[3]),
    };

    device::Mos2Charge q =
        device::evaluateMos2Charge(voltages[0], voltages[1], voltages[2],
                                   voltages[3], mos.params, temperature);
    MosChargeState previous;
    auto it = state.mosCharge.find(mos.name);
    if (it != state.mosCharge.end()) {
        previous = it->second;
    }

    for (int row = 0; row < 4; row++) {
        double jx = 0.0;
        for (int col = 0; col < 4; col++) {
            double value = integrationAlpha(method, timeStep) *
                           q.chargeJacobian[row][col];
            addToMatrix(A, nodes[row], nodes[col], value);
            jx += value * voltages[col];
        }
        double current = integrationAlpha(method, timeStep) *
                             (q.terminalCharge[row] -
                              previous.terminalCharge[row]) -
                         (method == TransientIntegrationMethod::Trapezoidal
                              ? previous.terminalCurrent[row]
                              : 0.0);
        addToRhs(b, nodes[row], jx - current);
    }
}

void stampMos2MeyerCompanions(const CircuitIndex& index,
                              SparseMatrix& A,
                              vector<double>& b,
                              const Mos2Instance& mos,
                              const TransientState& state,
                              const vector<double>& x,
                              double temperature,
                              double timeStep,
                              TransientIntegrationMethod method) {
    const int d = lookupNodeIndex(index, mos.drainPrime);
    const int g = lookupNodeIndex(index, mos.gate);
    const int s = lookupNodeIndex(index, mos.sourcePrime);
    const int bulk = lookupNodeIndex(index, mos.bulk);
    const double vd = valueAtIndex(x, d);
    const double vg = valueAtIndex(x, g);
    const double vs = valueAtIndex(x, s);
    const double vb = valueAtIndex(x, bulk);
    device::Mos2MeyerTransientState previous;
    auto it = state.mos2Meyer.find(mos.name);
    if (it != state.mos2Meyer.end()) {
        previous = it->second;
    }
    const device::Mos2MeyerTransientStep meyer =
        device::evaluateMos2MeyerTransientStep(vd, vg, vs, vb, mos.params,
                                               previous, temperature);
    stampMeyerCapacitorCompanion(A, b, g, s, vg - vs, meyer.state.qgs,
                                 previous.qgs, meyer.capgs, previous.cqgs,
                                 timeStep, method);
    stampMeyerCapacitorCompanion(A, b, g, d, vg - vd, meyer.state.qgd,
                                 previous.qgd, meyer.capgd, previous.cqgd,
                                 timeStep, method);
    stampMeyerCapacitorCompanion(A, b, g, bulk, vg - vb, meyer.state.qgb,
                                 previous.qgb, meyer.capgb, previous.cqgb,
                                 timeStep, method);
}

void stampNonlinearChargeCompanions(const InstanceArguments& instances,
                                    const CircuitIndex& index,
                                    SparseMatrix& A,
                                    vector<double>& b,
                                    const TransientState& state,
                                    const vector<double>& x,
                                    const NonlinearMnaOptions& options,
                                    double timeStep,
                                    TransientIntegrationMethod method) {
    for (const DiodeInstance& diode : instances.diodes) {
        stampDiodeChargeCompanion(index, A, b, diode, state, x,
                                  options.temperature, timeStep, method);
    }
    for (const BjtInstance& bjt : instances.bjts) {
        stampBjtChargeCompanion(index, A, b, bjt, state, x,
                                options.temperature, timeStep, method);
    }
    for (const Mos1Instance& mos : instances.mos1) {
        stampMosChargeCompanion(index, A, b, mos, state, x,
                                options.temperature, timeStep, method);
        stampMos1MeyerCompanions(index, A, b, mos, state, x,
                                 options.temperature, timeStep, method);
    }
    for (const Mos2Instance& mos : instances.mos2) {
        stampMos2ChargeCompanion(index, A, b, mos, state, x,
                                 options.temperature, timeStep, method);
        stampMos2MeyerCompanions(index, A, b, mos, state, x,
                                 options.temperature, timeStep, method);
    }
}

} // namespace

MnaSystem generateLinearTransientMnaForStep(const MnaSystem& staticBase,
                                            const InstanceArguments& instances,
                                            const TransientState& state,
                                            double time,
                                            double timeStep,
                                            TransientIntegrationMethod method) {
    MnaSystem system = cloneMnaSystem(staticBase);

    for (const LinearInstance& e : instances.linear) {
        switch (e.type) {
            case 'C':
                stampCapacitorCompanion(system.index, system.A, system.b, e, state,
                                        timeStep, method);
                break;
            case 'L':
                stampInductorCompanion(system.index, system.A, system.b, e, state,
                                       timeStep, method);
                break;
            case 'V':
            case 'I':
                stampLinearElement(system.index, system.A, system.b,
                                   withTransientSourceValue(e, time));
                break;
            default:
                break;
        }
    }

    return system;
}

MnaSystem generateNonlinearTransientMnaForIteration(
    const MnaSystem& linearStepBase,
    const InstanceArguments& instances,
    const TransientState& state,
    const vector<double>& x,
    double timeStep,
    TransientIntegrationMethod method,
    const NonlinearMnaOptions& options) {
    if (timeStep <= 0.0) {
        throw runtime_error("transient timeStep 必须为正");
    }
    checkSolutionSize(linearStepBase.index, x);

    MnaSystem system = cloneMnaSystem(linearStepBase);
    //两个是分开打的stamp
    stampNonlinearCompanions(instances, system.index, system.A, system.b, x,
                             options);
    stampNonlinearChargeCompanions(instances, system.index, system.A, system.b,
                                   state, x, options, timeStep,
                                   method);
    return system;
}
