#include "transient_mna.h"

#include <stdexcept>
#include <vector>

#include "../../device/bjt_model.h"
#include "../../device/diode_model.h"
#include "../../device/mos1_model.h"
#include "nonlinear_mna.h"
#include "transient_parse.h"

using namespace std;

namespace {

double integrationAlpha(TransientIntegrationMethod method, double timeStep) {
    return method == TransientIntegrationMethod::Trapezoidal
               ? 2.0 / timeStep
               : 1.0 / timeStep;
}

void stampTwoTerminalConductance(const CircuitIndex& index,
                                 SparseMatrix& A,
                                 const Element& e,
                                 double conductance) {
    int p = nodeOf(index, e, 0);
    int m = nodeOf(index, e, 1);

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
                          const Element& e,
                          double current) {
    int p = nodeOf(index, e, 0);
    int m = nodeOf(index, e, 1);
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

//后退欧拉电容的伴随模型
void stampCapacitorBackwardEuler(const CircuitIndex& index,
                                 SparseMatrix& A,
                                 vector<double>& b,
                                 const Element& e,
                                 const TransientState& state,
                                 double timeStep) {
    if (e.value < 0.0) {
        throw runtime_error(e.name + " 的电容值不能为负");
    }
    if (timeStep <= 0.0) {
        throw runtime_error("transient timeStep 必须为正");
    }

    // BE capacitor companion:
    //
    //     i_{n+1} = C * (u_{n+1} - u_n) / h
    //             = (C / h) * u_{n+1} - (C / h) * u_n
    //
    // Current is defined from p to m, u = Vp - Vm.
    // The first term is stamped as a conductance G = C / h.
    // The history term is stamped as an independent current source:
    //
    //     I_hist = -(C / h) * u_n
    //
    double conductance = e.value / timeStep;
    double previousVoltage = 0.0;
    auto it = state.capacitorVoltage.find(e.name);
    if (it != state.capacitorVoltage.end()) {
        previousVoltage = it->second;
    }

    stampTwoTerminalConductance(index, A, e, conductance);
    stampCurrentFromPToM(index, b, e, -conductance * previousVoltage);
}

void stampCapacitorTrapezoidal(const CircuitIndex& index,
                              SparseMatrix& A,
                              vector<double>& b,
                              const Element& e,
                              const TransientState& state,
                              double timeStep) {
    if (e.value < 0.0) {
        throw runtime_error(e.name + " 的电容值不能为负");
    }
    if (timeStep <= 0.0) {
        throw runtime_error("transient timeStep 必须为正");
    }

    // TR capacitor companion:
    //
    //     u_{n+1} - u_n = h / (2C) * (i_{n+1} + i_n)
    //
    // so, with current defined from p to m and u = Vp - Vm:
    //
    //     i_{n+1} = (2C / h) * u_{n+1}
    //                 - (2C / h) * u_n - i_n
    //
    // The first term is stamped as a conductance G = 2C / h.  The two
    // history terms are stamped as an independent current source:
    //
    //     I_hist = -(2C / h) * u_n - i_n
    //
    double conductance = 2.0 * e.value / timeStep;
    double previousVoltage = 0.0;
    double previousCurrent = 0.0;
    auto voltageIt = state.capacitorVoltage.find(e.name);
    if (voltageIt != state.capacitorVoltage.end()) {
        previousVoltage = voltageIt->second;
    }
    auto currentIt = state.capacitorCurrent.find(e.name);
    if (currentIt != state.capacitorCurrent.end()) {
        previousCurrent = currentIt->second;
    }

    stampTwoTerminalConductance(index, A, e, conductance);
    stampCurrentFromPToM(index, b, e,
                         -conductance * previousVoltage - previousCurrent);
}

//后退欧拉电感的伴随模型
void stampInductorBackwardEuler(const CircuitIndex& index,
                                SparseMatrix& A,
                                vector<double>& b,
                                const Element& e,
                                const TransientState& state,
                                double timeStep) {
    if (e.value < 0.0) {
        throw runtime_error(e.name + " 的电感值不能为负");
    }
    if (timeStep <= 0.0) {
        throw runtime_error("transient timeStep 必须为正");
    }

    // BE inductor companion with branch current i from p to m:
    //
    //     u_{n+1} = L * (i_{n+1} - i_n) / h
    //
    // Rearranged as an MNA branch equation:
    //
    //     u_{n+1} - (L / h) * i_{n+1} = -(L / h) * i_n
    //
    // So the KCL rows get the branch current column, and the branch
    // constraint row gets Vp - Vm - (L / h) * I(L) on the left side.
    //
    int p = nodeOf(index, e, 0);
    int m = nodeOf(index, e, 1);
    int branch = lookupBranchIndex(index, e.name);
    double resistance = e.value / timeStep;

    double previousCurrent = 0.0;
    auto it = state.inductorCurrent.find(e.name);
    if (it != state.inductorCurrent.end()) {
        previousCurrent = it->second;
    }

    addToMatrix(A, p, branch, 1.0);
    addToMatrix(A, m, branch, -1.0);
    addToMatrix(A, branch, p, 1.0);
    addToMatrix(A, branch, m, -1.0);
    addToMatrix(A, branch, branch, -resistance);
    addToRhs(b, branch, -resistance * previousCurrent);
}

void stampInductorTrapezoidal(const CircuitIndex& index,
                             SparseMatrix& A,
                             vector<double>& b,
                             const Element& e,
                             const TransientState& state,
                             double timeStep) {
    if (e.value < 0.0) {
        throw runtime_error(e.name + " 的电感值不能为负");
    }
    if (timeStep <= 0.0) {
        throw runtime_error("transient timeStep 必须为正");
    }

    // TR inductor companion with branch current i from p to m:
    //
    //     i_{n+1} - i_n = h / (2L) * (u_{n+1} + u_n)
    //
    // Rearranged as an MNA branch equation:
    //
    //     u_{n+1} - (2L / h) * i_{n+1}
    //         = -(2L / h) * i_n - u_n
    //
    // Thus the KCL rows get the branch-current column, and the branch
    // constraint row stamps Vp - Vm - (2L / h) * I(L) on the left side.
    // The right side contains both inductor history terms above.
    //
    int p = nodeOf(index, e, 0);
    int m = nodeOf(index, e, 1);
    int branch = lookupBranchIndex(index, e.name);
    double resistance = 2.0 * e.value / timeStep;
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

    addToMatrix(A, p, branch, 1.0);
    addToMatrix(A, m, branch, -1.0);
    addToMatrix(A, branch, p, 1.0);
    addToMatrix(A, branch, m, -1.0);
    addToMatrix(A, branch, branch, -resistance);
    addToRhs(b, branch,
             -resistance * previousCurrent - previousVoltage);
}

//找到这一刻的瞬态源值，并返回一个新的 Element，value 已经被更新为瞬态源值
Element withTransientSourceValue(const Element& e, double time) {
    Element evaluated = e;
    evaluated.value = transientSourceValue(e, time);
    return evaluated;
}

void stampTwoTerminalChargeCompanion(SparseMatrix& A,
                                     vector<double>& b,
                                     int p,
                                     int m,
                                     double voltage,
                                     double charge,
                                     double previousCharge,
                                     double previousCurrent,
                                     double dChargeDVoltage,
                                     double timeStep,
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
                               const Element& diode,
                               const device::DiodeModelParams& params,
                               const TransientState& state,
                               const vector<double>& x,
                               double temperature,
                               double timeStep,
                               TransientIntegrationMethod method) {
    int p = nodeOf(index, diode, 0);
    int m = nodeOf(index, diode, 1);
    double vp = valueAtIndex(x, p);
    double vm = valueAtIndex(x, m);
    device::DiodeCharge q =
        device::evaluateDiodeCharge(vp, vm, params, temperature);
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
                             const Element& bjt,
                             const device::BjtModelParams& params,
                             const TransientState& state,
                             const vector<double>& x,
                             double temperature,
                             double timeStep,
                             TransientIntegrationMethod method) {
    int c = nodeOf(index, bjt, 0);
    int base = nodeOf(index, bjt, 1);
    int e = nodeOf(index, bjt, 2);
    double vc = valueAtIndex(x, c);
    double vb = valueAtIndex(x, base);
    double ve = valueAtIndex(x, e);

    device::BjtCharge q =
        device::evaluateBjtCharge(vc, vb, ve, params, temperature);
    BjtChargeState previous;
    auto it = state.bjtCharge.find(bjt.name);
    if (it != state.bjtCharge.end()) {
        previous = it->second;
    }

    int type = params.type >= 0 ? 1 : -1;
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
                             const Element& mos,
                             const device::Mos1ModelParams& params,
                             const TransientState& state,
                             const vector<double>& x,
                             double temperature,
                             double timeStep,
                             TransientIntegrationMethod method) {
    int nodes[4] = {
        nodeOf(index, mos, 0),
        nodeOf(index, mos, 1),
        nodeOf(index, mos, 2),
        nodeOf(index, mos, 3),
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
                                   params, temperature);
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

void stampNonlinearChargeCompanions(const list<Element>& circuit,
                                    const CircuitIndex& index,
                                    SparseMatrix& A,
                                    vector<double>& b,
                                    const NonlinearModelLibrary& models,
                                    const TransientState& state,
                                    const vector<double>& x,
                                    const NonlinearMnaOptions& options,
                                    double timeStep,
                                    TransientIntegrationMethod method) {
    for (const Element& e : circuit) {
        if (e.type == 'D') {
            device::DiodeModelParams params = diodeParamsForInstance(e, models);
            stampDiodeChargeCompanion(index, A, b, e, params, state, x,
                                      options.temperature, timeStep, method);
        } else if (e.type == 'Q') {
            device::BjtModelParams params = bjtParamsForInstance(e, models);
            stampBjtChargeCompanion(index, A, b, e, params, state, x,
                                    options.temperature, timeStep, method);
        } else if (e.type == 'M') {
            device::Mos1ModelParams params = mos1ParamsForInstance(e, models);
            stampMosChargeCompanion(index, A, b, e, params, state, x,
                                    options.temperature, timeStep, method);
        }
    }
}

} // namespace

MnaSystem generateLinearTransientMnaForStep(const list<Element>& circuit,
                                            const CircuitIndex& index,
                                            const TransientState& state,
                                            double time,
                                            double timeStep,
                                            TransientIntegrationMethod method) {
    MnaSystem system(index);

    for (const Element& e : circuit) {
        switch (e.type) {
            case '.':
                break;
            case 'C':
                if (method == TransientIntegrationMethod::Trapezoidal) {
                    stampCapacitorTrapezoidal(index, system.A, system.b, e,
                                             state, timeStep);
                } else {
                    stampCapacitorBackwardEuler(index, system.A, system.b, e,
                                                state, timeStep);
                }
                break;
            case 'L':
                if (method == TransientIntegrationMethod::Trapezoidal) {
                    stampInductorTrapezoidal(index, system.A, system.b, e,
                                            state, timeStep);
                } else {
                    stampInductorBackwardEuler(index, system.A, system.b, e,
                                               state, timeStep);
                }
                break;
            case 'V':
            case 'I':
                stampLinearElement(index, system.A, system.b,
                                   withTransientSourceValue(e, time));
                break;
            default:
                stampLinearElement(index, system.A, system.b, e);
                break;
        }
    }

    return system;
}

MnaSystem generateNonlinearTransientMnaForIteration(
    const list<Element>& circuit,
    const CircuitIndex& index,
    const NonlinearModelLibrary& models,
    const TransientState& state,
    const vector<double>& x,
    double time,
    double timeStep,
    TransientIntegrationMethod method,
    const NonlinearMnaOptions& options) {
    if (timeStep <= 0.0) {
        throw runtime_error("transient timeStep 必须为正");
    }
    checkSolutionSize(index, x);

    MnaSystem system =
        generateLinearTransientMnaForStep(circuit, index, state, time,
                                          timeStep, method);
    stampNonlinearCompanions(circuit, index, system.A, system.b, models, x,
                             options);
    stampNonlinearChargeCompanions(circuit, index, system.A, system.b,
                                   models, state, x, options, timeStep,
                                   method);
    return system;
}
