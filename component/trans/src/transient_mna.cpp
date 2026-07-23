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

//找到这一刻的瞬态源值，并返回一个新的 Element，value 已经被更新为瞬态源值
Element withTransientSourceValue(const Element& e, double time) {
    Element evaluated = e;
    evaluated.value = transientSourceValue(e, time);
    return evaluated;
}

bool isVoltageVariableName(const string& variableName) {
    return variableName.size() >= 3 &&
           variableName[0] == 'V' &&
           variableName[1] == '(';
}

void stampNodeGmin(const CircuitIndex& index, SparseMatrix& A, double nodeGmin) {
    if (nodeGmin <= 0.0) {
        return;
    }
    for (size_t i = 0; i < index.variableNames.size(); i++) {
        if (isVoltageVariableName(index.variableNames[i])) {
            addToMatrix(A, static_cast<int>(i), static_cast<int>(i), nodeGmin);
        }
    }
}

void stampTwoTerminalChargeCompanion(SparseMatrix& A,
                                     vector<double>& b,
                                     int p,
                                     int m,
                                     double voltage,
                                     double charge,
                                     double previousCharge,
                                     double dChargeDVoltage,
                                     double timeStep) {
    double conductance = dChargeDVoltage / timeStep;
    double current = (charge - previousCharge) / timeStep;
    double ieq = current - conductance * voltage;
    stampTwoTerminalConductance(A, p, m, conductance);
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
                               double timeStep) {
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
    stampTwoTerminalChargeCompanion(A, b, p, m, q.vd, q.q,
                                    previousCharge, q.dqDvd, timeStep);
}

void stampBjtChargeCompanion(const CircuitIndex& index,
                             SparseMatrix& A,
                             vector<double>& b,
                             const Element& bjt,
                             const device::BjtModelParams& params,
                             const TransientState& state,
                             const vector<double>& x,
                             double temperature,
                             double timeStep) {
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
                                    q.dqbeDvbe, timeStep);
    stampTwoTerminalChargeCompanion(A, b, base, c,
                                    vb - vc, type * q.qbc,
                                    type * previous.qbc,
                                    q.dqbcDvbc, timeStep);
}

void stampMosChargeCompanion(const CircuitIndex& index,
                             SparseMatrix& A,
                             vector<double>& b,
                             const Element& mos,
                             const device::Mos1ModelParams& params,
                             const TransientState& state,
                             const vector<double>& x,
                             double temperature,
                             double timeStep) {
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
            double value = q.chargeJacobian[row][col] / timeStep;
            addToMatrix(A, nodes[row], nodes[col], value);
            jx += value * voltages[col];
        }
        double current =
            (q.terminalCharge[row] - previous.terminalCharge[row]) /
            timeStep;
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
                                    double timeStep) {
    for (const Element& e : circuit) {
        if (e.type == 'D') {
            device::DiodeModelParams params = diodeParamsForInstance(e, models);
            if (options.junctionGminOverride >= 0.0) {
                params.gmin = options.junctionGminOverride;
            }
            stampDiodeChargeCompanion(index, A, b, e, params, state, x,
                                      options.temperature, timeStep);
        } else if (e.type == 'Q') {
            device::BjtModelParams params = bjtParamsForInstance(e, models);
            stampBjtChargeCompanion(index, A, b, e, params, state, x,
                                    options.temperature, timeStep);
        } else if (e.type == 'M') {
            device::Mos1ModelParams params = mos1ParamsForInstance(e, models);
            if (options.junctionGminOverride >= 0.0) {
                params.gmin = options.junctionGminOverride;
            }
            stampMosChargeCompanion(index, A, b, e, params, state, x,
                                    options.temperature, timeStep);
        }
    }
}

} // namespace

//后面换上非线性器件就不用了
void checkSupportedLinearTransientCircuit(const list<Element>& circuit) {
    for (const Element& e : circuit) {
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
                break;
            default:
                throw runtime_error("linear transient 暂不支持元件: " + e.name);
        }
    }
}

MnaSystem generateLinearTransientMnaForStep(const list<Element>& circuit,
                                            const CircuitIndex& index,
                                            const TransientState& state,
                                            double time,
                                            double timeStep,
                                            double nodeGmin) {
    MnaSystem system(index);

    for (const Element& e : circuit) {
        switch (e.type) {
            case '.':
                break;
            case 'C':
                stampCapacitorBackwardEuler(index, system.A, system.b, e, state, timeStep);
                break;
            case 'L':
                stampInductorBackwardEuler(index, system.A, system.b, e, state, timeStep);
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

    stampNodeGmin(index, system.A, nodeGmin);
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
    const NonlinearMnaOptions& options,
    double nodeGmin) {
    if (timeStep <= 0.0) {
        throw runtime_error("transient timeStep 必须为正");
    }
    checkSolutionSize(index, x);

    MnaSystem system =
        generateLinearTransientMnaForStep(circuit, index, state, time,
                                          timeStep, nodeGmin);
    stampNonlinearCompanions(circuit, index, system.A, system.b, models, x,
                             options);
    stampNonlinearChargeCompanions(circuit, index, system.A, system.b,
                                   models, state, x, options, timeStep);
    return system;
}
