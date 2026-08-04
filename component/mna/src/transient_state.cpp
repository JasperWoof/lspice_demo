#include "transient_state.h"

#include <set>
#include <stdexcept>

#include "../../device/inc/bjt_model.h"
#include "../../device/inc/diode_model.h"
#include "../../device/inc/mos1_model.h"
#include "../../device/inc/mos2_model.h"

using namespace std;

namespace {

double valueAtIndex(const vector<double>& x, int index) {
    if (index < 0) {
        return 0.0;
    }
    if (index >= static_cast<int>(x.size())) {
        throw runtime_error("transient 初值向量维度和 MNA index 不一致");
    }
    return x[index];
}

void setNodeVoltage(vector<double>& x, int node, double value) {
    if (node >= 0 && node < static_cast<int>(x.size())) {
        x[node] = value;
    }
}

void setBranchCurrent(vector<double>& x, int branch, double value) {
    if (branch >= 0 && branch < static_cast<int>(x.size())) {
        x[branch] = value;
    }
}

//根据element找到对应node的index并且设置对应的电压值
void applyVoltageInitialCondition(vector<double>& x,
                                  const CircuitIndex& index,
                                  const LinearInstance& e,
                                  double voltage) {
    int p = lookupNodeIndex(index, e.nodes[0]);
    int m = lookupNodeIndex(index, e.nodes[1]);

    if (p >= 0 && m < 0) {
        setNodeVoltage(x, p, voltage);
    } else if (p < 0 && m >= 0) {
        setNodeVoltage(x, m, -voltage);
    } else if (p >= 0 && m >= 0) { //如果没有地的话就设置两个节点的电压差，保持m节点电压不变
        setNodeVoltage(x, p, valueAtIndex(x, m) + voltage);
    }
}

void applyInitialAssignments(vector<double>& x,
                             const CircuitIndex& index,
                             const vector<TransientInitialAssignment>& assignments,
                             const set<string>& inductorNames) {
    for (const TransientInitialAssignment& assignment : assignments) {
        if (assignment.kind == TransientInitialAssignment::Kind::NodeVoltage) {
            int node = lookupNodeIndex(index, assignment.name);
            setNodeVoltage(x, node, assignment.value);
        } else {
            if (inductorNames.count(toUpperCopy(assignment.name)) > 0) {
                continue;
            }
            int branch = lookupBranchIndex(index, assignment.name);
            setBranchCurrent(x, branch, assignment.value);
        }
    }
}

set<string> assignedNodeNames(const vector<TransientInitialAssignment>& assignments) {
    set<string> names;
    for (const TransientInitialAssignment& assignment : assignments) {
        if (assignment.kind == TransientInitialAssignment::Kind::NodeVoltage) {
            names.insert(toUpperCopy(assignment.name));
        }
    }
    return names;
}

set<string> assignedBranchNames(const vector<TransientInitialAssignment>& assignments) {
    set<string> names;
    for (const TransientInitialAssignment& assignment : assignments) {
        if (assignment.kind == TransientInitialAssignment::Kind::BranchCurrent) {
            names.insert(toUpperCopy(assignment.name));
        }
    }
    return names;
}

set<string> inductorNames(const InstanceArguments& instances) {
    set<string> names;
    for (const LinearInstance& e : instances.linear) {
        if (e.type == 'L') {
            names.insert(toUpperCopy(e.name));
        }
    }
    return names;
}

map<string, double> assignedInductorCurrents(
    const vector<TransientInitialAssignment>& assignments,
    const set<string>& inductorNames) {
    map<string, double> currents;
    for (const TransientInitialAssignment& assignment : assignments) {
        string name = toUpperCopy(assignment.name);
        if (assignment.kind == TransientInitialAssignment::Kind::BranchCurrent &&
            inductorNames.count(name) > 0) {
            currents[name] = assignment.value;
        }
    }
    return currents;
}

bool capacitorIsCoveredByNodeAssignment(
    const LinearInstance& e,
    const set<string>& nodeAssignments) {
    return nodeAssignments.count(toUpperCopy(e.nodes[0])) > 0 ||
           nodeAssignments.count(toUpperCopy(e.nodes[1])) > 0;
}

double updatedDerivative(double value,
                         double previousValue,
                         double previousDerivative,
                         TransientIntegrationMethod method,
                         double timeStep) {
    if (timeStep <= 0.0) {
        return 0.0;
    }
    double slope = (value - previousValue) / timeStep;
    if (method == TransientIntegrationMethod::Trapezoidal) {
        return 2.0 * slope - previousDerivative;
    }
    return slope;
}

} // namespace

//二端元器件两端的电压差
double voltageBetweenNodes(const CircuitIndex& index,
                           const vector<double>& x,
                           const LinearInstance& e) {
    int p = lookupNodeIndex(index, e.nodes[0]);
    int m = lookupNodeIndex(index, e.nodes[1]);
    return valueAtIndex(x, p) - valueAtIndex(x, m);
}

//初始化瞬态元件
InitialTransientCondition initializeTransientCondition(
    const InstanceArguments& instances,
    const CircuitIndex& index,
    const vector<double>& opSolution,
    bool applyInitialConditions,
    const vector<TransientInitialAssignment>& assignments) {
    vector<double> x(index.variableNames.size(), 0.0);
    if (opSolution.size() == x.size()) {
        //把dc的初值解赋值给瞬态的初值解
        x = opSolution;
    }
    //set自动去重
    set<string> nodeAssignments;
    set<string> branchAssignments;
    set<string> inductors = inductorNames(instances);
    map<string, double> inductorCurrentAssignments;
    if (applyInitialConditions) {
        applyInitialAssignments(x, index, assignments, inductors);
        nodeAssignments = assignedNodeNames(assignments);
        branchAssignments = assignedBranchNames(assignments);
        inductorCurrentAssignments =
            assignedInductorCurrents(assignments, inductors);
    }

    TransientState state;

    for (const LinearInstance& e : instances.linear) {
        double ic = 0.0;// 默认初始条件为0
        bool hasDeviceIc = applyInitialConditions && findInitialCondition(e, ic);

        if (e.type == 'C') {
            bool coveredByNodeIc = capacitorIsCoveredByNodeAssignment(e, nodeAssignments);
            if (hasDeviceIc && !coveredByNodeIc) {
                applyVoltageInitialCondition(x, index, e, ic);
            }
            state.capacitorVoltage[e.name] =
                (hasDeviceIc && !coveredByNodeIc) ? ic : voltageBetweenNodes(index, x, e);
            state.capacitorCurrent[e.name] = 0.0;
        } else if (e.type == 'L') {
            bool coveredByBranchIc =
                branchAssignments.count(toUpperCopy(e.name)) > 0;
            state.inductorCurrent[e.name] =
                coveredByBranchIc ? inductorCurrentAssignments.at(toUpperCopy(e.name))
                : hasDeviceIc ? ic : 0.0;
            state.inductorVoltage[e.name] = voltageBetweenNodes(index, x, e);
        }
    }

    for (const Mos1Instance& mos : instances.mos1) {
        const double vd = valueAtIndex(x, lookupNodeIndex(index, mos.drainPrime));
        const double vg = valueAtIndex(x, lookupNodeIndex(index, mos.gate));
        const double vs = valueAtIndex(x, lookupNodeIndex(index, mos.sourcePrime));
        const double vb = valueAtIndex(x, lookupNodeIndex(index, mos.bulk));
        state.mos1Meyer[mos.name] =
            device::initializeMos1MeyerTransientState(vd, vg, vs, vb,
                                                      mos.params);
    }
    for (const Mos2Instance& mos : instances.mos2) {
        const double vd = valueAtIndex(x, lookupNodeIndex(index, mos.drainPrime));
        const double vg = valueAtIndex(x, lookupNodeIndex(index, mos.gate));
        const double vs = valueAtIndex(x, lookupNodeIndex(index, mos.sourcePrime));
        const double vb = valueAtIndex(x, lookupNodeIndex(index, mos.bulk));
        state.mos2Meyer[mos.name] =
            device::initializeMos2MeyerTransientState(vd, vg, vs, vb,
                                                      mos.params);
    }

    return InitialTransientCondition{x, state};
}

//每个 accepted time step 结束后更新瞬态状态
void updateTransientState(const InstanceArguments& instances,
                          const CircuitIndex& index,
                          const vector<double>& x,
                          TransientState& state,
                          TransientIntegrationMethod method,
                          double timeStep) {
    for (const LinearInstance& e : instances.linear) {
        if (e.type == 'C') {
            double voltage = voltageBetweenNodes(index, x, e);
            double previousVoltage = state.capacitorVoltage[e.name];
            double previousCurrent = state.capacitorCurrent[e.name];
            double current = timeStep > 0.0
                                 ? e.value * (voltage - previousVoltage) /
                                       timeStep
                                 : 0.0;
            state.capacitorCurrent[e.name] =
                method == TransientIntegrationMethod::Trapezoidal
                    ? 2.0 * current - previousCurrent
                    : current;
            state.capacitorVoltage[e.name] = voltage;
        } else if (e.type == 'L') {
            if (e.value <= 0.0 || timeStep <= 0.0) {
                throw runtime_error(e.name + " 的 Norton 瞬态电感要求 L 和 timeStep 为正");
            }
            double voltage = voltageBetweenNodes(index, x, e);
            double previousCurrent = state.inductorCurrent[e.name];
            double previousVoltage = state.inductorVoltage[e.name];
            double conductance = method == TransientIntegrationMethod::Trapezoidal
                                     ? timeStep / (2.0 * e.value)
                                     : timeStep / e.value;
            double historyCurrent = previousCurrent;
            if (method == TransientIntegrationMethod::Trapezoidal) {
                historyCurrent += conductance * previousVoltage;
            }
            state.inductorCurrent[e.name] = conductance * voltage + historyCurrent;
            state.inductorVoltage[e.name] = voltage;
        }
    }
}

void updateNonlinearTransientState(const InstanceArguments& instances,
                                   const CircuitIndex& index,
                                   const vector<double>& x,
                                   TransientState& state,
                                   TransientIntegrationMethod method,
                                   double timeStep,
                                   double temperature) {
    for (const DiodeInstance& diode : instances.diodes) {
        double vp = valueAtIndex(x, lookupNodeIndex(index, diode.anode));
        double vm = valueAtIndex(x, lookupNodeIndex(index, diode.cathode));
        device::DiodeCharge q =
            device::evaluateDiodeCharge(vp, vm, diode.params, temperature);
        double previousCharge = state.diodeCharge[diode.name];
        double previousCurrent = state.diodeChargeCurrent[diode.name];
        state.diodeChargeCurrent[diode.name] =
            updatedDerivative(q.q, previousCharge, previousCurrent,
                              method, timeStep);
        state.diodeCharge[diode.name] = q.q;
    }
    for (const BjtInstance& bjt : instances.bjts) {
        double vc = valueAtIndex(x, lookupNodeIndex(index, bjt.collector));
        double vb = valueAtIndex(x, lookupNodeIndex(index, bjt.base));
        double ve = valueAtIndex(x, lookupNodeIndex(index, bjt.emitter));
        device::BjtCharge q =
            device::evaluateBjtCharge(vc, vb, ve, bjt.params, temperature);
        BjtChargeState previous = state.bjtCharge[bjt.name];
        BjtChargeState stored;
        stored.qbe = q.qbe;
        stored.qbc = q.qbc;
        stored.ibe = updatedDerivative(q.qbe, previous.qbe, previous.ibe,
                                       method, timeStep);
        stored.ibc = updatedDerivative(q.qbc, previous.qbc, previous.ibc,
                                       method, timeStep);
        state.bjtCharge[bjt.name] = stored;
    }
    for (const Mos1Instance& mos : instances.mos1) {
        double vd = valueAtIndex(x, lookupNodeIndex(index, mos.drainPrime));
        double vg = valueAtIndex(x, lookupNodeIndex(index, mos.gate));
        double vs = valueAtIndex(x, lookupNodeIndex(index, mos.sourcePrime));
        double vb = valueAtIndex(x, lookupNodeIndex(index, mos.bulk));
        device::Mos1Charge q =
            device::evaluateMos1Charge(vd, vg, vs, vb, mos.params,
                                       temperature);
        MosChargeState stored;
        stored.terminalCharge = q.terminalCharge;
        MosChargeState previous = state.mosCharge[mos.name];
        for (int terminal = 0; terminal < 4; terminal++) {
            stored.terminalCurrent[terminal] = updatedDerivative(
                q.terminalCharge[terminal],
                previous.terminalCharge[terminal],
                previous.terminalCurrent[terminal],
                method, timeStep);
        }
        state.mosCharge[mos.name] = stored;

        const device::Mos1MeyerTransientState previousMeyer =
            state.mos1Meyer[mos.name];
        device::Mos1MeyerTransientStep meyer =
            device::evaluateMos1MeyerTransientStep(vd, vg, vs, vb, mos.params,
                                                   previousMeyer, temperature);
        meyer.state.cqgs = updatedDerivative(meyer.state.qgs,
                                              previousMeyer.qgs,
                                              previousMeyer.cqgs,
                                              method, timeStep);
        meyer.state.cqgd = updatedDerivative(meyer.state.qgd,
                                              previousMeyer.qgd,
                                              previousMeyer.cqgd,
                                              method, timeStep);
        meyer.state.cqgb = updatedDerivative(meyer.state.qgb,
                                              previousMeyer.qgb,
                                              previousMeyer.cqgb,
                                              method, timeStep);
        state.mos1Meyer[mos.name] = meyer.state;
    }
    for (const Mos2Instance& mos : instances.mos2) {
        double vd = valueAtIndex(x, lookupNodeIndex(index, mos.drainPrime));
        double vg = valueAtIndex(x, lookupNodeIndex(index, mos.gate));
        double vs = valueAtIndex(x, lookupNodeIndex(index, mos.sourcePrime));
        double vb = valueAtIndex(x, lookupNodeIndex(index, mos.bulk));
        device::Mos2Charge q =
            device::evaluateMos2Charge(vd, vg, vs, vb, mos.params,
                                       temperature);
        MosChargeState stored;
        stored.terminalCharge = q.terminalCharge;
        MosChargeState previous = state.mosCharge[mos.name];
        for (int terminal = 0; terminal < 4; terminal++) {
            stored.terminalCurrent[terminal] = updatedDerivative(
                q.terminalCharge[terminal], previous.terminalCharge[terminal],
                previous.terminalCurrent[terminal], method, timeStep);
        }
        state.mosCharge[mos.name] = stored;

        const device::Mos2MeyerTransientState previousMeyer =
            state.mos2Meyer[mos.name];
        device::Mos2MeyerTransientStep meyer =
            device::evaluateMos2MeyerTransientStep(vd, vg, vs, vb, mos.params,
                                                   previousMeyer, temperature);
        meyer.state.cqgs = updatedDerivative(meyer.state.qgs,
                                              previousMeyer.qgs,
                                              previousMeyer.cqgs,
                                              method, timeStep);
        meyer.state.cqgd = updatedDerivative(meyer.state.qgd,
                                              previousMeyer.qgd,
                                              previousMeyer.cqgd,
                                              method, timeStep);
        meyer.state.cqgb = updatedDerivative(meyer.state.qgb,
                                              previousMeyer.qgb,
                                              previousMeyer.cqgb,
                                              method, timeStep);
        state.mos2Meyer[mos.name] = meyer.state;
    }
}
