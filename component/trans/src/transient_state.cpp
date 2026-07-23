#include "transient_state.h"

#include <set>
#include <stdexcept>

#include "../../device/bjt_model.h"
#include "../../device/diode_model.h"
#include "../../device/mos1_model.h"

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
                                  const Element& e,
                                  double voltage) {
    int p = nodeOf(index, e, 0);
    int m = nodeOf(index, e, 1);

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
                             const vector<TransientInitialAssignment>& assignments) {
    for (const TransientInitialAssignment& assignment : assignments) {
        if (assignment.kind == TransientInitialAssignment::Kind::NodeVoltage) {
            int node = lookupNodeIndex(index, assignment.name);
            setNodeVoltage(x, node, assignment.value);
        } else {
            int branch = lookupBranchIndex(index, assignment.name);
            setBranchCurrent(x, branch, assignment.value);
        }
    }
}

set<string> assignedNodeNames(const vector<TransientInitialAssignment>& assignments) {
    set<string> names;
    for (const TransientInitialAssignment& assignment : assignments) {
        if (assignment.kind == TransientInitialAssignment::Kind::NodeVoltage) {
            names.insert(upperCopy(assignment.name));
        }
    }
    return names;
}

set<string> assignedBranchNames(const vector<TransientInitialAssignment>& assignments) {
    set<string> names;
    for (const TransientInitialAssignment& assignment : assignments) {
        if (assignment.kind == TransientInitialAssignment::Kind::BranchCurrent) {
            names.insert(upperCopy(assignment.name));
        }
    }
    return names;
}

bool capacitorIsCoveredByNodeAssignment(
    const Element& e,
    const set<string>& nodeAssignments) {
    if (e.nodes.size() < 2) {
        return false;
    }
    return nodeAssignments.count(upperCopy(e.nodes[0])) > 0 ||
           nodeAssignments.count(upperCopy(e.nodes[1])) > 0;
}

} // namespace

//二端元器件两端的电压差
double voltageBetweenNodes(const CircuitIndex& index,
                           const vector<double>& x,
                           const Element& e) {
    int p = nodeOf(index, e, 0);
    int m = nodeOf(index, e, 1);
    return valueAtIndex(x, p) - valueAtIndex(x, m);
}

//初始化瞬态元件
InitialTransientCondition initializeTransientCondition(
    const list<Element>& circuit,
    const CircuitIndex& index,
    const vector<double>& opSolution,
    bool applyInitialConditions,
    const vector<TransientInitialAssignment>& assignments) {
    vector<double> x(index.variableNames.size(), 0.0);
    if (opSolution.size() == x.size()) {
        x = opSolution;
    }

    set<string> nodeAssignments;
    set<string> branchAssignments;
    if (applyInitialConditions) {
        applyInitialAssignments(x, index, assignments);
        nodeAssignments = assignedNodeNames(assignments);
        branchAssignments = assignedBranchNames(assignments);
    }

    TransientState state;

    for (const Element& e : circuit) {
        double ic = 0.0;// 默认初始条件为0
        bool hasDeviceIc = applyInitialConditions && findInitialCondition(e, ic);

        if (e.type == 'C') {
            bool coveredByNodeIc = capacitorIsCoveredByNodeAssignment(e, nodeAssignments);
            if (hasDeviceIc && !coveredByNodeIc) {
                applyVoltageInitialCondition(x, index, e, ic);
            }
            state.capacitorVoltage[e.name] =
                (hasDeviceIc && !coveredByNodeIc) ? ic : voltageBetweenNodes(index, x, e);
        } else if (e.type == 'L') {
            int branch = lookupBranchIndex(index, e.name);
            bool coveredByBranchIc = branchAssignments.count(upperCopy(e.name)) > 0;
            if (hasDeviceIc && !coveredByBranchIc) {
                x[branch] = ic;
            }
            state.inductorCurrent[e.name] =
                (hasDeviceIc && !coveredByBranchIc) ? ic : valueAtIndex(x, branch);
        }
    }

    return InitialTransientCondition{x, state};
}

//每个 accepted time step 结束后更新瞬态状态
void updateTransientState(const list<Element>& circuit,
                          const CircuitIndex& index,
                          const vector<double>& x,
                          TransientState& state) {
    for (const Element& e : circuit) {
        if (e.type == 'C') {
            state.capacitorVoltage[e.name] = voltageBetweenNodes(index, x, e);
        } else if (e.type == 'L') {
            int branch = lookupBranchIndex(index, e.name);
            state.inductorCurrent[e.name] = valueAtIndex(x, branch);
        }
    }
}

void updateNonlinearTransientState(const list<Element>& circuit,
                                   const CircuitIndex& index,
                                   const NonlinearModelLibrary& models,
                                   const vector<double>& x,
                                   TransientState& state,
                                   double temperature) {
    for (const Element& e : circuit) {
        if (e.type == 'D') {
            if (e.nodes.size() < 2) {
                throw runtime_error(e.name + " 缺少二极管节点");
            }
            device::DiodeModelParams params =
                diodeParamsForInstance(e, models);
            double vp = valueAtIndex(x, nodeOf(index, e, 0));
            double vm = valueAtIndex(x, nodeOf(index, e, 1));
            device::DiodeCharge q =
                device::evaluateDiodeCharge(vp, vm, params, temperature);
            state.diodeCharge[e.name] = q.q;
        } else if (e.type == 'Q') {
            if (e.nodes.size() < 3) {
                throw runtime_error(e.name + " 缺少 BJT 节点");
            }
            device::BjtModelParams params = bjtParamsForInstance(e, models);
            double vc = valueAtIndex(x, nodeOf(index, e, 0));
            double vb = valueAtIndex(x, nodeOf(index, e, 1));
            double ve = valueAtIndex(x, nodeOf(index, e, 2));
            device::BjtCharge q =
                device::evaluateBjtCharge(vc, vb, ve, params, temperature);
            state.bjtCharge[e.name] = BjtChargeState{q.qbe, q.qbc};
        } else if (e.type == 'M') {
            if (e.nodes.size() < 4) {
                throw runtime_error(e.name + " 缺少 MOS 节点");
            }
            device::Mos1ModelParams params = mos1ParamsForInstance(e, models);
            double vd = valueAtIndex(x, nodeOf(index, e, 0));
            double vg = valueAtIndex(x, nodeOf(index, e, 1));
            double vs = valueAtIndex(x, nodeOf(index, e, 2));
            double vb = valueAtIndex(x, nodeOf(index, e, 3));
            device::Mos1Charge q =
                device::evaluateMos1Charge(vd, vg, vs, vb, params,
                                           temperature);
            MosChargeState stored;
            stored.terminalCharge = q.terminalCharge;
            state.mosCharge[e.name] = stored;
        }
    }
}
