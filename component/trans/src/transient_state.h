#ifndef LSPICE_TRANSIENT_STATE_H
#define LSPICE_TRANSIENT_STATE_H

#include <array>
#include <list>
#include <map>
#include <string>
#include <vector>

#include "mna.h"
#include "nonlinear_parse.h"
#include "transient_method.h"
#include "transient_parse.h"

struct BjtChargeState {
    double qbe = 0.0;
    double qbc = 0.0;
    double ibe = 0.0;
    double ibc = 0.0;
};

struct MosChargeState {
    // Terminal order: drain, gate, source, bulk.
    std::array<double, 4> terminalCharge{{0.0, 0.0, 0.0, 0.0}};
    std::array<double, 4> terminalCurrent{{0.0, 0.0, 0.0, 0.0}};
};

struct TransientState {
    std::map<std::string, double> capacitorVoltage;
    std::map<std::string, double> capacitorCurrent;
    std::map<std::string, double> inductorCurrent;
    std::map<std::string, double> inductorVoltage;
    std::map<std::string, double> diodeCharge;
    std::map<std::string, double> diodeChargeCurrent;
    std::map<std::string, BjtChargeState> bjtCharge;
    std::map<std::string, MosChargeState> mosCharge;
};

struct InitialTransientCondition {
    std::vector<double> guess;
    TransientState state;
};

double voltageBetweenNodes(const CircuitIndex& index,
                           const std::vector<double>& x,
                           const Element& e);

InitialTransientCondition initializeTransientCondition(
    const std::list<Element>& circuit,
    const CircuitIndex& index,
    const std::vector<double>& opSolution,
    bool applyInitialConditions,
    const std::vector<TransientInitialAssignment>& assignments);

void updateTransientState(const std::list<Element>& circuit,
                          const CircuitIndex& index,
                          const std::vector<double>& x,
                          TransientState& state,
                          TransientIntegrationMethod method,
                          double timeStep);

void updateNonlinearTransientState(const std::list<Element>& circuit,
                                   const CircuitIndex& index,
                                   const NonlinearModelLibrary& models,
                                   const std::vector<double>& x,
                                   TransientState& state,
                                   TransientIntegrationMethod method,
                                   double timeStep,
                                   double temperature = 300.0);

#endif
