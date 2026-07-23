#ifndef LSPICE_TRANSIENT_MNA_H
#define LSPICE_TRANSIENT_MNA_H

#include <list>
#include <vector>

#include "mna.h"
#include "nonlinear_mna.h"
#include "transient_state.h"

void checkSupportedLinearTransientCircuit(const std::list<Element>& circuit);

MnaSystem generateLinearTransientMnaForStep(const std::list<Element>& circuit,
                                            const CircuitIndex& index,
                                            const TransientState& state,
                                            double time,
                                            double timeStep,
                                            double nodeGmin = 0.0);

MnaSystem generateNonlinearTransientMnaForIteration(
    const std::list<Element>& circuit,
    const CircuitIndex& index,
    const NonlinearModelLibrary& models,
    const TransientState& state,
    const std::vector<double>& x,
    double time,
    double timeStep,
    const NonlinearMnaOptions& options = {},
    double nodeGmin = 0.0);

#endif
