#ifndef LSPICE_TRANSIENT_MNA_H
#define LSPICE_TRANSIENT_MNA_H

#include <list>
#include <vector>

#include "mna.h"
#include "nonlinear_mna.h"
#include "transient_method.h"
#include "transient_state.h"

MnaSystem generateLinearTransientMnaForStep(const std::list<Element>& circuit,
                                            const CircuitIndex& index,
                                            const TransientState& state,
                                            double time,
                                            double timeStep,
                                            TransientIntegrationMethod method);

MnaSystem generateNonlinearTransientMnaForIteration(
    const std::list<Element>& circuit,
    const CircuitIndex& index,
    const NonlinearModelLibrary& models,
    const TransientState& state,
    const std::vector<double>& x,
    double time,
    double timeStep,
    TransientIntegrationMethod method,
    const NonlinearMnaOptions& options = {});

#endif
