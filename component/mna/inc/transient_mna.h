#ifndef LSPICE_TRANSIENT_MNA_H
#define LSPICE_TRANSIENT_MNA_H

#include <vector>

#include "mna.h"
#include "nonlinear_mna.h"
#include "transient_method.h"
#include "transient_state.h"

// 每个时间步从 staticBase clone，再只补 C/L companion 和该时刻 V/I 源。
MnaSystem generateLinearTransientMnaForStep(const MnaSystem& staticBase,
                                            const InstanceArguments& instances,
                                            const TransientState& state,
                                            double time,
                                            double timeStep,
                                            TransientIntegrationMethod method);

MnaSystem generateNonlinearTransientMnaForIteration(
    const MnaSystem& linearStepBase,
    const InstanceArguments& instances,
    const TransientState& state,
    const std::vector<double>& x,
    double timeStep,
    TransientIntegrationMethod method,
    const NonlinearMnaOptions& options = {});

#endif
