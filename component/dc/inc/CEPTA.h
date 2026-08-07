#ifndef LSPICE_DC_CEPTA_H
#define LSPICE_DC_CEPTA_H

#include "dc_convergence.h"

// Compound Element Pseudo-Transient Analysis。按 CEPTA 的复合元件规则：
// 独立电压源串联 GVL；独立电流源以及 BJT/MOS 的指定非线性支路并联 RVC。
DcConvergenceResult solveCepta(const DcConvergenceProblem& problem,
                               const std::vector<double>& initialX,
                               const DcConvergenceOptions& options);

#endif
