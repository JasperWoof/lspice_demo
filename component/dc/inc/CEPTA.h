#ifndef LSPICE_DC_CEPTA_H
#define LSPICE_DC_CEPTA_H

#include "dc_convergence.h"

// Compound Element Pseudo-Transient Analysis。当前只使用 RVC：每个非地
// 节点经一条串联的 pseudo-R / pseudo-C 支路接地；不为电压型支路添加 GVL。
DcConvergenceResult solveCepta(const DcConvergenceProblem& problem,
                               const std::vector<double>& initialX,
                               const DcConvergenceOptions& options);

#endif
