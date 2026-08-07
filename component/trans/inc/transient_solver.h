#ifndef LSPICE_TRANSIENT_SOLVER_H
#define LSPICE_TRANSIENT_SOLVER_H

#include <map>
#include <string>
#include <vector>

#include "../../mna/inc/mna.h"
#include "../../mna/inc/transient_method.h"
#include "../../parse/inc/argument_parse.h"

struct TransientAnalysisOptions {
    double step = 0.0;
    double stop = 0.0;
    double start = 0.0;
    bool useInitialConditions = false;
    TransientIntegrationMethod method =
        TransientIntegrationMethod::BackwardEuler;
    double initialStep = 0.0;
    double minimumStep = 0.0;
    double maximumStep = 0.0;
    double relativeTolerance = 1e-3;
    double voltageAbsoluteTolerance = 1e-6;
    double currentAbsoluteTolerance = 1e-12;
    double temperature = 300.0;
};

struct TransientPoint {
    double time = 0.0;
    std::vector<double> solution;
    // Norton 电感的电流不是 MNA 未知量；为支持 .PROBE I(L...)，在每个
    // 已接受时间点随解一起保存。
    std::map<std::string, double> inductorCurrents;
};

struct TransientAnalysisResult {
    bool completed = false;
    CircuitIndex index;
    std::vector<TransientPoint> points;
    std::string errorMessage;
};

TransientAnalysisResult solveTransient(const ParsedArguments& arguments,
                                       const TransientAnalysisOptions& options);

#endif
