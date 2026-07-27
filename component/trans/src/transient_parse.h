#ifndef LSPICE_TRANSIENT_PARSE_H
#define LSPICE_TRANSIENT_PARSE_H

#include <list>
#include <string>
#include <vector>

#include "parse.h"
#include "transient_solver.h"

struct TransientInitialAssignment {
    enum class Kind {
        NodeVoltage,
        BranchCurrent
    };

    Kind kind = Kind::NodeVoltage;
    std::string name;
    double value = 0.0;
};

bool findTransientCommand(const std::list<Element>& circuit,
                          TransientAnalysisOptions& options);

bool findInitialCondition(const Element& e, double& value);

std::vector<TransientInitialAssignment> collectInitialAssignments(
    const std::list<Element>& circuit);

std::vector<std::string> collectProbeVariables(
    const std::list<Element>& circuit);

double transientSourceValue(const Element& e, double time);

double nextTransientSourceBreakpoint(const std::list<Element>& circuit,
                                     double time,
                                     double stop);

#endif
