#include <cmath>
#include <iostream>
#include <list>
#include <sstream>
#include <stdexcept>
#include <string>

#include "parse.h"
#include "transient_parse.h"
#include "transient_solver.h"

using namespace std;

namespace {

list<Element> rcDischargeCircuit() {
    istringstream netlist(
        "R1 out 0 1\n"
        "C1 out 0 1 IC=1\n"
        ".TRAN 0.1 1 UIC\n"
        ".END\n");
    list<Element> circuit;
    parseNetlist(netlist, circuit);
    return circuit;
}

TransientAnalysisOptions baseOptions(const list<Element>& circuit) {
    TransientAnalysisOptions options;
    if (!findTransientCommand(circuit, options)) {
        throw runtime_error("test netlist 缺少 .TRAN");
    }
    options.initialStep = 0.1;
    options.maximumStep = 0.1;
    options.relativeTolerance = 1e9;
    return options;
}

double outVoltage(const TransientAnalysisResult& result, size_t point) {
    int out = lookupNodeIndex(result.index, "out");
    return result.points.at(point).solution.at(static_cast<size_t>(out));
}

void requireNear(double actual, double expected, double tolerance,
                 const string& message) {
    if (fabs(actual - expected) > tolerance) {
        throw runtime_error(message + ": actual=" + to_string(actual) +
                            ", expected=" + to_string(expected));
    }
}

void testBackwardEulerCompanion() {
    list<Element> circuit = rcDischargeCircuit();
    TransientAnalysisOptions options = baseOptions(circuit);
    options.method = TransientIntegrationMethod::BackwardEuler;

    TransientAnalysisResult result = solveLinearTransient(circuit, options);
    requireNear(outVoltage(result, 1), 1.0 / 1.1, 1e-12,
                "BE RC recurrence mismatch");
}

void testTrapezoidalCompanionAndHistory() {
    list<Element> circuit = rcDischargeCircuit();
    TransientAnalysisOptions options = baseOptions(circuit);
    options.method = TransientIntegrationMethod::Trapezoidal;

    TransientAnalysisResult result = solveLinearTransient(circuit, options);
    double firstBeStartup = 1.0 / 1.1;
    double trRatio = 19.0 / 21.0;
    requireNear(outVoltage(result, 2), firstBeStartup * trRatio, 1e-12,
                "TR RC recurrence/history mismatch");
}

void testAdaptiveStepChanges(TransientIntegrationMethod method,
                             const string& methodName) {
    list<Element> circuit = rcDischargeCircuit();
    TransientAnalysisOptions options;
    if (!findTransientCommand(circuit, options)) {
        throw runtime_error("test netlist 缺少 .TRAN");
    }
    options.method = method;

    TransientAnalysisResult result = solveLinearTransient(circuit, options);
    bool varied = false;
    for (size_t i = 2; i < result.points.size(); i++) {
        double previousStep =
            result.points[i - 1].time - result.points[i - 2].time;
        double currentStep =
            result.points[i].time - result.points[i - 1].time;
        if (fabs(currentStep - previousStep) >
            1e-12 * max(previousStep, currentStep)) {
            varied = true;
            break;
        }
    }
    if (!varied) {
        throw runtime_error(methodName +
                            " adaptive transient did not change its step");
    }
    requireNear(result.points.back().time, options.stop, 1e-14,
                "adaptive transient did not reach stop time");
}

} // namespace

int main() {
    try {
        testBackwardEulerCompanion();
        testTrapezoidalCompanionAndHistory();
        testAdaptiveStepChanges(TransientIntegrationMethod::BackwardEuler,
                                "BE");
        testAdaptiveStepChanges(TransientIntegrationMethod::Trapezoidal,
                                "TR");
        cout << "transient integration tests passed" << endl;
        return 0;
    } catch (const exception& ex) {
        cerr << "transient integration test failed: " << ex.what() << endl;
        return 1;
    }
}
