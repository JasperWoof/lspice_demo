#ifndef LSPICE_NONLINEAR_MNA_H
#define LSPICE_NONLINEAR_MNA_H

#include <list>
#include <vector>

#include "../../linear/src/mna.h"
#include "nonlinear_parse.h"

struct NonlinearMnaOptions {
    double temperature = 300.0;
};

double valueAtNode(const CircuitIndex& index,
                   const std::vector<double>& x,
                   const std::string& nodeName);

void stampDiodeCompanion(const CircuitIndex& index,
                         SparseMatrix& A,
                         std::vector<double>& b,
                         const Element& diode,
                         const device::DiodeModelParams& params,
                         const std::vector<double>& x,
                         double temperature);

void stampMos1Companion(const CircuitIndex& index,
                        SparseMatrix& A,
                        std::vector<double>& b,
                        const Element& mos,
                        const device::Mos1ModelParams& params,
                        const std::vector<double>& x,
                        double temperature);

void stampNonlinearCompanions(const std::list<Element>& circuit,
                              const CircuitIndex& index,
                              SparseMatrix& A,
                              std::vector<double>& b,
                              const NonlinearModelLibrary& models,
                              const std::vector<double>& x,
                              const NonlinearMnaOptions& options = {});

MnaSystem generateNonlinearMnaForIteration(const std::list<Element>& circuit,
                                           const CircuitIndex& index,
                                           const NonlinearModelLibrary& models,
                                           const std::vector<double>& x,
                                           const NonlinearMnaOptions& options = {});

#endif
