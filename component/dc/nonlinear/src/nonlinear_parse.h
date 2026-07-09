#ifndef LSPICE_NONLINEAR_PARSE_H
#define LSPICE_NONLINEAR_PARSE_H

#include <list>
#include <map>
#include <string>

#include "../../../device/diode_model.h"
#include "../../../device/mos1_model.h"
#include "../../linear/src/parse.h"

struct NonlinearModelLibrary {
    std::map<std::string, device::DiodeModelParams> diodeModels;
    std::map<std::string, device::Mos1ModelParams> mos1Models;
};

NonlinearModelLibrary buildNonlinearModelLibrary(const std::list<Element>& circuit);

device::DiodeModelParams diodeParamsForInstance(const Element& diode,
                                                const NonlinearModelLibrary& models);
device::Mos1ModelParams mos1ParamsForInstance(const Element& mos,
                                              const NonlinearModelLibrary& models);

#endif
