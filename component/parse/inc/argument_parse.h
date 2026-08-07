#ifndef LSPICE_ARGUMENT_PARSE_H
#define LSPICE_ARGUMENT_PARSE_H

#include <list>
#include <map>
#include <optional>
#include <string>
#include <vector>

#include "../../device/inc/bjt_model.h"
#include "../../device/inc/diode_model.h"
#include "../../device/inc/mos1_model.h"
#include "../../device/inc/mos2_model.h"
#include "parse.h"

// .MODEL 语句生成的模型库。
// key 使用模型名的大写形式，例如 "DMOD"、"NM"。
struct NonlinearModelLibrary {
    std::map<std::string, device::BjtModelParams> bjtModels;
    std::map<std::string, device::DiodeModelParams> diodeModels;
    std::map<std::string, device::Mos1ModelParams> mos1Models;
    std::map<std::string, device::Mos2ModelParams> mos2Models;
};

struct TransientAnalysisArguments {
    double step = 0.0;
    double stop = 0.0;
    double start = 0.0;
    bool useInitialConditions = false;
};

struct DcSweepArguments {
    std::string sourceName;
    double start = 0.0;
    double stop = 0.0;
    double step = 0.0;
};

// .PSTRAN 描述 DC 的伪时间收敛过程，不是物理 transient。
struct PseudoTransientArguments {
    std::map<std::string, double> parameters;
};

struct PrintRequest {
    std::string analysis;
    std::vector<std::string> expressions;
};

struct TransientInitialAssignment {
    enum class Kind { NodeVoltage, BranchCurrent };
    Kind kind = Kind::NodeVoltage;
    std::string name;
    double value = 0.0;
};

// 第一遍的产物：每个点命令只在 dispatchDirectives 的循环中处理一次。
struct DirectiveArguments {
    NonlinearModelLibrary models;
    std::optional<TransientAnalysisArguments> transient;
    std::optional<DcSweepArguments> dcSweep;
    std::optional<PseudoTransientArguments> pseudoTransient;
    bool operatingPoint = false;
    std::optional<double> temperatureCelsius;
    std::map<std::string, std::string> options;
    std::vector<TransientInitialAssignment> initialAssignments;
    std::vector<std::string> probes;
    std::vector<PrintRequest> printRequests;
    std::vector<Element> unhandled;
};

// 第二遍的产物：实例已经查到 model 并叠加了自己的 W/L/AREA/M 等参数。
struct LinearInstance {
    std::string name;
    char type = '\0';
    std::vector<std::string> nodes;
    std::string controlName;
    std::string valueText;
    double value = 0.0;
    std::vector<std::string> params;
};

struct DiodeInstance {
    std::string name;
    std::string anode;
    std::string cathode;
    device::DiodeModelParams params;
};

struct BjtInstance {
    std::string name;
    std::string collector;
    std::string base;
    std::string emitter;
    device::BjtModelParams params;
};

struct Mos1Instance {
    std::string name;
    std::string drain;
    std::string gate;
    std::string source;
    std::string bulk;
    std::string drainPrime;
    std::string sourcePrime;
    device::Mos1ModelParams params;
};

// MOS2 的沟道与结接在 drainPrime/sourcePrime 上。没有 RD/RS（或
// RSH*NRD/NRS）时，prime 名直接等于外部节点，不额外引入未知量。
struct Mos2Instance {
    std::string name;
    std::string drain;
    std::string gate;
    std::string source;
    std::string bulk;
    std::string drainPrime;
    std::string sourcePrime;
    device::Mos2ModelParams params;
};

struct InstanceArguments {
    std::vector<LinearInstance> linear;
    std::vector<DiodeInstance> diodes;
    std::vector<BjtInstance> bjts;
    std::vector<Mos1Instance> mos1;
    std::vector<Mos2Instance> mos2;
};

struct ParsedArguments {
    DirectiveArguments directives;
    InstanceArguments instances;
};

// 第一遍：处理模型、分析命令、选项与输出请求。
DirectiveArguments dispatchDirectives(const std::list<Element>& circuit);

// 第二遍：只处理普通元件，并把非线性实例绑定到第一遍建立的 model library。
InstanceArguments bindInstanceArguments(const std::list<Element>& circuit,
                                        const NonlinearModelLibrary& models);

// 固定为两遍扫描，不再由每一种点命令函数重复扫描整个 circuit。
ParsedArguments parseArguments(const std::list<Element>& circuit);

// 下列函数直接承接旧 transient_parse.cpp 中不属于点命令扫描的部分。
bool findInitialCondition(const LinearInstance& e, double& value);
double transientSourceValue(const LinearInstance& e, double time);
double nextTransientSourceBreakpoint(const std::vector<LinearInstance>& sources,
                                     double time,
                                     double stop);

#endif
