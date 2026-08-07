#include "argument_parse.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace std;

// 这里主要是把旧 nonlinear_parse.cpp 与 transient_parse.cpp 中的语义解析集中起来。
// 文本层的 trim、注释、续行、token 拆分仍留在同目录的 parse.cpp。
namespace {

//前几个字符是否一致
bool startsWith(const string& s, const string& prefix) {
    return s.size() >= prefix.size() &&
           equal(prefix.begin(), prefix.end(), s.begin());
}

//将PULSE后面的参数存储成array
vector<double> parseWaveformNumbers(const LinearInstance& e,
                                    const string& waveformName) {
    string joined = e.valueText;
    for (const string& param : e.params) {
        joined += " ";
        joined += param;
    }

    for (char& c : joined) {
        if (c == '(' || c == ')' || c == ',') {
            c = ' ';
        }
    }

    string token;
    stringstream ss(joined);
    vector<double> values;
    while (ss >> token) {
        string tokenUpper = toUpperCopy(token);
        if (tokenUpper == waveformName) {
            continue;
        }
        values.push_back(parseValue(token));
    }
    return values;
}

//给定time，计算PULSE波形此时的值
double pulseValueAt(const LinearInstance& e, double time) {
    vector<double> values = parseWaveformNumbers(e, "PULSE");
    if (values.size() < 2) {
        throw runtime_error(e.name + " 的 PULSE 至少需要 v1 和 v2");
    }

    double v1 = values[0];
    double v2 = values[1];
    double td = values.size() > 2 ? values[2] : 0.0;
    double tr = values.size() > 3 ? values[3] : 0.0;
    double tf = values.size() > 4 ? values[4] : 0.0;
    // pulse width
    double pw = values.size() > 5 ? values[5] : numeric_limits<double>::infinity();
    double per = values.size() > 6 ? values[6] : numeric_limits<double>::infinity();

    if (time < td) {
        return v1;
    }

    // 从第一个pulse来到现在有多久
    double localTime = time - td;
    if (isfinite(per) && per > 0.0) {
        //time所在的本周期开始到time过了多久
        localTime = fmod(localTime, per);
    }
    //上升沿
    if (tr > 0.0 && localTime < tr) {
        return v1 + (v2 - v1) * localTime / tr;
    }
    //高电平
    if (localTime < tr + pw) {
        return v2;
    }
    //下降沿
    double fallStart = tr + pw;
    if (tf > 0.0 && localTime < fallStart + tf) {
        return v2 + (v1 - v2) * (localTime - fallStart) / tf;
    }

    return v1;
}

double sinValueAt(const LinearInstance& e, double time) {
    vector<double> values = parseWaveformNumbers(e, "SIN");
    if (values.size() < 3) {
        throw runtime_error(e.name + " 的 SIN 至少需要 vo va freq");
    }
    double offset = values[0];
    double amplitude = values[1];
    double frequency = values[2];
    double delay = values.size() > 3 ? values[3] : 0.0;
    double damping = values.size() > 4 ? values[4] : 0.0;
    double phaseDegrees = values.size() > 5 ? values[5] : 0.0;
    constexpr double pi = 3.14159265358979323846;
    if (time < delay) return offset + amplitude * sin(phaseDegrees * pi / 180.0);
    double local = time - delay;
    return offset + amplitude * exp(-damping * local) *
        sin(2.0 * pi * frequency * local + phaseDegrees * pi / 180.0);
}

double pwlValueAt(const LinearInstance& e, double time) {
    vector<double> values = parseWaveformNumbers(e, "PWL");
    if (values.size() < 2 || values.size() % 2 != 0) {
        throw runtime_error(e.name + " 的 PWL 需要成对的 time value 参数");
    }
    if (time <= values[0]) return values[1];
    for (size_t i = 2; i < values.size(); i += 2) {
        double leftTime = values[i - 2];
        double leftValue = values[i - 1];
        double rightTime = values[i];
        double rightValue = values[i + 1];
        if (rightTime < leftTime) {
            throw runtime_error(e.name + " 的 PWL 时间必须非递减");
        }
        if (time <= rightTime) {
            if (rightTime == leftTime) return rightValue;
            return leftValue + (rightValue - leftValue) *
                (time - leftTime) / (rightTime - leftTime);
        }
    }
    return values.back();
}

string cleanToken(string token) {
    while (!token.empty() &&
           (token.front() == '(' || token.front() == ',')) {
        token.erase(token.begin());
    } //把前面的(,删除

    while (!token.empty() &&
           (token.back() == ')' || token.back() == ',')) {
        token.pop_back();
    }

    return token;
}

// 下面两个从参数里提取key和value的映射
bool splitParamToken(const string& token, string& key, string& value) {
    string cleaned = cleanToken(token);
    size_t equalPos = cleaned.find('=');
    if (equalPos == string::npos) {
        return false;
    }

    key = toUpperCopy(cleaned.substr(0, equalPos));
    value = cleaned.substr(equalPos + 1);
    return !key.empty() && !value.empty();
}

//给参数建立名字到值的对应（都为string）
map<string, string> collectNamedParams(const vector<string>& tokens, size_t first = 0) {
    map<string, string> params;
    for (size_t i = first; i < tokens.size(); i++) {
        string key;
        string value;
        if (splitParamToken(tokens[i], key, value)) {
            params[key] = value;
        }
    }
    return params;
}

// 在param找有没有这个key
bool hasParam(const map<string, string>& params, const string& key) {
    return params.find(key) != params.end();
}

// 从param里取出key对应的value，并解析成double
double paramValue(const map<string, string>& params, const string& key) {
    auto it = params.find(key);
    if (it == params.end()) {
        throw runtime_error("缺少参数: " + key);
    }
    return parseValue(it->second);
}

// 二极管level1model解析
void applyDiodeModelParams(device::DiodeModelParams& model,
                           const map<string, string>& params) {
    if (hasParam(params, "IS")) model.is = paramValue(params, "IS");
    if (hasParam(params, "N")) model.n = paramValue(params, "N");
    if (hasParam(params, "BV")) model.bv = paramValue(params, "BV");
    if (hasParam(params, "GMIN")) model.gmin = paramValue(params, "GMIN");
    if (hasParam(params, "CJO")) model.junctionCap = paramValue(params, "CJO");
    if (hasParam(params, "CJ")) model.junctionCap = paramValue(params, "CJ");
    if (hasParam(params, "VJ")) model.junctionPot = paramValue(params, "VJ");
    if (hasParam(params, "PB")) model.junctionPot = paramValue(params, "PB");
    if (hasParam(params, "M")) model.gradingCoeff = paramValue(params, "M");
    if (hasParam(params, "MJ")) model.gradingCoeff = paramValue(params, "MJ");
    if (hasParam(params, "FC")) model.depletionCapCoeff = paramValue(params, "FC");
    if (hasParam(params, "TT")) model.transitTime = paramValue(params, "TT");
}

// SFU homotopy examples use a simple Ebers-Moll BJT model with
// IS/AF/AR/N. Here N is the inverse thermal-voltage coefficient
// used directly in exp(N*Vbe), not the diode ideality factor.
void applyBjtModelParams(device::BjtModelParams& model,
                         const map<string, string>& params) {
    if (hasParam(params, "TYPE")) {
        string type = toUpperCopy(params.at("TYPE"));
        if (type == "PNP" || type == "P") model.type = -1;
        else if (type == "NPN" || type == "N") model.type = 1;
    }
    if (hasParam(params, "IS")) model.is = paramValue(params, "IS");
    if (hasParam(params, "AF")) model.af = paramValue(params, "AF");
    if (hasParam(params, "ALPHA_F")) model.af = paramValue(params, "ALPHA_F");
    if (hasParam(params, "AR")) model.ar = paramValue(params, "AR");
    if (hasParam(params, "ALPHA_R")) model.ar = paramValue(params, "ALPHA_R");
    if (hasParam(params, "N")) model.n = paramValue(params, "N");
    if (hasParam(params, "GMIN")) model.gmin = paramValue(params, "GMIN");
    if (hasParam(params, "CJE")) model.cje = paramValue(params, "CJE");
    if (hasParam(params, "CJC")) model.cjc = paramValue(params, "CJC");
    if (hasParam(params, "VJE")) model.vje = paramValue(params, "VJE");
    if (hasParam(params, "VJC")) model.vjc = paramValue(params, "VJC");
    if (hasParam(params, "MJE")) model.mje = paramValue(params, "MJE");
    if (hasParam(params, "MJC")) model.mjc = paramValue(params, "MJC");
    if (hasParam(params, "FC")) model.fc = paramValue(params, "FC");
    if (hasParam(params, "TF")) model.tf = paramValue(params, "TF");
    if (hasParam(params, "TR")) model.tr = paramValue(params, "TR");
}

// MOSFET level1model解析
void applyMosModelParams(device::Mos1ModelParams& model,
                         const map<string, string>& params) {
    if (hasParam(params, "TYPE")) {
        string type = toUpperCopy(params.at("TYPE"));
        if (type == "PMOS" || type == "P") model.type = -1;
        else if (type == "NMOS" || type == "N") model.type = 1;
    }
    if (hasParam(params, "KP")) model.kp = paramValue(params, "KP");
    if (hasParam(params, "VTO")) model.vto = paramValue(params, "VTO");
    if (hasParam(params, "VT0")) model.vto = paramValue(params, "VT0");
    if (hasParam(params, "LAMBDA")) model.lambda = paramValue(params, "LAMBDA");
    if (hasParam(params, "LAMB")) model.lambda = paramValue(params, "LAMB");
    if (hasParam(params, "GAMMA")) model.gamma = paramValue(params, "GAMMA");
    if (hasParam(params, "PHI")) model.phi = paramValue(params, "PHI");
    if (hasParam(params, "IS")) {
        double is = paramValue(params, "IS");
        model.sourceSatCur = is;
        model.drainSatCur = is;
    }
    if (hasParam(params, "JS")) {
        double js = paramValue(params, "JS");
        model.sourceSatCur = js;
        model.drainSatCur = js;
    }
    if (hasParam(params, "N")) model.n = paramValue(params, "N");
    if (hasParam(params, "GMIN")) model.gmin = paramValue(params, "GMIN");
    if (hasParam(params, "W")) model.width = paramValue(params, "W");
    if (hasParam(params, "L")) model.length = paramValue(params, "L");
    if (hasParam(params, "CBS")) model.sourceJunctionCap = paramValue(params, "CBS");
    if (hasParam(params, "CBD")) model.drainJunctionCap = paramValue(params, "CBD");
    if (hasParam(params, "CJ")) model.bulkJunctionCapDensity = paramValue(params, "CJ");
    if (hasParam(params, "CJSW")) model.sidewallJunctionCapDensity = paramValue(params, "CJSW");
    if (hasParam(params, "PB")) model.bulkJunctionPot = paramValue(params, "PB");
    if (hasParam(params, "VJ")) model.bulkJunctionPot = paramValue(params, "VJ");
    if (hasParam(params, "MJ")) model.bulkJunctionBotGradingCoeff = paramValue(params, "MJ");
    if (hasParam(params, "MJSW")) model.bulkJunctionSideGradingCoeff = paramValue(params, "MJSW");
    if (hasParam(params, "FC")) model.depletionCapCoeff = paramValue(params, "FC");
    if (hasParam(params, "CGSO")) model.gateSourceOverlapCapFactor = paramValue(params, "CGSO");
    if (hasParam(params, "CGDO")) model.gateDrainOverlapCapFactor = paramValue(params, "CGDO");
    if (hasParam(params, "CGBO")) model.gateBulkOverlapCapFactor = paramValue(params, "CGBO");
    if (hasParam(params, "COX")) model.oxideCapFactor = paramValue(params, "COX");
    if (hasParam(params, "TOX")) model.oxideThickness = paramValue(params, "TOX");
    if (hasParam(params, "RD")) model.drainResistance = paramValue(params, "RD");
    if (hasParam(params, "RS")) model.sourceResistance = paramValue(params, "RS");
    if (hasParam(params, "RSH")) model.sheetResistance = paramValue(params, "RSH");
}

// 下面三个主要处理元件大小的缩放（二极管面积，MOSFET宽度（实际工艺中一般长度固定））
// 具体到某个器件实例(Instance)上
double instanceArea(const Element& element, const map<string, string>& params) {
    if (hasParam(params, "AREA")) return paramValue(params, "AREA");
    if (!element.params.empty()) {
        string first = cleanToken(element.params.front());
        if (first.find('=') == string::npos && !first.empty()) return parseValue(first);
    }
    return 1.0;
}

void applyDiodeInstanceParams(device::DiodeModelParams& model,
                              const Element& diode) {
    map<string, string> params = collectNamedParams(diode.params);
    double area = instanceArea(diode, params);
    if (hasParam(params, "M")) area *= paramValue(params, "M");
    model.is *= area;
    model.junctionCap *= area;
}

void applyBjtInstanceParams(device::BjtModelParams& model,
                            const Element& bjt) {
    map<string, string> params = collectNamedParams(bjt.params);
    double area = instanceArea(bjt, params);
    if (hasParam(params, "M")) area *= paramValue(params, "M");
    model.is *= area;
    model.cje *= area;
    model.cjc *= area;
}

void applyMosInstanceParams(device::Mos1ModelParams& model,
                            const Element& mos) {
    map<string, string> params = collectNamedParams(mos.params);
    if (hasParam(params, "W")) model.width = paramValue(params, "W");
    if (hasParam(params, "L")) model.length = paramValue(params, "L");
    double multiplier = hasParam(params, "M") ? paramValue(params, "M") : 1.0;
    model.width *= multiplier;
    if (hasParam(params, "AD")) model.drainJunctionCap +=
        model.bulkJunctionCapDensity * paramValue(params, "AD");
    if (hasParam(params, "AS")) model.sourceJunctionCap +=
        model.bulkJunctionCapDensity * paramValue(params, "AS");
    if (hasParam(params, "PD")) model.drainSidewallCap +=
        model.sidewallJunctionCapDensity * paramValue(params, "PD");
    if (hasParam(params, "PS")) model.sourceSidewallCap +=
        model.sidewallJunctionCapDensity * paramValue(params, "PS");
    model.sourceJunctionCap *= multiplier;
    model.drainJunctionCap *= multiplier;
    model.sourceSidewallCap *= multiplier;
    model.drainSidewallCap *= multiplier;
    if (hasParam(params, "NRD")) model.drainSquares = paramValue(params, "NRD");
    if (hasParam(params, "NRS")) model.sourceSquares = paramValue(params, "NRS");
    model.drainResistance /= multiplier;
    model.sourceResistance /= multiplier;
    model.drainSquares /= multiplier;
    model.sourceSquares /= multiplier;
}

void applyMos2ModelParams(device::Mos2ModelParams& model,
                          const map<string, string>& params) {
    // MOS2 有自己完整的参数边界：即使和 MOS1 同名的参数含义相近，
    // 也在这里显式识别，绝不把 LEVEL=2 转交给 MOS1 的解析器。
    if (hasParam(params, "TYPE")) {
        string type = toUpperCopy(params.at("TYPE"));
        if (type == "PMOS" || type == "P") model.type = -1;
        else if (type == "NMOS" || type == "N") model.type = 1;
    }
    if (hasParam(params, "KP")) model.kp = paramValue(params, "KP");
    if (hasParam(params, "VTO")) model.vto = paramValue(params, "VTO");
    if (hasParam(params, "VT0")) model.vto = paramValue(params, "VT0");
    if (hasParam(params, "LAMBDA")) model.lambda = paramValue(params, "LAMBDA");
    if (hasParam(params, "LAMB")) model.lambda = paramValue(params, "LAMB");
    if (hasParam(params, "GAMMA")) model.gamma = paramValue(params, "GAMMA");
    if (hasParam(params, "PHI")) model.phi = paramValue(params, "PHI");
    if (hasParam(params, "IS")) {
        double is = paramValue(params, "IS");
        model.sourceSatCur = is;
        model.drainSatCur = is;
    }
    if (hasParam(params, "JS")) {
        double js = paramValue(params, "JS");
        model.sourceSatCur = js;
        model.drainSatCur = js;
    }
    if (hasParam(params, "N")) model.n = paramValue(params, "N");
    if (hasParam(params, "GMIN")) model.gmin = paramValue(params, "GMIN");
    if (hasParam(params, "W")) model.width = paramValue(params, "W");
    if (hasParam(params, "L")) model.length = paramValue(params, "L");
    if (hasParam(params, "CBS")) model.sourceJunctionCap = paramValue(params, "CBS");
    if (hasParam(params, "CBD")) model.drainJunctionCap = paramValue(params, "CBD");
    if (hasParam(params, "CJ")) model.bulkJunctionCapDensity = paramValue(params, "CJ");
    if (hasParam(params, "CJSW")) model.sidewallJunctionCapDensity = paramValue(params, "CJSW");
    if (hasParam(params, "PB")) model.bulkJunctionPot = paramValue(params, "PB");
    if (hasParam(params, "VJ")) model.bulkJunctionPot = paramValue(params, "VJ");
    if (hasParam(params, "MJ")) model.bulkJunctionBotGradingCoeff = paramValue(params, "MJ");
    if (hasParam(params, "MJSW")) model.bulkJunctionSideGradingCoeff = paramValue(params, "MJSW");
    if (hasParam(params, "FC")) model.depletionCapCoeff = paramValue(params, "FC");
    if (hasParam(params, "CGSO")) model.gateSourceOverlapCapFactor = paramValue(params, "CGSO");
    if (hasParam(params, "CGDO")) model.gateDrainOverlapCapFactor = paramValue(params, "CGDO");
    if (hasParam(params, "CGBO")) model.gateBulkOverlapCapFactor = paramValue(params, "CGBO");
    if (hasParam(params, "COX")) model.oxideCapFactor = paramValue(params, "COX");
    if (hasParam(params, "TOX")) model.oxideThickness = paramValue(params, "TOX");
    model.transconductanceGiven = hasParam(params, "KP");
    if (hasParam(params, "RD")) model.drainResistance = paramValue(params, "RD");
    if (hasParam(params, "RS")) model.sourceResistance = paramValue(params, "RS");
    if (hasParam(params, "RSH")) model.sheetResistance = paramValue(params, "RSH");
    if (hasParam(params, "LD")) model.lateralDiffusion = paramValue(params, "LD");
    if (hasParam(params, "U0")) model.surfaceMobility = paramValue(params, "U0");
    if (hasParam(params, "NSUB")) model.substrateDoping = paramValue(params, "NSUB");
    if (hasParam(params, "NSS")) model.surfaceStateDensity = paramValue(params, "NSS");
    if (hasParam(params, "NFS")) model.fastSurfaceStateDensity = paramValue(params, "NFS");
    if (hasParam(params, "DELTA")) model.narrowFactor = paramValue(params, "DELTA");
    if (hasParam(params, "UEXP")) model.criticalFieldExponent = paramValue(params, "UEXP");
    if (hasParam(params, "UCRIT")) model.criticalField = paramValue(params, "UCRIT");
    if (hasParam(params, "VMAX")) model.maxDriftVelocity = paramValue(params, "VMAX");
    if (hasParam(params, "XJ")) model.junctionDepth = paramValue(params, "XJ");
    if (hasParam(params, "NEFF")) model.channelCharge = paramValue(params, "NEFF");
}

void applyMos2InstanceParams(device::Mos2ModelParams& model,
                             const Element& mos) {
    // MOS2 实例缩放同样独立完成；不要先缩放 MOS1 再修补一次。
    map<string, string> params = collectNamedParams(mos.params);
    double multiplier = hasParam(params, "M") ? paramValue(params, "M") : 1.0;
    if (hasParam(params, "W")) model.width = paramValue(params, "W");
    if (hasParam(params, "L")) model.length = paramValue(params, "L");
    model.width *= multiplier;
    if (hasParam(params, "AD")) model.drainJunctionCap +=
        model.bulkJunctionCapDensity * paramValue(params, "AD");
    if (hasParam(params, "AS")) model.sourceJunctionCap +=
        model.bulkJunctionCapDensity * paramValue(params, "AS");
    if (hasParam(params, "PD")) model.drainSidewallCap +=
        model.sidewallJunctionCapDensity * paramValue(params, "PD");
    if (hasParam(params, "PS")) model.sourceSidewallCap +=
        model.sidewallJunctionCapDensity * paramValue(params, "PS");
    model.sourceJunctionCap *= multiplier;
    model.drainJunctionCap *= multiplier;
    model.sourceSidewallCap *= multiplier;
    model.drainSidewallCap *= multiplier;
    if (hasParam(params, "NRD")) model.drainSquares = paramValue(params, "NRD");
    if (hasParam(params, "NRS")) model.sourceSquares = paramValue(params, "NRS");
    model.drainResistance /= multiplier;
    model.sourceResistance /= multiplier;
    model.drainSquares /= multiplier;
    model.sourceSquares /= multiplier;
}

void parseModelDirective(const Element& e, NonlinearModelLibrary& library) {
    //至少两个参数：模型名和模型类型
    if (e.params.size() < 2) {
        throw runtime_error(".MODEL 语句缺少模型名或模型类型: " + e.rawLine);
    }
    string modelName = toUpperCopy(cleanToken(e.params[0]));
    string joined;
    for (size_t i = 1; i < e.params.size(); ++i) {
        if (!joined.empty()) joined += " ";
        joined += e.params[i];
    }
    for (char& character : joined) {
        if (character == '(' || character == ')' || character == ',') character = ' ';
    }
    vector<string> modelTokens;
    string token;
    stringstream stream(joined);
    while (stream >> token) modelTokens.push_back(token);
    if (modelTokens.empty()) {
        throw runtime_error(".MODEL 语句缺少模型类型: " + e.rawLine);
    }
    string modelType = toUpperCopy(cleanToken(modelTokens[0]));
    map<string, string> params = collectNamedParams(modelTokens, 1);
    if (modelType == "D" || modelType == "DIODE") {
        device::DiodeModelParams model;
        applyDiodeModelParams(model, params);
        library.diodeModels[modelName] = model;
    } else if (modelType == "NPN" || modelType == "PNP" || modelType == "BJT") {
        device::BjtModelParams model;
        model.type = modelType == "PNP" ? -1 : 1;
        applyBjtModelParams(model, params);
        library.bjtModels[modelName] = model;
    } else if (modelType == "MOS2" ||
               ((modelType == "NMOS" || modelType == "PMOS" ||
                 modelType == "MOS") && hasParam(params, "LEVEL") &&
                paramValue(params, "LEVEL") == 2.0)) {
        device::Mos2ModelParams model;
        model.type = modelType == "PMOS" ? -1 : 1;
        applyMos2ModelParams(model, params);
        library.mos2Models[modelName] = model;
    } else if (modelType == "NMOS" || modelType == "PMOS" ||
               modelType == "MOS" || modelType == "MOS1") {
        device::Mos1ModelParams model;
        model.type = modelType == "PMOS" ? -1 : 1;
        applyMosModelParams(model, params);
        library.mos1Models[modelName] = model;
    }
}

TransientAnalysisArguments parseTransientDirective(const Element& e) {
    //.TRAN后面都默认是参数，至少需要两个参数step和stop
    if (e.params.size() < 2) {
        throw runtime_error(".TRAN 需要至少两个参数: step stop");
    }
    TransientAnalysisArguments options;
    options.step = parseValue(e.params[0]);
    options.stop = parseValue(e.params[1]);
    if (e.params.size() > 2) {
        string maybeStart = toUpperCopy(e.params[2]);
        if (maybeStart != "UIC") options.start = parseValue(e.params[2]);
    }
    for (const string& param : e.params) {
        if (toUpperCopy(param) == "UIC") options.useInitialConditions = true;
    }
    return options;
}

DcSweepArguments parseDcSweepDirective(const Element& e) {
    if (e.params.size() != 4) {
        throw runtime_error(".DC 目前需要 source start stop step: " + e.rawLine);
    }
    DcSweepArguments sweep;
    sweep.sourceName = toUpperCopy(e.params[0]);
    sweep.start = parseValue(e.params[1]);
    sweep.stop = parseValue(e.params[2]);
    sweep.step = parseValue(e.params[3]);
    if (sweep.step == 0.0 || (sweep.stop - sweep.start) * sweep.step < 0.0) {
        throw runtime_error(".DC 的步长方向必须从 start 指向 stop");
    }
    return sweep;
}

map<string, string> parseOptionTokens(const Element& e) {
    map<string, string> options;
    for (const string& token : e.params) {
        size_t equal = token.find('=');
        if (equal == string::npos) options[toUpperCopy(token)] = "";
        else options[toUpperCopy(token.substr(0, equal))] = token.substr(equal + 1);
    }
    return options;
}

PseudoTransientArguments parsePseudoTransientDirective(const Element& e) {
    PseudoTransientArguments result;
    for (const string& token : e.params) {
        size_t equal = token.find('=');
        if (equal == string::npos) {
            throw runtime_error(".PSTRAN 参数需要 name=value: " + e.rawLine);
        }
        result.parameters[toUpperCopy(token.substr(0, equal))] =
            parseValue(token.substr(equal + 1));
    }
    return result;
}

PrintRequest parsePrintDirective(const Element& e) {
    if (e.params.empty()) throw runtime_error(".PRINT 缺少分析类型: " + e.rawLine);
    PrintRequest request;
    request.analysis = toUpperCopy(e.params.front());
    for (size_t i = 1; i < e.params.size(); ++i) {
        request.expressions.push_back(toUpperCopy(e.params[i]));
    }
    return request;
}

void appendInitialAssignments(const Element& e,
                              vector<TransientInitialAssignment>& assignments) {
    for (const string& param : e.params) {
        string normalized = toUpperCopy(param);
        size_t open = normalized.find('(');
        size_t close = normalized.find(')', open == string::npos ? 0 : open + 1);
        size_t equals = normalized.find('=', close == string::npos ? 0 : close + 1);
        if (open != 1 || close == string::npos || equals == string::npos) {
            throw runtime_error(".IC 暂只支持 V(node)=value 或 I(branch)=value: " + param);
        }
        char kindChar = normalized[0];
        if (kindChar != 'V' && kindChar != 'I') {
            throw runtime_error(".IC 暂只支持 V(...) 或 I(...): " + param);
        }
        TransientInitialAssignment assignment;
        assignment.kind = kindChar == 'V' ? TransientInitialAssignment::Kind::NodeVoltage
                                           : TransientInitialAssignment::Kind::BranchCurrent;
        // 这里名字用的是括号里的，也就是节点本身或者电流本身
        assignment.name = param.substr(open + 1, close - open - 1);
        assignment.value = parseValue(param.substr(equals + 1));
        assignments.push_back(assignment);
    }
}

device::DiodeModelParams diodeParamsForInstance(const Element& diode,
                                                const NonlinearModelLibrary& models) {
    
    //返回map中的一项
    auto it = models.diodeModels.find(toUpperCopy(diode.modelName));
    if (it == models.diodeModels.end()) {
        throw runtime_error(diode.name + " 引用了未定义的二极管模型: " + diode.modelName);
    }
    device::DiodeModelParams params = it->second;
    applyDiodeInstanceParams(params, diode);
    return params;
}

device::BjtModelParams bjtParamsForInstance(const Element& bjt,
                                            const NonlinearModelLibrary& models) {
    auto it = models.bjtModels.find(toUpperCopy(bjt.modelName));
    if (it == models.bjtModels.end()) {
        throw runtime_error(bjt.name + " 引用了未定义的 BJT 模型: " + bjt.modelName);
    }
    device::BjtModelParams params = it->second;
    applyBjtInstanceParams(params, bjt);
    return params;
}

device::Mos1ModelParams mos1ParamsForInstance(const Element& mos,
                                              const NonlinearModelLibrary& models) {
    auto it = models.mos1Models.find(toUpperCopy(mos.modelName));
    if (it == models.mos1Models.end()) {
        throw runtime_error(mos.name + " 引用了未定义的 MOS1 模型: " + mos.modelName);
    }
    device::Mos1ModelParams params = it->second;
    applyMosInstanceParams(params, mos);
    return params;
}

device::Mos2ModelParams mos2ParamsForInstance(const Element& mos,
                                              const NonlinearModelLibrary& models) {
    auto it = models.mos2Models.find(toUpperCopy(mos.modelName));
    if (it == models.mos2Models.end()) {
        throw runtime_error(mos.name + " 引用了未定义的 MOS2 模型: " + mos.modelName);
    }
    device::Mos2ModelParams params = it->second;
    applyMos2InstanceParams(params, mos);
    return params;
}

void validateLinearInstance(const Element& element) {
    size_t requiredNodes = 0;
    switch (element.type) {
        case 'R': case 'C': case 'L': case 'V': case 'I':
        case 'F': case 'H':
            requiredNodes = 2;
            break;
        case 'E': case 'G':
            requiredNodes = 4;
            break;
        default:
            return;
    }
    if (element.nodes.size() < requiredNodes) {
        throw runtime_error(element.name + " 缺少节点");
    }
    if ((element.type == 'F' || element.type == 'H') &&
        element.controlName.empty()) {
        throw runtime_error(element.name + " 缺少控制支路名");
    }
}

} // namespace

DirectiveArguments dispatchDirectives(const list<Element>& circuit) {
    DirectiveArguments result;
    for (const Element& e : circuit) {
        if (e.type != '.') continue;
        if (e.name == ".MODEL") {
            parseModelDirective(e, result.models);
        } else if (e.name == ".TRAN") {
            //网表里最多一条tran
            if (result.transient.has_value()) throw runtime_error("只支持一条 .TRAN");
            result.transient = parseTransientDirective(e);
        } else if (e.name == ".DC") {
            if (result.dcSweep.has_value()) throw runtime_error("只支持一条 .DC");
            result.dcSweep = parseDcSweepDirective(e);
        } else if (e.name == ".PSTRAN") {
            if (result.pseudoTransient.has_value()) throw runtime_error("只支持一条 .PSTRAN");
            result.pseudoTransient = parsePseudoTransientDirective(e);
        } else if (e.name == ".OP") {
            result.operatingPoint = true;
        } else if (e.name == ".TEMP") {
            if (e.params.size() != 1) throw runtime_error(".TEMP 需要一个摄氏温度");
            result.temperatureCelsius = parseValue(e.params.front());
        } else if (e.name == ".OPTION" || e.name == ".OPTIONS") {
            map<string, string> options = parseOptionTokens(e);
            for (const auto& option : options) result.options[option.first] = option.second;
        } else if (e.name == ".PRINT") {
            result.printRequests.push_back(parsePrintDirective(e));
        } else if (e.name == ".WIDTH") {
            // 旧 SPICE 的输出行宽设置，不影响方程；作为已识别命令消费。
        } else if (e.name == ".IC") {
            appendInitialAssignments(e, result.initialAssignments);
        } else if (e.name == ".PROBE") {
            for (const string& param : e.params) result.probes.push_back(toUpperCopy(param));
        } else {
            //除了.MODEL .TRAN .IC .PROBE 这几个以外的
            result.unhandled.push_back(e);
        }
    }
    return result;
}

InstanceArguments bindInstanceArguments(const list<Element>& circuit,
                                        const NonlinearModelLibrary& models) {
    InstanceArguments result;
    for (const Element& e : circuit) {
        if (e.type == 'R' || e.type == 'C' || e.type == 'L' ||
            e.type == 'V' || e.type == 'I' || e.type == 'E' ||
            e.type == 'F' || e.type == 'G' || e.type == 'H') {
            validateLinearInstance(e);
            result.linear.push_back({e.name, e.type, e.nodes, e.controlName,
                                     e.valueText, e.value, e.params});
        } else if (e.type == 'D') {
            if (e.nodes.size() < 2) throw runtime_error(e.name + " 缺少二极管节点");
            result.diodes.push_back({e.name, e.nodes[0], e.nodes[1],
                                     diodeParamsForInstance(e, models)});
        } else if (e.type == 'Q') {
            if (e.nodes.size() < 3) throw runtime_error(e.name + " 缺少 BJT 节点");
            result.bjts.push_back({e.name, e.nodes[0], e.nodes[1], e.nodes[2],
                                   bjtParamsForInstance(e, models)});
        } else if (e.type == 'M') {
            if (e.nodes.size() < 4) throw runtime_error(e.name + " 缺少 MOS 节点");
            string modelName = toUpperCopy(e.modelName);
            if (models.mos2Models.find(modelName) != models.mos2Models.end()) {
                device::Mos2ModelParams params = mos2ParamsForInstance(e, models);
                string drainPrime = device::mos2DrainSeriesResistance(params) > 0.0
                                       ? "@" + e.name + ":DPRIME" : e.nodes[0];
                string sourcePrime = device::mos2SourceSeriesResistance(params) > 0.0
                                        ? "@" + e.name + ":SPRIME" : e.nodes[2];
                result.mos2.push_back({e.name, e.nodes[0], e.nodes[1], e.nodes[2],
                                       e.nodes[3], drainPrime, sourcePrime,
                                       params});
            } else {
                device::Mos1ModelParams params = mos1ParamsForInstance(e, models);
                string drainPrime = device::mos1DrainSeriesResistance(params) > 0.0
                                       ? "@" + e.name + ":DPRIME" : e.nodes[0];
                string sourcePrime = device::mos1SourceSeriesResistance(params) > 0.0
                                        ? "@" + e.name + ":SPRIME" : e.nodes[2];
                result.mos1.push_back({e.name, e.nodes[0], e.nodes[1], e.nodes[2],
                                       e.nodes[3], drainPrime, sourcePrime, params});
            }
        }
    }
    return result;
}

ParsedArguments parseArguments(const list<Element>& circuit) {
    ParsedArguments result;
    result.directives = dispatchDirectives(circuit);
    result.instances = bindInstanceArguments(circuit, result.directives.models);
    return result;
}

// 元器件有没有初始条件（IC）
bool findInitialCondition(const LinearInstance& e, double& value) {
    // 遍历所有token，只要某一个 param token 是以 IC= 开头就行
    for (const string& param : e.params) {
        string normalized = toUpperCopy(param);
        if (startsWith(normalized, "IC=")) {
            value = parseValue(param.substr(3));
            return true;
        }
    }
    return false;
}

// 计算独立瞬态源在time时刻的值
double transientSourceValue(const LinearInstance& e, double time) {
    string value = toUpperCopy(e.valueText);
    if (startsWith(value, "PULSE")) {
        return pulseValueAt(e, time);
    }
    if (startsWith(value, "SIN")) return sinValueAt(e, time);
    if (startsWith(value, "PWL")) return pwlValueAt(e, time);
    return e.value;
}

double nextTransientSourceBreakpoint(const vector<LinearInstance>& sources,
                                     double time,
                                     double stop) {
    double next = stop;
    // 候选断点必须“明确地在当前时间之后”，不能只是因为浮点误差而比 time 大一点点
    double scale = max({fabs(time), fabs(stop), 1e-30});
    double strictTolerance = 64.0 * numeric_limits<double>::epsilon() * scale;

    auto consider = [&](double breakpoint) {
        if (isfinite(breakpoint) &&
            breakpoint > time + strictTolerance && breakpoint < next) {
            next = breakpoint;
        }
    };

    for (const LinearInstance& source : sources) {
        if (source.type != 'V' && source.type != 'I') continue;
        string waveform = toUpperCopy(source.valueText);
        if (startsWith(waveform, "PWL")) {
            vector<double> values = parseWaveformNumbers(source, "PWL");
            for (size_t i = 0; i + 1 < values.size(); i += 2) consider(values[i]);
            continue;
        }
        if (startsWith(waveform, "SIN")) {
            vector<double> values = parseWaveformNumbers(source, "SIN");
            if (values.size() > 3) consider(values[3]);
            continue;
        }
        if (!startsWith(waveform, "PULSE")) continue;
        vector<double> values = parseWaveformNumbers(source, "PULSE");
        if (values.size() < 2) continue;
        double td = values.size() > 2 ? values[2] : 0.0;
        double tr = values.size() > 3 ? values[3] : 0.0;
        double tf = values.size() > 4 ? values[4] : 0.0;
        double pw = values.size() > 5 ? values[5] : numeric_limits<double>::infinity();
        double per = values.size() > 6 ? values[6] : numeric_limits<double>::infinity();
        // 计算一个周期内所有可能的断点时间
        double offsets[4] = {0.0, tr, tr + pw, tr + pw + tf};
        if (isfinite(per) && per > 0.0) {
            double cycle = 0.0;
            if (time >= td) {
                //计算当前时间是第几个周期
                cycle = floor((time - td) / per);
            }
            // 考虑当前周期和下一个周期的断点
            for (int cycleOffset = 0; cycleOffset <= 1; cycleOffset++) {
                double base = td + (cycle + cycleOffset) * per;
                for (double offset : offsets) {
                    consider(base + offset);
                }
            }
        } else {
            //如果是非周期的pulse，就只考虑第一次脉冲的断点
            for (double offset : offsets) {
                consider(td + offset);
            }
        }
    }

    return next;
}
