#include "nonlinear_parse.h"

#include <cctype>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace std;


// 这里主要是处理非线性元件的模型参数解析，主要包括二极管和MOSFET的模型参数。
namespace {

string cleanToken(string token) {
    while (!token.empty() &&
           (token.front() == '(' || token.front() == ',')) {
        token.erase(token.begin());
    }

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

map<string, string> collectNamedParams(const vector<string>& tokens, size_t first) {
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
void applyDiodeParams(device::DiodeModelParams& model,
                      const map<string, string>& params) {
    if (hasParam(params, "IS")) {
        model.is = paramValue(params, "IS");
    }
    if (hasParam(params, "N")) {
        model.n = paramValue(params, "N");
    }
    if (hasParam(params, "BV")) {
        model.bv = paramValue(params, "BV");
    }
    if (hasParam(params, "GMIN")) {
        model.gmin = paramValue(params, "GMIN");
    }
    if (hasParam(params, "CJO")) {
        model.junctionCap = paramValue(params, "CJO");
    }
    if (hasParam(params, "CJ")) {
        model.junctionCap = paramValue(params, "CJ");
    }
    if (hasParam(params, "VJ")) {
        model.junctionPot = paramValue(params, "VJ");
    }
    if (hasParam(params, "PB")) {
        model.junctionPot = paramValue(params, "PB");
    }
    if (hasParam(params, "M")) {
        model.gradingCoeff = paramValue(params, "M");
    }
    if (hasParam(params, "MJ")) {
        model.gradingCoeff = paramValue(params, "MJ");
    }
    if (hasParam(params, "FC")) {
        model.depletionCapCoeff = paramValue(params, "FC");
    }
    if (hasParam(params, "TT")) {
        model.transitTime = paramValue(params, "TT");
    }
}

// SFU homotopy examples use a simple Ebers-Moll BJT model with
// IS/AF/AR/N. Here N is the inverse thermal-voltage coefficient
// used directly in exp(N*Vbe), not the diode ideality factor.
void applyBjtParams(device::BjtModelParams& model,
                    const map<string, string>& params) {
    if (hasParam(params, "TYPE")) {
        string type = toUpperCopy(params.at("TYPE"));
        if (type == "PNP" || type == "P") {
            model.type = -1;
        } else if (type == "NPN" || type == "N") {
            model.type = 1;
        }
    }
    if (hasParam(params, "IS")) {
        model.is = paramValue(params, "IS");
    }
    if (hasParam(params, "AF")) {
        model.af = paramValue(params, "AF");
    }
    if (hasParam(params, "ALPHA_F")) {
        model.af = paramValue(params, "ALPHA_F");
    }
    if (hasParam(params, "AR")) {
        model.ar = paramValue(params, "AR");
    }
    if (hasParam(params, "ALPHA_R")) {
        model.ar = paramValue(params, "ALPHA_R");
    }
    if (hasParam(params, "N")) {
        model.n = paramValue(params, "N");
    }
    if (hasParam(params, "GMIN")) {
        model.gmin = paramValue(params, "GMIN");
    }
    if (hasParam(params, "CJE")) {
        model.cje = paramValue(params, "CJE");
    }
    if (hasParam(params, "CJC")) {
        model.cjc = paramValue(params, "CJC");
    }
    if (hasParam(params, "VJE")) {
        model.vje = paramValue(params, "VJE");
    }
    if (hasParam(params, "VJC")) {
        model.vjc = paramValue(params, "VJC");
    }
    if (hasParam(params, "MJE")) {
        model.mje = paramValue(params, "MJE");
    }
    if (hasParam(params, "MJC")) {
        model.mjc = paramValue(params, "MJC");
    }
    if (hasParam(params, "FC")) {
        model.fc = paramValue(params, "FC");
    }
    if (hasParam(params, "TF")) {
        model.tf = paramValue(params, "TF");
    }
    if (hasParam(params, "TR")) {
        model.tr = paramValue(params, "TR");
    }
}

// MOSFET level1model解析
void applyMosParams(device::Mos1ModelParams& model,
                    const map<string, string>& params) {
    if (hasParam(params, "TYPE")) {
        string type = toUpperCopy(params.at("TYPE"));
        if (type == "PMOS" || type == "P") {
            model.type = -1;
        } else if (type == "NMOS" || type == "N") {
            model.type = 1;
        }
    }
    if (hasParam(params, "KP")) {
        model.kp = paramValue(params, "KP");
    }
    if (hasParam(params, "VTO")) {
        model.vto = paramValue(params, "VTO");
    }
    if (hasParam(params, "VT0")) {
        model.vto = paramValue(params, "VT0");
    }
    if (hasParam(params, "LAMBDA")) {
        model.lambda = paramValue(params, "LAMBDA");
    }
    if (hasParam(params, "LAMB")) {
        model.lambda = paramValue(params, "LAMB");
    }
    if (hasParam(params, "GAMMA")) {
        model.gamma = paramValue(params, "GAMMA");
    }
    if (hasParam(params, "PHI")) {
        model.phi = paramValue(params, "PHI");
    }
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
    if (hasParam(params, "N")) {
        model.n = paramValue(params, "N");
    }
    if (hasParam(params, "GMIN")) {
        model.gmin = paramValue(params, "GMIN");
    }
    if (hasParam(params, "W")) {
        model.width = paramValue(params, "W");
    }
    if (hasParam(params, "L")) {
        model.length = paramValue(params, "L");
    }
    if (hasParam(params, "CBS")) {
        model.sourceJunctionCap = paramValue(params, "CBS");
    }
    if (hasParam(params, "CBD")) {
        model.drainJunctionCap = paramValue(params, "CBD");
    }
    if (hasParam(params, "CJ")) {
        model.bulkJunctionCapDensity = paramValue(params, "CJ");
    }
    if (hasParam(params, "CJSW")) {
        model.sidewallJunctionCapDensity = paramValue(params, "CJSW");
    }
    if (hasParam(params, "PB")) {
        model.bulkJunctionPot = paramValue(params, "PB");
    }
    if (hasParam(params, "VJ")) {
        model.bulkJunctionPot = paramValue(params, "VJ");
    }
    if (hasParam(params, "MJ")) {
        model.bulkJunctionBotGradingCoeff = paramValue(params, "MJ");
    }
    if (hasParam(params, "MJSW")) {
        model.bulkJunctionSideGradingCoeff = paramValue(params, "MJSW");
    }
    if (hasParam(params, "FC")) {
        model.depletionCapCoeff = paramValue(params, "FC");
    }
    if (hasParam(params, "CGSO")) {
        model.gateSourceOverlapCapFactor = paramValue(params, "CGSO");
    }
    if (hasParam(params, "CGDO")) {
        model.gateDrainOverlapCapFactor = paramValue(params, "CGDO");
    }
    if (hasParam(params, "CGBO")) {
        model.gateBulkOverlapCapFactor = paramValue(params, "CGBO");
    }
    if (hasParam(params, "COX")) {
        model.oxideCapFactor = paramValue(params, "COX");
    }
    if (hasParam(params, "TOX")) {
        model.oxideThickness = paramValue(params, "TOX");
    }
}

// 下面两个主要处理元件大小的缩放（二极管面积，MOSFET宽度（实际工艺中一般长度固定））
void applyDiodeInstanceParams(device::DiodeModelParams& model,
                              const Element& diode) {
    map<string, string> params = collectNamedParams(diode.params, 0);
    applyDiodeParams(model, params);

    double area = 1.0;
    if (hasParam(params, "AREA")) {
        area = paramValue(params, "AREA");
    } else if (!diode.params.empty()) {
        string first = cleanToken(diode.params.front());
        if (first.find('=') == string::npos && !first.empty()) {
            area = parseValue(first);
        }
    }
    if (hasParam(params, "M")) {
        area *= paramValue(params, "M");
    }
    model.is *= area;
    model.junctionCap *= area;
}

void applyBjtInstanceParams(device::BjtModelParams& model,
                            const Element& bjt) {
    map<string, string> params = collectNamedParams(bjt.params, 0);
    applyBjtParams(model, params);

    double area = 1.0;
    if (hasParam(params, "AREA")) {
        area = paramValue(params, "AREA");
    } else if (!bjt.params.empty()) {
        string first = cleanToken(bjt.params.front());
        if (first.find('=') == string::npos && !first.empty()) {
            area = parseValue(first);
        }
    }
    if (hasParam(params, "M")) {
        area *= paramValue(params, "M");
    }
    model.is *= area;
    model.cje *= area;
    model.cjc *= area;
}

void applyMosInstanceParams(device::Mos1ModelParams& model,
                            const Element& mos) {
    map<string, string> params = collectNamedParams(mos.params, 0);
    applyMosParams(model, params);

    double multiplier = hasParam(params, "M") ? paramValue(params, "M") : 1.0;
    if (hasParam(params, "M")) {
        model.width *= multiplier;
    }

    if (hasParam(params, "AD")) {
        model.drainJunctionCap +=
            model.bulkJunctionCapDensity * paramValue(params, "AD");
    }
    if (hasParam(params, "AS")) {
        model.sourceJunctionCap +=
            model.bulkJunctionCapDensity * paramValue(params, "AS");
    }
    if (hasParam(params, "PD")) {
        model.drainSidewallCap +=
            model.sidewallJunctionCapDensity * paramValue(params, "PD");
    }
    if (hasParam(params, "PS")) {
        model.sourceSidewallCap +=
            model.sidewallJunctionCapDensity * paramValue(params, "PS");
    }

    model.sourceJunctionCap *= multiplier;
    model.drainJunctionCap *= multiplier;
    model.sourceSidewallCap *= multiplier;
    model.drainSidewallCap *= multiplier;
}

} // namespace

//专门拿出.MODEL的模型参数，建立一个模型库，方便后续查找
NonlinearModelLibrary buildNonlinearModelLibrary(const list<Element>& circuit) {
    NonlinearModelLibrary library;

    for (const Element& e : circuit) {
        if (e.type != '.' || e.name != ".MODEL") {
            continue;
        }
        //至少两个参数：模型名和模型类型
        if (e.params.size() < 2) {
            throw runtime_error(".MODEL 语句缺少模型名或模型类型: " + e.rawLine);
        }

        string modelName = toUpperCopy(cleanToken(e.params[0]));
        string modelType = toUpperCopy(cleanToken(e.params[1]));
        map<string, string> params = collectNamedParams(e.params, 2);

        if (modelType == "D" || modelType == "DIODE") {
            //建立起二极管模型参数
            device::DiodeModelParams model;
            applyDiodeParams(model, params);
            library.diodeModels[modelName] = model;
        } else if (modelType == "NPN" || modelType == "PNP" ||
                   modelType == "BJT") {
            // 建立简单 Ebers-Moll BJT 模型参数。
            device::BjtModelParams model;
            if (modelType == "PNP") {
                model.type = -1;
            } else {
                model.type = 1;
            }
            applyBjtParams(model, params);
            library.bjtModels[modelName] = model;
        } else if (modelType == "NMOS" || modelType == "PMOS" ||
                   modelType == "MOS" || modelType == "MOS1") {
            //建立起MOSFET模型参数
            device::Mos1ModelParams model;
            if (modelType == "PMOS") {
                model.type = -1;
            } else {
                model.type = 1;
            }
            applyMosParams(model, params);
            library.mos1Models[modelName] = model;
        }
    }

    return library;
}

//根据具体实例将模型的参数应用到实例上，得到最终的参数
device::DiodeModelParams diodeParamsForInstance(const Element& diode,
                                                const NonlinearModelLibrary& models) {
    string modelName = toUpperCopy(diode.modelName);
    //去找模型库里面对应模型名的具体映射
    auto it = models.diodeModels.find(modelName);
    if (it == models.diodeModels.end()) {
        throw runtime_error(diode.name + " 引用了未定义的二极管模型: " + diode.modelName);
    }

    //把这个映射中的参数拿出来
    device::DiodeModelParams params = it->second;
    //考虑实例的缩放，例如面积和倍数因子，并将其应用到原来的模型参数上，得到最终的实例参数
    applyDiodeInstanceParams(params, diode);
    return params;
}

device::BjtModelParams bjtParamsForInstance(const Element& bjt,
                                            const NonlinearModelLibrary& models) {
    string modelName = toUpperCopy(bjt.modelName);
    auto it = models.bjtModels.find(modelName);
    if (it == models.bjtModels.end()) {
        throw runtime_error(bjt.name + " 引用了未定义的 BJT 模型: " + bjt.modelName);
    }

    device::BjtModelParams params = it->second;
    applyBjtInstanceParams(params, bjt);
    return params;
}

device::Mos1ModelParams mos1ParamsForInstance(const Element& mos,
                                              const NonlinearModelLibrary& models) {
    string modelName = toUpperCopy(mos.modelName);
    auto it = models.mos1Models.find(modelName);
    if (it == models.mos1Models.end()) {
        throw runtime_error(mos.name + " 引用了未定义的 MOS1 模型: " + mos.modelName);
    }

    device::Mos1ModelParams params = it->second;
    applyMosInstanceParams(params, mos);
    return params;
}
