#include "nonlinear_parse.h"

#include <cctype>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace std;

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

bool hasParam(const map<string, string>& params, const string& key) {
    return params.find(key) != params.end();
}

double paramValue(const map<string, string>& params, const string& key) {
    auto it = params.find(key);
    if (it == params.end()) {
        throw runtime_error("缺少参数: " + key);
    }
    return parseValue(it->second);
}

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
}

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
}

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
}

void applyMosInstanceParams(device::Mos1ModelParams& model,
                            const Element& mos) {
    map<string, string> params = collectNamedParams(mos.params, 0);
    applyMosParams(model, params);

    if (hasParam(params, "M")) {
        model.width *= paramValue(params, "M");
    }
}

} // namespace

NonlinearModelLibrary buildNonlinearModelLibrary(const list<Element>& circuit) {
    NonlinearModelLibrary library;

    for (const Element& e : circuit) {
        if (e.type != '.' || e.name != ".MODEL") {
            continue;
        }
        if (e.params.size() < 2) {
            throw runtime_error(".MODEL 语句缺少模型名或模型类型: " + e.rawLine);
        }

        string modelName = toUpperCopy(cleanToken(e.params[0]));
        string modelType = toUpperCopy(cleanToken(e.params[1]));
        map<string, string> params = collectNamedParams(e.params, 2);

        if (modelType == "D" || modelType == "DIODE") {
            device::DiodeModelParams model;
            applyDiodeParams(model, params);
            library.diodeModels[modelName] = model;
        } else if (modelType == "NMOS" || modelType == "PMOS" ||
                   modelType == "MOS" || modelType == "MOS1") {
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

device::DiodeModelParams diodeParamsForInstance(const Element& diode,
                                                const NonlinearModelLibrary& models) {
    string modelName = toUpperCopy(diode.modelName);
    auto it = models.diodeModels.find(modelName);
    if (it == models.diodeModels.end()) {
        throw runtime_error(diode.name + " 引用了未定义的二极管模型: " + diode.modelName);
    }

    device::DiodeModelParams params = it->second;
    applyDiodeInstanceParams(params, diode);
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
