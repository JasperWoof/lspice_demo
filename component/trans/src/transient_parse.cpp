#include "transient_parse.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;

namespace {

//前几个字符是否一致
bool startsWith(const string& s, const string& prefix) {
    return s.size() >= prefix.size() &&
           equal(prefix.begin(), prefix.end(), s.begin());
}

//将PULSE后面的参数存储成array
vector<double> parseWaveformNumbers(const Element& e) {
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
        if (tokenUpper == "PULSE") {
            continue;
        }
        values.push_back(parseValue(token));
    }
    return values;
}

//给定time，计算PULSE波形此时的值
double pulseValueAt(const Element& e, double time) {
    vector<double> values = parseWaveformNumbers(e);
    if (values.size() < 2) {
        throw runtime_error(e.name + " 的 PULSE 至少需要 v1 和 v2");
    }

    double v1 = values[0];
    double v2 = values[1];
    double td = values.size() > 2 ? values[2] : 0.0;
    double tr = values.size() > 3 ? values[3] : 0.0;
    double tf = values.size() > 4 ? values[4] : 0.0;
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

} // namespace

// 查找瞬态分析总命令
bool findTransientCommand(const list<Element>& circuit,
                          TransientAnalysisOptions& options) { //options: step stop start useInitialConditions
    for (const Element& e : circuit) {
        if (toUpperCopy(e.name) != ".TRAN") {
            continue;
        }
        //.TRAN后面都默认是参数，至少需要两个参数step和stop
        if (e.params.size() < 2) {
            throw runtime_error(".TRAN 需要至少两个参数: step stop");
        }

        options.step = parseValue(e.params[0]);
        options.stop = parseValue(e.params[1]);
        // 第三个参数是start或者是UIC
        if (e.params.size() > 2) {
            string maybeStart = toUpperCopy(e.params[2]);
            if (maybeStart != "UIC") { // 如果不是UIC，就当作start
                options.start = parseValue(e.params[2]);
            }
        }
        for (const string& param : e.params) {
            if (toUpperCopy(param) == "UIC") { // 如果有UIC参数，就设置useInitialConditions为true
                options.useInitialConditions = true;
            }
        }
        return true;
    }
    return false;
}

// 元器件有没有初始条件（IC）
bool findInitialCondition(const Element& e, double& value) {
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

//另一种IC格式：.IC V(node)=value I(branch)=value 这样集中写在一块
vector<TransientInitialAssignment> collectInitialAssignments(
    const list<Element>& circuit) {
    vector<TransientInitialAssignment> assignments;

    for (const Element& e : circuit) {
        if (toUpperCopy(e.name) != ".IC") {
            continue;
        }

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
            assignment.kind =
                kindChar == 'V'
                    ? TransientInitialAssignment::Kind::NodeVoltage
                    : TransientInitialAssignment::Kind::BranchCurrent;
            assignment.name = param.substr(open + 1, close - open - 1);
            assignment.value = parseValue(param.substr(equals + 1));
            assignments.push_back(assignment);
        }
    }

    return assignments;
}

// 讲要probe的变量名存储到字符串数组中，便于后续画图和输出
vector<string> collectProbeVariables(const list<Element>& circuit) {
    vector<string> probes;

    for (const Element& e : circuit) {
        if (toUpperCopy(e.name) != ".PROBE") {
            continue;
        }

        for (const string& param : e.params) {
            probes.push_back(toUpperCopy(param));
        }
    }

    return probes;
}

// 计算独立瞬态源在time时刻的值
double transientSourceValue(const Element& e, double time) {
    string value = toUpperCopy(e.valueText);
    if (startsWith(value, "PULSE")) {
        return pulseValueAt(e, time);
    }
    return e.value;
}

double nextTransientSourceBreakpoint(const list<Element>& circuit,
                                     double time,
                                     double stop) {
    double next = stop;
    // 候选断点必须“明确地在当前时间之后”，不能只是因为浮点误差而比 time 大一点点
    double scale = max({fabs(time), fabs(stop), 1e-30});
    double strictTolerance =
        64.0 * numeric_limits<double>::epsilon() * scale;

    auto consider = [&](double breakpoint) {
        if (isfinite(breakpoint) &&
            breakpoint > time + strictTolerance &&
            breakpoint < next) {
            next = breakpoint;
        }
    };

    for (const Element& e : circuit) {
        if ((e.type != 'V' && e.type != 'I') ||
            !startsWith(toUpperCopy(e.valueText), "PULSE")) {
            continue;
        }

        vector<double> values = parseWaveformNumbers(e);
        if (values.size() < 2) {
            continue;
        }
        double td = values.size() > 2 ? values[2] : 0.0;
        double tr = values.size() > 3 ? values[3] : 0.0;
        double tf = values.size() > 4 ? values[4] : 0.0;
        double pw = values.size() > 5
                        ? values[5]
                        : numeric_limits<double>::infinity();
        double per = values.size() > 6
                         ? values[6]
                         : numeric_limits<double>::infinity();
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
