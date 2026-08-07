#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <list>
#include <stdexcept>
#include <string>
#include <vector>

#include "../../parse/inc/parse.h"
#include "transient_solver.h"

using namespace std;
namespace fs = std::filesystem;

namespace {

    //给--help 参数打印使用说明
void printUsage(const char* programName) {
    cerr << "usage: " << programName << " NETLIST"
         << " [--method be|tr] [--be] [--tr]"
         << " [--step-initial H] [--step-min H] [--step-max H]"
         << " [--reltol X] [--vntol X] [--abstol X]" << endl;
}

void setIntegrationMethod(TransientAnalysisOptions& options,
                          const string& methodName) {
    string normalized = toUpperCopy(methodName);
    if (normalized == "BE" || normalized == "BACKWARD-EULER") {
        options.method = TransientIntegrationMethod::BackwardEuler;
    } else if (normalized == "TR" || normalized == "TRAP" ||
               normalized == "TRAPEZOIDAL") {
        options.method = TransientIntegrationMethod::Trapezoidal;
    } else {
        throw runtime_error("未知 transient 方法: " + methodName +
                            "（可选 be 或 tr）");
    }
}

double parsePositiveOption(const string& optionName,
                           const string& valueText) {
    double value = parseValue(valueText);
    if (!(value > 0.0)) {
        throw runtime_error(optionName + " 需要正数参数");
    }
    return value;
}

void applyNetlistTransientSettings(const DirectiveArguments& directives,
                                   TransientAnalysisOptions& options) {
    if (directives.temperatureCelsius.has_value()) {
        options.temperature = *directives.temperatureCelsius + 273.15;
    }
    auto setPositive = [&](const char* name, double& target) {
        auto it = directives.options.find(name);
        if (it != directives.options.end() && !it->second.empty()) {
            target = parsePositiveOption(string(".") + name, it->second);
        }
    };
    setPositive("DELMAX", options.maximumStep);
    setPositive("RELTOL", options.relativeTolerance);
    setPositive("VNTOL", options.voltageAbsoluteTolerance);
    setPositive("ABSTOL", options.currentAbsoluteTolerance);
}

struct ProbeColumn {
    int solutionIndex = -1;
    string inductorName;
    string variableName;
};

vector<ProbeColumn> probeColumns(const TransientAnalysisResult& result,
                                 const vector<string>& probes) {
    vector<ProbeColumn> columns;
    for (const string& probe : probes) {
        ProbeColumn column;
        column.variableName = probe;
        for (size_t i = 0; i < result.index.variableNames.size(); i++) {
            if (result.index.variableNames[i] == probe) {
                column.solutionIndex = static_cast<int>(i);
                break;
            }
        }
        if (column.solutionIndex < 0 && probe.size() > 3 &&
            probe[0] == 'I' && probe[1] == '(' && probe.back() == ')') {
            column.inductorName = probe.substr(2, probe.size() - 3);
            if (result.points.empty() ||
                result.points.front().inductorCurrents.count(
                    column.inductorName) == 0) {
                column.inductorName.clear();
            }
        }
        if (column.solutionIndex < 0 && column.inductorName.empty()) {
            throw runtime_error(".PROBE 变量不存在: " + probe);
        }
        columns.push_back(column);
    }
    return columns;
}

// 将字符串安全地转义，使其可以直接拼接到 shell 命令中
string shellQuote(const string& text) {
    string quoted = "'";
    for (char c : text) {
        if (c == '\'') {
            quoted += "'\\''";
        } else {
            quoted += c;
        }
    }
    quoted += "'";
    return quoted;
}

fs::path probeOutputBase(const string& netlistPath) {
    // Keep each netlist's table and plot together under output/<netlist-name>/.
    fs::path netlist(netlistPath);
    return fs::path("component/trans/test/output") / netlist.stem() / "probe";
}

void writeTransientResult(ostream& out,
                          const TransientAnalysisResult& result,
                          const vector<string>& probes) {
    vector<ProbeColumn> columns = probeColumns(result, probes);

    out << "# time";
    if (columns.empty()) {
        // 如果用户没指定 probe → 输出所有变量名列名
        for (const string& name : result.index.variableNames) {
            out << " " << name;
        }
    } else {
        // 如果用户指定了 probe → 只输出被 probe 的变量名列名
        for (const ProbeColumn& column : columns) {
            out << " " << column.variableName;
        }
    }
    out << endl;
// 输出每个时间点的解
    for (const TransientPoint& point : result.points) {
        out << setprecision(12) << point.time;
        if (columns.empty()) {
            for (double value : point.solution) {
                out << " " << setprecision(12) << value;
            }
        } else {
            for (const ProbeColumn& column : columns) {
                double value = column.solutionIndex >= 0
                                   ? point.solution[static_cast<size_t>(
                                         column.solutionIndex)]
                                   : point.inductorCurrents.at(
                                         column.inductorName);
                out << " " << setprecision(12) << value;
            }
        }
        out << endl;
    }
}

void writeProbePlot(const string& netlistPath,
                    const TransientAnalysisResult& result,
                    const vector<string>& probes) {
    if (probes.empty()) {
        return;
    }

    fs::path base = probeOutputBase(netlistPath);
    fs::create_directories(base.parent_path());

    fs::path tablePath = base;
    tablePath += ".txt";
    fs::path imagePath = base;
    imagePath += ".png";

    ofstream table(tablePath);
    if (!table) {
        throw runtime_error("无法写入 .PROBE 数据文件: " + tablePath.string());
    }
    writeTransientResult(table, result, probes);
    table.close();

    fs::path script("component/trans/tool/plot_transient_probe.py");
    string command =
        "python3 " + shellQuote(script.string()) + " " +
        shellQuote(netlistPath) + " --table " +
        shellQuote(tablePath.string()) + " --output " +
        shellQuote(imagePath.string()) + " --quiet";

    int status = system(command.c_str());
    if (status != 0) {
        cerr << ".PROBE 绘图失败，请手动运行: " << command << endl;
        return;
    }

    cerr << ".PROBE plot: " << imagePath.string() << endl;
}

} // namespace

int main(int argc, char* argv[]) {
    if (argc < 2 || string(argv[1]) == "--help") {
        printUsage(argv[0]);
        return argc < 2 ? 1 : 0;
    }

    try {
        ifstream file(argv[1]);
        if (!file) {
            cerr << "无法打开网表文件: " << argv[1] << endl;
            return 1;
        }

        list<Element> circuit;
        parseNetlist(file, circuit);
        ParsedArguments arguments = parseArguments(circuit);
        if (!arguments.directives.transient.has_value()) {
            throw runtime_error("缺少 .TRAN 命令，例如: .TRAN 1n 100n");
        }
        const TransientAnalysisArguments& command =
            *arguments.directives.transient;
        TransientAnalysisOptions options;
        options.step = command.step;
        options.stop = command.stop;
        options.start = command.start;
        options.useInitialConditions = command.useInitialConditions;
        applyNetlistTransientSettings(arguments.directives, options);

        for (int i = 2; i < argc; i++) {
            string arg = argv[i];
            if (arg == "--help") {
                printUsage(argv[0]);
                return 0;
            } else if (arg == "--method") {
                if (i + 1 >= argc) {
                    throw runtime_error("--method 缺少方法名");
                }
                setIntegrationMethod(options, argv[++i]);
            } else if (arg == "--be") {
                setIntegrationMethod(options, "be");
            } else if (arg == "--tr") {
                setIntegrationMethod(options, "tr");
            } else if (arg == "--step-initial") {
                if (i + 1 >= argc) {
                    throw runtime_error("--step-initial 缺少参数");
                }
                options.initialStep =
                    parsePositiveOption(arg, argv[++i]);
            } else if (arg == "--step-min") {
                if (i + 1 >= argc) {
                    throw runtime_error("--step-min 缺少参数");
                }
                options.minimumStep =
                    parsePositiveOption(arg, argv[++i]);
            } else if (arg == "--step-max") {
                if (i + 1 >= argc) {
                    throw runtime_error("--step-max 缺少参数");
                }
                options.maximumStep =
                    parsePositiveOption(arg, argv[++i]);
            } else if (arg == "--reltol") {
                if (i + 1 >= argc) {
                    throw runtime_error("--reltol 缺少参数");
                }
                options.relativeTolerance =
                    parsePositiveOption(arg, argv[++i]);
            } else if (arg == "--vntol") {
                if (i + 1 >= argc) {
                    throw runtime_error("--vntol 缺少参数");
                }
                options.voltageAbsoluteTolerance =
                    parsePositiveOption(arg, argv[++i]);
            } else if (arg == "--abstol") {
                if (i + 1 >= argc) {
                    throw runtime_error("--abstol 缺少参数");
                }
                options.currentAbsoluteTolerance =
                    parsePositiveOption(arg, argv[++i]);
            } else {
                throw runtime_error("未知参数: " + arg);
            }
        }

        TransientAnalysisResult result = solveTransient(arguments, options);
        vector<string> probes = arguments.directives.probes;
        writeTransientResult(cout, result, probes);
        writeProbePlot(argv[1], result, probes);
    } catch (const exception& ex) {
        cerr << "transient_solver 失败: " << ex.what() << endl;
        return 1;
    }

    return 0;
}
