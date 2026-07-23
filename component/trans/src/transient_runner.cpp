#include <fstream>
#include <iomanip>
#include <iostream>
#include <list>
#include <stdexcept>
#include <string>

#include "parse.h"
#include "transient_parse.h"
#include "transient_solver.h"

using namespace std;

namespace {

void printUsage(const char* programName) {
    cerr << "usage: " << programName << " NETLIST" << endl;
}

void printTransientResult(const TransientAnalysisResult& result) {
    cout << "# time";
    for (const string& name : result.index.variableNames) {
        cout << " " << name;
    }
    cout << endl;

    for (const TransientPoint& point : result.points) {
        cout << setprecision(12) << point.time;
        for (double value : point.solution) {
            cout << " " << setprecision(12) << value;
        }
        cout << endl;
    }
}

} // namespace

int main(int argc, char* argv[]) {
    if (argc < 2) {
        printUsage(argv[0]);
        return 1;
    }

    try {
        ifstream file(argv[1]);
        if (!file) {
            cerr << "无法打开网表文件: " << argv[1] << endl;
            return 1;
        }

        list<Element> circuit;
        parseNetlist(file, circuit);

        TransientAnalysisOptions options;
        if (!findTransientCommand(circuit, options)) {
            throw runtime_error("缺少 .TRAN 命令，例如: .TRAN 1n 100n");
        }

        TransientAnalysisResult result = solveLinearTransient(circuit, options);
        printTransientResult(result);
    } catch (const exception& ex) {
        cerr << "transient_solver 失败: " << ex.what() << endl;
        return 1;
    }

    return 0;
}
