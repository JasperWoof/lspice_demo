#include <fstream>
#include <iomanip>
#include <iostream>
#include <list>
#include <stdexcept>
#include <string>
#include <vector>

#include "lu.h"
#include "mna.h"
#include "parse.h"

using namespace std;

namespace {

bool isLinearDcElement(const Element& e) {
    switch (e.type) {
        case '.':
        case 'R':
        case 'C':
        case 'L':
        case 'V':
        case 'I':
        case 'G':
        case 'E':
        case 'F':
        case 'H':
            return true;
        default:
            return false;
    }
}

void checkLinearDcCircuit(const list<Element>& circuit) {
    for (const Element& e : circuit) {
        if (!isLinearDcElement(e)) {
            throw runtime_error("linear_solver 暂不支持非线性或未知元件: " + e.name);
        }
    }
}

DenseMatrix sparseToDense(const SparseMatrix& A) {
    DenseMatrix dense(A.n, vector<double>(A.n, 0.0));

    for (int row = 0; row < A.n; row++) {
        MatrixEntry* cur = A.rowHead[row];
        while (cur != nullptr) {
            dense[row][cur->col] = cur->value;
            cur = cur->next;
        }
    }

    return dense;
}

vector<double> solveLinearDc(const list<Element>& circuit, MnaSystem& system) {
    checkLinearDcCircuit(circuit);
    system = generateMNA(circuit);

    DenseMatrix denseA = sparseToDense(system.A);
    return solveByGaussRowPivoting(denseA, system.b);
}

void printSolution(const MnaSystem& system, const vector<double>& x) {
    cout << "\n--- DC solution ---" << endl;
    for (size_t i = 0; i < x.size(); i++) {
        cout << setw(12) << system.index.variableNames[i]
             << " = " << setprecision(10) << x[i] << endl;
    }
}

} // namespace

int main(int argc, char* argv[]) {
    list<Element> circuit;

    try {
        if (argc > 1) {
            ifstream file(argv[1]);
            if (!file) {
                cerr << "无法打开网表文件: " << argv[1] << endl;
                return 1;
            }
            parseNetlist(file, circuit);
        } else {
            cout << "请从 stdin 输入线性 DC 网表，以 .END 或 END 结束：" << endl;
            parseNetlist(cin, circuit);
        }

        MnaSystem system(CircuitIndex{});
        vector<double> x = solveLinearDc(circuit, system);

        printVariableOrder(system.index);
        printDenseMna(system.A, system.b, system.index.variableNames);
        printSolution(system, x);
    } catch (const exception& ex) {
        cerr << "linear_solver 失败: " << ex.what() << endl;
        return 1;
    }

    return 0;
}
