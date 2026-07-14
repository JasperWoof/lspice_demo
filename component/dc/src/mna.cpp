#include <cmath>
#include <cctype>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <list>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include "mna.h"

using namespace std;

// 本文件把 parse.cpp 得到的 Element 链表转换成 DC MNA 方程 A*x = b。
// x 顺序：所有非地节点电压 V(node)，然后是额外支路电流 I(source)。
// A 用行单链表稀疏存储，b 是 RHS 向量。
// 此文件主要是线性stamp


string upperCopy(string s) {
    for (char& c : s) {
        c = static_cast<char>(toupper(static_cast<unsigned char>(c)));
    }
    return s;
}

// 0 和 GND 都视为地节点。地节点电压固定为 0，不进入 MNA 未知量。
bool isGroundNode(const string& nodeName) {
    string node = upperCopy(nodeName);
    return node == "0" || node == "GND";
}

// 登记节点电压变量（如未登记过则分配新下标）。
void addNodeIndex(CircuitIndex& index, const string& nodeName) {
    if (isGroundNode(nodeName)) {
        return;
    }

    string key = upperCopy(nodeName);
    auto it = index.nodeToIndex.find(key);
    //已经有这个节点了就不需要再登记了
    if (it != index.nodeToIndex.end()) {
        return;
    }

    int nextIndex = static_cast<int>(index.variableNames.size());
    index.nodeToIndex[key] = nextIndex;
    index.variableNames.push_back("V(" + key + ")");
}

// 查询已登记的节点电压下标。找不到则抛异常。
int lookupNodeIndex(const CircuitIndex& index, const string& nodeName) {
    if (isGroundNode(nodeName)) {
        return -1;
    }

    string key = upperCopy(nodeName);
    auto it = index.nodeToIndex.find(key);
    if (it == index.nodeToIndex.end()) {
        throw runtime_error("未找到节点编号: " + nodeName);
    }
    return it->second;
}

// 登记额外支路电流变量 I(name)。
// V/L/E/H 源需要引入未知电流，因为其电流不能单独用节点电压表达。
void addBranchIndex(CircuitIndex& index, const string& name) {
    string key = upperCopy(name);
    auto it = index.branchToIndex.find(key);
    if (it != index.branchToIndex.end()) {
        return;
    }

    int nextIndex = static_cast<int>(index.variableNames.size());
    index.branchToIndex[key] = nextIndex;
    index.variableNames.push_back("I(" + key + ")");
}

int lookupBranchIndex(const CircuitIndex& index, const string& name) {
    string key = upperCopy(name);
    auto it = index.branchToIndex.find(key);
    if (it == index.branchToIndex.end()) {
        throw runtime_error("未找到支路电流变量: " + name);
    }
    return it->second;
}

bool needsBranchCurrent(const Element& e) {
    return e.type == 'V' || e.type == 'L' || e.type == 'E' || e.type == 'H';
}

// 从 Element 链表生成未知量索引。
// 第一遍登记所有节点 → V(node)，第二遍登记需要支路电流的元件 → I(name)。
CircuitIndex buildCircuitIndex(const list<Element>& circuit) {
    CircuitIndex index;

    for (const Element& e : circuit) {
        for (const string& node : e.nodes) {
            addNodeIndex(index, node);
        }
    }

    for (const Element& e : circuit) {
        if (needsBranchCurrent(e)) {
            addBranchIndex(index, e.name);
        }
    }

    return index;
}

// 稀疏矩阵添加贡献：A(row, col) += value。
// row/col 为 -1 表示地节点（不在矩阵中），直接跳过。
// 链表按 col 升序排列，插入时找到位置后若已存在则累加，否则新建节点。
// 提供后续打stamp
void addToMatrix(SparseMatrix& A, int row, int col, double value) {
    if (row < 0 || col < 0 || fabs(value) == 0.0) {
        return;
    }

    if (row >= A.n || col >= A.n) {
        throw runtime_error("矩阵下标越界");
    }

    MatrixEntry*& head = A.rowHead[row];
    MatrixEntry* prev = nullptr;
    MatrixEntry* cur = head;

    // 直到遍历找到的实际col比目标col大
    while (cur != nullptr && cur->col < col) {
        prev = cur;
        cur = cur->next;
    }

    //打stamp

    if (cur != nullptr && cur->col == col) {
        cur->value += value;
        return;
    }

    //将entry插入链表。插在cur（现在的cur刚好比entry的col大）和prev之间

    MatrixEntry* entry = new MatrixEntry;
    entry->row = row;
    entry->col = col;
    entry->value = value;
    entry->next = cur;

    if (prev == nullptr) {
        head = entry;
    } else {
        prev->next = entry;
    }
}

// RHS 向量添加贡献：b[row] += value。row=-1 表示地，跳过。
void addToRhs(vector<double>& b, int row, double value) {
    if (row < 0 || fabs(value) == 0.0) {
        return;
    }

    if (row >= static_cast<int>(b.size())) {
        throw runtime_error("RHS 下标越界");
    }

    b[row] += value;
}

// 取某个元件第 pos 个节点的 MNA 下标，地节点返回 -1。
int nodeOf(const CircuitIndex& index, const Element& e, size_t pos) {
    if (pos >= e.nodes.size()) {
        throw runtime_error(e.name + " 缺少节点");
    }
    return lookupNodeIndex(index, e.nodes[pos]);
}

// ============================================================
// 以下 stampXXX 函数为各元件的 MNA 贡献，注释保留数学公式。
// ============================================================

// 电阻 stamp。
//
//     p --- R --- m
//
// 电导 g = 1/R，KCL 贡献：
//
//     A(p,p) +=  g    A(p,m) += -g
//     A(m,p) += -g    A(m,m) +=  g
void stampResistor(const CircuitIndex& index, SparseMatrix& A, const Element& e) {
    if (e.value == 0.0) {
        throw runtime_error(e.name + " 的电阻值为 0，第一版暂不支持 0 欧电阻");
    }

    int p = nodeOf(index, e, 0);
    int m = nodeOf(index, e, 1);
    double g = 1.0 / e.value;

    addToMatrix(A, p, p, g);
    addToMatrix(A, p, m, -g);
    addToMatrix(A, m, p, -g);
    addToMatrix(A, m, m, g);
}

// 独立电流源 stamp。
//
//     I1 p m value  → 电流从 p 流向 m
//
//     b(p) += -I
//     b(m) +=  I
void stampCurrentSource(const CircuitIndex& index, vector<double>& b, const Element& e) {
    int p = nodeOf(index, e, 0);
    int m = nodeOf(index, e, 1);
    double current = e.value;

    addToRhs(b, p, -current);
    addToRhs(b, m, current);
}

// 电压型元件通用 stamp（独立电压源 V / DC 电感 L）。
//
//     约束：Vp - Vm = rhsValue
//     引入支路电流 k = I(e.name)
//
//     A(p,k) +=  1    A(m,k) += -1   （KCL）
//     A(k,p) +=  1    A(k,m) += -1   （约束方程）
//     b(k)   += rhsValue
//
// V: rhsValue = 电压源值。L: DC 短路，rhsValue = 0。
void stampVoltageLikeSource(const CircuitIndex& index, SparseMatrix& A,
                            vector<double>& b, const Element& e, double rhsValue) {
    int p = nodeOf(index, e, 0);
    int m = nodeOf(index, e, 1);
    int k = lookupBranchIndex(index, e.name);

    addToMatrix(A, p, k, 1.0);
    addToMatrix(A, m, k, -1.0);
    addToMatrix(A, k, p, 1.0);
    addToMatrix(A, k, m, -1.0);
    addToRhs(b, k, rhsValue);
}

// VCCS（G 源）：Iout = gm * (Vcp - Vcm)，电流从 p 流向 m。
//
//     A(p,cp) +=  gm    A(p,cm) += -gm
//     A(m,cp) += -gm    A(m,cm) +=  gm
void stampVccs(const CircuitIndex& index, SparseMatrix& A, const Element& e) {
    int p = nodeOf(index, e, 0);
    int m = nodeOf(index, e, 1);
    int cp = nodeOf(index, e, 2);
    int cm = nodeOf(index, e, 3);
    double gm = e.value;

    addToMatrix(A, p, cp, gm);
    addToMatrix(A, p, cm, -gm);
    addToMatrix(A, m, cp, -gm);
    addToMatrix(A, m, cm, gm);
}

// VCVS（E 源）：Vp - Vm = mu * (Vcp - Vcm)。
// 引入支路电流 k = I(E1)，约束方程：
//
//     Vp - Vm - mu*Vcp + mu*Vcm = 0
//
//     A(k,p) +=  1    A(k,m) += -1
//     A(k,cp) += -mu  A(k,cm) += mu
//     A(p,k) +=  1    A(m,k) += -1
void stampVcvs(const CircuitIndex& index, SparseMatrix& A, const Element& e) {
    int p = nodeOf(index, e, 0);
    int m = nodeOf(index, e, 1);
    int cp = nodeOf(index, e, 2);
    int cm = nodeOf(index, e, 3);
    int k = lookupBranchIndex(index, e.name);
    double mu = e.value;

    addToMatrix(A, p, k, 1.0);
    addToMatrix(A, m, k, -1.0);
    addToMatrix(A, k, p, 1.0);
    addToMatrix(A, k, m, -1.0);
    addToMatrix(A, k, cp, -mu);
    addToMatrix(A, k, cm, mu);
}

// CCCS（F 源）：Iout = beta * I(Vctrl)，电流从 p 流向 m。
// kx = I(Vctrl) 下标。
//
//     A(p,kx) +=  beta
//     A(m,kx) += -beta
void stampCccs(const CircuitIndex& index, SparseMatrix& A, const Element& e) {
    int p = nodeOf(index, e, 0);
    int m = nodeOf(index, e, 1);
    int kx = lookupBranchIndex(index, e.controlName);
    double beta = e.value;

    addToMatrix(A, p, kx, beta);
    addToMatrix(A, m, kx, -beta);
}

// CCVS（H 源）：Vp - Vm = rm * I(Vctrl)。
// 引入支路电流 k = I(H1)，控制电流 kx = I(Vctrl)。
//
//     约束方程：Vp - Vm - rm * I(Vctrl) = 0
//
//     A(p,k) +=  1    A(m,k) += -1
//     A(k,p) +=  1    A(k,m) += -1
//     A(k,kx) += -rm
void stampCcvs(const CircuitIndex& index, SparseMatrix& A, const Element& e) {
    int p = nodeOf(index, e, 0);
    int m = nodeOf(index, e, 1);
    int k = lookupBranchIndex(index, e.name);
    int kx = lookupBranchIndex(index, e.controlName);
    double rm = e.value;

    addToMatrix(A, p, k, 1.0);
    addToMatrix(A, m, k, -1.0);
    addToMatrix(A, k, p, 1.0);
    addToMatrix(A, k, m, -1.0);
    addToMatrix(A, k, kx, -rm);
}

// 按元件类型分发到对应的线性 DC stamp 函数。
// D/M 这类非线性器件不在这里直接 stamp；nonlinear_mna.cpp 会在每轮
// Newton 迭代中把它们线性化成 companion model 后再 stamp。
void stampLinearElement(const CircuitIndex& index, SparseMatrix& A,
                        vector<double>& b, const Element& e,
                        double sourceScale) {
    switch (e.type) {
        case '.':
            return;
        case 'R':
            stampResistor(index, A, e);
            return;
        case 'I':
            {
                Element scaled = e;
                // 值乘上 sourceScale，方便 source stepping 时缩放电流源。
                scaled.value *= sourceScale;
                stampCurrentSource(index, b, scaled);
            }
            return;
        case 'V':
            stampVoltageLikeSource(index, A, b, e, e.value * sourceScale);
            return;
        case 'C':
            return; // DC 下电容开路
        case 'L':
            stampVoltageLikeSource(index, A, b, e, 0.0); // DC 下电感短路
            return;
        case 'G':
            stampVccs(index, A, e);
            return;
        case 'E':
            stampVcvs(index, A, e);
            return;
        case 'F':
            stampCccs(index, A, e);
            return;
        case 'H':
            stampCcvs(index, A, e);
            return;
        case 'D':
        case 'Q':
        case 'M':
            return;
        default:
            return;
    }
}

// 只 stamp 线性元件（非线性迭代时复用）。
void stampLinearCircuit(const list<Element>& circuit, const CircuitIndex& index,
                        SparseMatrix& A, vector<double>& b,
                        double sourceScale) {
    for (const Element& e : circuit) {
        stampLinearElement(index, A, b, e, sourceScale);
    }
}

// 生成 MNA 系统：先建 index，再建空 A/b，最后遍历 circuit 逐元件 stamp。
MnaSystem generateMNA(const list<Element>& circuit) {
    MnaSystem system(buildCircuitIndex(circuit));
    stampLinearCircuit(circuit, system.index, system.A, system.b);
    return system;
}

// 稀疏矩阵转 dense，用于后面LU（这个第一版的dc先用dense求解）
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

void printVariableOrder(const CircuitIndex& index) {
    cout << "--- 变量顺序 ---" << endl;
    for (size_t i = 0; i < index.variableNames.size(); i++) {
        cout << setw(3) << i << ": " << index.variableNames[i] << endl;
    }
}

// 按 dense 形式打印 MNA 矩阵和 RHS，方便肉眼检查 stamp 正确性。
void printDenseMna(const DenseMatrix& A, const vector<double>& b,
                   const vector<string>& variableNames) {
    cout << "\n--- MNA 矩阵 A | RHS b ---" << endl;

    cout << setw(12) << "";
    for (const string& name : variableNames) {
        cout << setw(12) << name;
    }
    cout << setw(12) << "b" << endl;

    for (size_t i = 0; i < A.size(); i++) {
        cout << setw(12) << variableNames[i];
        for (size_t j = 0; j < A[i].size(); j++) {
            cout << setw(12) << setprecision(6) << A[i][j];
        }
        cout << setw(12) << setprecision(6) << b[i] << endl;
    }
}

// 测试入口：验证 Element 链表 → MNA 矩阵过程。
// 只在定义 MNA_TEST_MAIN 时参与编译，平时作为模块被链接。
#ifdef MNA_TEST_MAIN
int main(int argc, char* argv[]) {
    if (argc < 2) {
        cerr << "用法: " << argv[0] << " netlist.sp" << endl;
        return 1;
    }

    ifstream file(argv[1]);
    if (!file) {
        cerr << "无法打开网表文件: " << argv[1] << endl;
        return 1;
    }

    list<Element> circuit;
    parseNetlist(file, circuit);

    try {
        MnaSystem system = generateMNA(circuit);
        DenseMatrix denseA = sparseToDense(system.A);
        printVariableOrder(system.index);
        printDenseMna(denseA, system.b, system.index.variableNames);
    } catch (const exception& ex) {
        cerr << "生成 MNA 失败: " << ex.what() << endl;
        return 1;
    }

    return 0;
}
#endif
