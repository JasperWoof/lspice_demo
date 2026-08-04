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

#include "../../parse/inc/parse.h"

using namespace std;

// 本文件把 argument_parse.cpp 得到的类型化线性实例转换成 DC MNA 方程 A*x = b。
// x 顺序：所有非地节点电压 V(node)，然后是额外支路电流 I(source)。
// A 用列单链表稀疏存储，b 是 RHS 向量。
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
    // 直接在先有数目上往后加
    index.nodeToIndex[key] = nextIndex;
    index.variableNames.push_back("V(" + key + ")");
}

// 查询已登记的节点电压下标。找不到则抛异常。
int lookupNodeIndex(const CircuitIndex& index, const string& nodeName) {
    if (isGroundNode(nodeName)) {
        return -1; //这里不是matlab，矩阵index从0开始的（笑），所以这里-1就是GND（而不是netlist中的0）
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

bool needsBranchCurrent(const LinearInstance& e) {
    return e.type == 'V' || e.type == 'L' || e.type == 'E' || e.type == 'H';
}

namespace {

CircuitIndex buildCircuitIndexForAnalysis(const InstanceArguments& instances,
                                          bool includeInductorBranch) {
    CircuitIndex index;

    for (const LinearInstance& e : instances.linear) {
        for (const string& node : e.nodes) {
            addNodeIndex(index, node);
        }
    }
    for (const DiodeInstance& diode : instances.diodes) {
        addNodeIndex(index, diode.anode);
        addNodeIndex(index, diode.cathode);
    }
    for (const BjtInstance& bjt : instances.bjts) {
        addNodeIndex(index, bjt.collector);
        addNodeIndex(index, bjt.base);
        addNodeIndex(index, bjt.emitter);
    }
    for (const Mos1Instance& mos : instances.mos1) {
        addNodeIndex(index, mos.drain);
        addNodeIndex(index, mos.gate);
        addNodeIndex(index, mos.source);
        addNodeIndex(index, mos.bulk);
        // 无 RD/RS 时，instance 实际保存的是：
        // mos.drainPrime  == mos.drain;
        // mos.sourcePrime == mos.source;
        // 重名之后实际addnodeIndex不会添加重复的index
        addNodeIndex(index, mos.drainPrime);
        addNodeIndex(index, mos.sourcePrime);
    }
    for (const Mos2Instance& mos : instances.mos2) {
        addNodeIndex(index, mos.drain);
        addNodeIndex(index, mos.gate);
        addNodeIndex(index, mos.source);
        addNodeIndex(index, mos.bulk);
        addNodeIndex(index, mos.drainPrime);
        addNodeIndex(index, mos.sourcePrime);
    }

    for (const LinearInstance& e : instances.linear) {
        if (needsBranchCurrent(e) && (includeInductorBranch || e.type != 'L')) {
            addBranchIndex(index, e.name);
        }
    }

    return index;
}

} // namespace

// 从类型化实例生成 DC 未知量索引。
// 第一遍登记所有节点 → V(node)，第二遍登记需要支路电流的元件 → I(name)。
// 这个之后会兼容level2的模型，内部会加node
CircuitIndex buildCircuitIndex(const InstanceArguments& instances) {
    return buildCircuitIndexForAnalysis(instances, true);
}

// transient 中电感被 Norton companion 等效为两端电导和历史电流源，
// 因此不引入 I(L) branch unknown。
CircuitIndex buildTransientCircuitIndex(const InstanceArguments& instances) {
    return buildCircuitIndexForAnalysis(instances, false);
}

// 稀疏矩阵添加贡献：A(row, col) += value。
// row/col 为 -1 表示地节点（不在矩阵中），直接跳过。
// 链表按 row 升序排列，插入时找到位置后若已存在则累加，否则新建节点。
// 提供后续打stamp
void addToMatrix(SparseMatrix& A, int row, int col, double value) {
    if (row < 0 || col < 0) {
        return;
    }

    if (row >= A.n || col >= A.n) {
        throw runtime_error("矩阵下标越界");
    }

    MatrixEntry*& head = A.colHead[col];
    // 遍历和插入准备
    MatrixEntry* prev = nullptr;
    MatrixEntry* cur = head;

    // 直到遍历找到的实际row比目标row大
    while (cur != nullptr && cur->row < row) {
        prev = cur;
        cur = cur->next;
    }

    //打stamp
    //如果这个entry上已经有值了
    if (cur != nullptr && cur->row == row) {
        cur->value += value;
        return;
    }
    //如果这个entry上没值，那么就增加了非零元素，需要插入链表
    //将entry插入链表。插在cur（现在的cur刚好比entry的row大）和prev之间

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
void stampResistor(const CircuitIndex& index, SparseMatrix& A, const LinearInstance& e) {
    if (e.value == 0.0) {
        throw runtime_error(e.name + " 的电阻值为 0，第一版暂不支持 0 欧电阻");
    }

    int p = lookupNodeIndex(index, e.nodes[0]);
    int m = lookupNodeIndex(index, e.nodes[1]);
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
void stampCurrentSource(const CircuitIndex& index, vector<double>& b, const LinearInstance& e) {
    int p = lookupNodeIndex(index, e.nodes[0]);
    int m = lookupNodeIndex(index, e.nodes[1]);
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
                            vector<double>& b, const LinearInstance& e, double rhsValue) {
    int p = lookupNodeIndex(index, e.nodes[0]);
    int m = lookupNodeIndex(index, e.nodes[1]);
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
void stampVccs(const CircuitIndex& index, SparseMatrix& A, const LinearInstance& e) {
    int p = lookupNodeIndex(index, e.nodes[0]);
    int m = lookupNodeIndex(index, e.nodes[1]);
    int cp = lookupNodeIndex(index, e.nodes[2]);
    int cm = lookupNodeIndex(index, e.nodes[3]);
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
void stampVcvs(const CircuitIndex& index, SparseMatrix& A, const LinearInstance& e) {
    int p = lookupNodeIndex(index, e.nodes[0]);
    int m = lookupNodeIndex(index, e.nodes[1]);
    int cp = lookupNodeIndex(index, e.nodes[2]);
    int cm = lookupNodeIndex(index, e.nodes[3]);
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
void stampCccs(const CircuitIndex& index, SparseMatrix& A, const LinearInstance& e) {
    int p = lookupNodeIndex(index, e.nodes[0]);
    int m = lookupNodeIndex(index, e.nodes[1]);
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
void stampCcvs(const CircuitIndex& index, SparseMatrix& A, const LinearInstance& e) {
    int p = lookupNodeIndex(index, e.nodes[0]);
    int m = lookupNodeIndex(index, e.nodes[1]);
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
                        vector<double>& b, const LinearInstance& e) {
    switch (e.type) {
        case '.':
            return;
        case 'R':
            stampResistor(index, A, e);
            return;
        case 'I':
            stampCurrentSource(index, b, e);
            return;
        case 'V':
            stampVoltageLikeSource(index, A, b, e, e.value);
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
void stampLinearCircuit(const vector<LinearInstance>& linear,
                        const CircuitIndex& index,
                        SparseMatrix& A, vector<double>& b) {
    for (const LinearInstance& e : linear) {
        stampLinearElement(index, A, b, e);
    }
}

// 生成线性 MNA base：先建 index，再建空 A/b，最后遍历线性实例逐个 stamp。
MnaSystem generateMNA(const InstanceArguments& instances) {
    CircuitIndex index = buildCircuitIndex(instances);
    MnaSystem system(index);
    stampLinearCircuit(instances.linear, system.index, system.A, system.b);
    return system;
}

MnaSystem generateTransientStaticMna(const InstanceArguments& instances) {
    CircuitIndex index = buildTransientCircuitIndex(instances);
    MnaSystem system(index);
    for (const LinearInstance& e : instances.linear) {
        switch (e.type) {
            case 'R':
            case 'G':
            case 'E':
            case 'F':
            case 'H':
                stampLinearElement(system.index, system.A, system.b, e);
                break;
            default:
                break;
        }
    }
    return system;
}

// 每次 Newton / transient 子阶段深拷贝已完成的链表 base；后续 stamp 继续
// 插入或累加链表项。本轮结束后才由调用者压缩成 CSC。
MnaSystem cloneMnaSystem(const MnaSystem& base) {
    MnaSystem copy(base.index);
    for (int col = 0; col < base.A.n; ++col) {
        for (MatrixEntry* entry = base.A.colHead[static_cast<size_t>(col)];
             entry != nullptr; entry = entry->next) {
            addToMatrix(copy.A, entry->row, entry->col, entry->value);
        }
    }
    copy.b = base.b;
    return copy;
}

// 稀疏矩阵转 dense，用于后面LU（这个第一版的dc先用dense求解）
DenseMatrix sparseToDense(const SparseMatrix& A) {
    DenseMatrix dense(A.n, vector<double>(A.n, 0.0));

    for (int col = 0; col < A.n; col++) {
        MatrixEntry* cur = A.colHead[col];
        while (cur != nullptr) {
            dense[cur->row][col] = cur->value;
            cur = cur->next;
        }
    }

    return dense;
}

DenseMatrix sparseToDense(const CscMatrix& A) {
    DenseMatrix dense(A.rows, vector<double>(A.cols, 0.0));
    for (int col = 0; col < A.cols; ++col) {
        int begin = A.colPtr[static_cast<size_t>(col)];
        int end = A.colPtr[static_cast<size_t>(col) + 1];
        for (int entry = begin; entry < end; ++entry) {
            dense[static_cast<size_t>(A.rowIndex[static_cast<size_t>(entry)])]
                 [static_cast<size_t>(col)] = A.values[static_cast<size_t>(entry)];
        }
    }
    return dense;
}

// 列链表转压缩列格式。每个链表已经按 row 排序，直接逐列压缩即可；
// 不需要转置、统计行长度或额外排序。
CscMatrix sparseToCscMatrix(const SparseMatrix& A) {
    CscMatrix csc;
    csc.rows = A.n;
    csc.cols = A.n;
    csc.colPtr.assign(static_cast<size_t>(A.n) + 1, 0);

    for (int col = 0; col < A.n; col++) {
        for (MatrixEntry* cur = A.colHead[col]; cur != nullptr; cur = cur->next) {
            csc.rowIndex.push_back(cur->row);
            csc.values.push_back(cur->value);
        }
        // 下一列开始的已经定了
        csc.colPtr[static_cast<size_t>(col) + 1] =
            static_cast<int>(csc.values.size());
    }
    return csc;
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

// 测试入口：验证类型化实例 → MNA 矩阵过程。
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

    try {
        list<Element> circuit;
        parseNetlist(file, circuit);
        ParsedArguments arguments = parseArguments(circuit);
        MnaSystem system = generateMNA(arguments.instances);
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
