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

// ============================================================
// 本文件负责把 parse.cpp 得到的 Element 链表转换成 DC MNA 方程：
//
//     A * x = b
//
// 其中：
//   x 是未知量向量，当前约定顺序为：
//       1. 所有非地节点电压：V(node)
//       2. 需要额外引入的支路电流：I(source/inductor/dependent-source)
//
//   A 是 MNA 矩阵，用“每一行一个单链表”的稀疏矩阵保存。
//   b 是 RHS，也就是方程右端向量。
//
// 代码分成五层：
//   1. MatrixEntry / SparseMatrix：定义稀疏矩阵怎么存。
//   2. CircuitIndex：把节点名、支路名映射成矩阵下标。
//   3. addToMatrix：把一个非零项插入某一行链表。
//   4. stampXXX：每种元件怎么往 A 和 b 里加贡献。
//   5. generateMNA：总入口，先建 index，再建 A/b，最后遍历链表 stamp。
// ============================================================

// 把字符串复制一份并转成大写。
// SPICE 通常不区分大小写，所以 in、IN、In 都应该当成同一个节点。
string upperCopy(string s) {
    for (char& c : s) {
        c = static_cast<char>(toupper(static_cast<unsigned char>(c)));
    }
    return s;
}

// 判断一个节点名是不是地。
// 这里把 0 和 GND 都看作地节点。
//
// 地节点在 MNA 中不作为未知量出现，因为它的电压固定为 0。
// 所以后续函数用 -1 表示“这是地，不需要矩阵下标”。
bool isGroundNode(const string& nodeName) {
    string node = upperCopy(nodeName);
    return node == "0" || node == "GND";
}

// 登记节点电压变量。
//
// 建表阶段只需要“确保这个节点已经有编号”，不需要立刻使用编号。
// 所以这个函数只修改 index，不返回下标。
//
// 如果节点已经登记过，直接 return。
// 如果节点第一次出现，就分配一个新下标，并登记到：
//
//     nodeToIndex
//     variableNames
//
// 地节点不进入 MNA 未知量表，所以遇到地节点也直接 return。
void addNodeIndex(CircuitIndex& index, const string& nodeName) {
    if (isGroundNode(nodeName)) {
        return;
    }

    string key = upperCopy(nodeName);
    auto it = index.nodeToIndex.find(key);
    if (it != index.nodeToIndex.end()) {
        return;
    }

    int nextIndex = static_cast<int>(index.variableNames.size());
    index.nodeToIndex[key] = nextIndex;
    index.variableNames.push_back("V(" + key + ")");
}

// 查询节点电压变量的下标。
//
// 和 addNodeIndex 不同，这里不会创建新节点。
// stamp 阶段应该已经完成所有编号；如果这时还找不到节点，说明前面的建表有问题。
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

// 登记“额外支路电流变量”。
//
// 普通电阻、电流源不需要额外电流未知量。
// 但是电压源、电感、VCVS、CCVS 需要额外引入支路电流：
//
//     I(V1), I(L1), I(E1), I(H1)
//
// 原因是这些元件的电流不能直接只用节点电压写出来，
// 所以 MNA 给它们增加一个未知量，同时增加一条约束方程。
//
// 建表阶段只负责登记，所以这个函数不返回编号。
// 后续 stamp 阶段要用编号时，再通过 lookupBranchIndex 查询。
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

// 查询支路电流变量下标。
// F/H 受控源中的 controlName 会用到这个函数。
//
// 例如：
//
//     F1 out 0 Vsense 10
//
// 这里 F1 的控制量是 I(Vsense)，所以需要查 branchToIndex["VSENSE"]。
int lookupBranchIndex(const CircuitIndex& index, const string& name) {
    string key = upperCopy(name);
    auto it = index.branchToIndex.find(key);
    if (it == index.branchToIndex.end()) {
        throw runtime_error("未找到支路电流变量: " + name);
    }
    return it->second;
}

// 判断某个元件是否需要引入额外支路电流未知量。
//
// V：独立电压源，需要 I(V)。
// L：DC 下等价 0V 电压源，需要 I(L)。
// E：VCVS，本质是电压源加控制方程，需要 I(E)。
// H：CCVS，本质是电压源加电流控制方程，需要 I(H)。
bool needsBranchCurrent(const Element& e) {
    return e.type == 'V' || e.type == 'L' || e.type == 'E' || e.type == 'H';
}

// 从 Element 链表生成 CircuitIndex。
//
// 分两遍遍历：
//
// 第一遍：登记所有非地节点，生成 V(node) 下标。
// 第二遍：登记需要额外未知量的支路，生成 I(name) 下标。
//
// 这样变量顺序稳定为：
//
//     [ 所有节点电压, 所有额外支路电流 ]
//
// 注意：
//   F/CCCS 本身不需要自己的支路电流变量，它只是引用某个已有电压源的电流。
//   H/CCVS 既引用控制支路电流，也需要自己的输出支路电流变量。
CircuitIndex buildCircuitIndex(const list<Element>& circuit) {
    CircuitIndex index;

    for (const Element& e : circuit) {
        for (const string& node : e.nodes) {
            addNodeIndex(index, node);
        }
    }

    for (const Element& e : circuit) {
        if (needsBranchCurrent(e)) {
            // 这里登记的是“这个元件自己的输出支路电流变量”。
            // 对 H 来说，e.name 是 H1，controlName 才是被采样的电流源/电压源名。
            addBranchIndex(index, e.name);
        }
    }

    return index;
}

// 往稀疏矩阵中加入一个贡献：
//
//     A(row, col) += value
//
// 这是所有 stamp 的底层操作。
//
// row 或 col 为 -1 表示这个位置连接到了地节点。
// 因为地电压不是未知量，不在矩阵中占一行/一列，所以直接跳过。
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

    // 每一行的链表按 col 从小到大排列。
    //
    // 例如当前第 row 行是：
    //
    //     head -> col=1 -> col=4 -> col=9 -> nullptr
    //
    // 如果要插入 col=6：
    //
    //     prev 最后停在 col=4
    //     cur  最后停在 col=9
    //
    // 插入后应该变成：
    //
    //     head -> col=1 -> col=4 -> col=6 -> col=9 -> nullptr
    //
    // 循环结束时：
    //   1. cur == nullptr：说明应该插到行尾
    //   2. cur->col == col：说明这个位置已经存在，直接累加
    //   3. cur->col > col：说明 cur 已经超过目标列，新节点应插在 prev 和 cur 中间
    while (cur != nullptr && cur->col < col) {
        prev = cur;
        cur = cur->next;
    }

    // 同一个矩阵位置可能被多个元件 stamp 到。
    // 例如两个电阻都连接到同一个节点时，都可能贡献到 A(p,p)。
    // 如果已有 entry，就只做 +=，不新建节点。
    if (cur != nullptr && cur->col == col) {
        cur->value += value;
        return;
    }

    MatrixEntry* entry = new MatrixEntry;
    entry->row = row;
    entry->col = col;
    entry->value = value;
    // 如果 cur 是第一个 col 大于目标 col 的节点，
    // 那么 entry 应该排在 cur 前面，所以 entry->next = cur。
    // 之后再让 prev->next 或 head 指向 entry。
    entry->next = cur;

    if (prev == nullptr) {
        // prev 为空表示新节点插在行头，需要改 rowHead[row] 本身。
        head = entry;
    } else {
        // prev 非空表示新节点插在 prev 和 cur 中间：
        // prev -> entry -> cur
        prev->next = entry;
    }
}

// 往 RHS 向量中加入一个贡献：
//
//     b[row] += value
//
// row 为 -1 仍然表示地节点，对地节点的 RHS 不需要写入。
void addToRhs(vector<double>& b, int row, double value) {
    if (row < 0 || fabs(value) == 0.0) {
        return;
    }

    if (row >= static_cast<int>(b.size())) {
        throw runtime_error("RHS 下标越界");
    }

    b[row] += value;
}

// 取得某个元件第 pos 个节点对应的 MNA 下标。
//
// e.nodes 里存的是字符串节点名，例如 "in"、"out"。
// stamp 函数需要的是矩阵下标，所以这里统一做：
//
//     节点名 -> nodeToIndex 查询 -> 整数下标
//
// 如果这个节点是地，返回 -1。
int nodeOf(const CircuitIndex& index, const Element& e, size_t pos) {
    if (pos >= e.nodes.size()) {
        throw runtime_error(e.name + " 缺少节点");
    }
    return lookupNodeIndex(index, e.nodes[pos]);
}

// 电阻 stamp。
//
// 对电阻 R，连接在 p 和 m 之间：
//
//     p --- R --- m
//
// 电导 g = 1 / R。
//
// 根据 KCL：
//
//     从 p 流向 m 的电流 = g * (Vp - Vm)
//     从 m 流向 p 的电流 = g * (Vm - Vp)
//
// 所以对矩阵贡献：
//
//     A(p,p) +=  g
//     A(p,m) += -g
//     A(m,p) += -g
//     A(m,m) +=  g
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
// 网表约定：
//
//     I1 p m value
//
// 表示电流从 p 流向 m。
//
// MNA 的 KCL 一般写成“流入节点为正”或等价形式。
// 当前代码采用：
//
//     b(p) += -I
//     b(m) +=  I
//
// 所以从 p 流出的电流会让 p 行 RHS 减少，让 m 行 RHS 增加。
void stampCurrentSource(const CircuitIndex& index, vector<double>& b, const Element& e) {
    int p = nodeOf(index, e, 0);
    int m = nodeOf(index, e, 1);
    double current = e.value;

    addToRhs(b, p, -current);
    addToRhs(b, m, current);
}

// 电压型元件的通用 stamp。
//
// 独立电压源 V 和 DC 下的电感 L 都可以用这个函数：
//
//     Vp - Vm = rhsValue
//
// MNA 需要额外引入一个支路电流未知量：
//
//     k = I(e.name)
//
// 对节点 KCL 的贡献：
//
//     A(p,k) +=  1
//     A(m,k) += -1
//
// 对电压约束方程的贡献：
//
//     A(k,p) +=  1
//     A(k,m) += -1
//     b(k)   += rhsValue
//
// 对 V 源：rhsValue 是电压源值。
// 对 L：DC 稳态下电感短路，等价 rhsValue = 0 的电压源。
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

// VCCS，电压控制电流源，SPICE 元件名 G。
//
// 网表形式：
//
//     G1 p m cp cm gm
//
// 输出电流从 p 流向 m，大小为：
//
//     Iout = gm * (Vcp - Vcm)
//
// 所以 KCL stamp 为：
//
//     A(p,cp) +=  gm
//     A(p,cm) += -gm
//     A(m,cp) += -gm
//     A(m,cm) +=  gm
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

// VCVS，电压控制电压源，SPICE 元件名 E。
//
// 网表形式：
//
//     E1 p m cp cm mu
//
// 输出满足：
//
//     Vp - Vm = mu * (Vcp - Vcm)
//
// 因为它是“电压源型”元件，所以也需要额外支路电流：
//
//     k = I(E1)
//
// 前四项和普通电压源一样，表示支路电流进入节点 KCL。
// 后两项把控制电压写进第 k 行约束方程：
//
//     Vp - Vm - mu * Vcp + mu * Vcm = 0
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

// CCCS，电流控制电流源，SPICE 元件名 F。
//
// 网表形式：
//
//     F1 p m Vctrl beta
//
// 表示输出电流从 p 流向 m，大小为：
//
//     Iout = beta * I(Vctrl)
//
// 这里的控制电流必须已经在 MNA 中有一个支路电流变量。
// 通常 Vctrl 是一个 0V 电压源，用来“采样”某条支路电流。
//
// kx = I(Vctrl) 的下标。
void stampCccs(const CircuitIndex& index, SparseMatrix& A, const Element& e) {
    int p = nodeOf(index, e, 0);
    int m = nodeOf(index, e, 1);
    int kx = lookupBranchIndex(index, e.controlName);
    double beta = e.value;

    addToMatrix(A, p, kx, beta);
    addToMatrix(A, m, kx, -beta);
}

// CCVS，电流控制电压源，SPICE 元件名 H。
//
// 网表形式：
//
//     H1 p m Vctrl rm
//
// 输出满足：
//
//     Vp - Vm = rm * I(Vctrl)
//
// H 自己是电压源型元件，所以需要自己的支路电流：
//
//     k = I(H1)
//
// 同时它还引用控制支路电流：
//
//     kx = I(Vctrl)
//
// 第 k 行约束方程是：
//
//     Vp - Vm - rm * I(Vctrl) = 0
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

// 根据元件类型分发到对应 stamp 函数。
//
// parse 阶段只负责把一行网表变成 Element：
//
//     name/type/nodes/controlName/value
//
// stampElement 才真正决定这个元件对 A 和 b 有什么贡献。
void stampLinearElement(const CircuitIndex& index, SparseMatrix& A,
                        vector<double>& b, const Element& e) {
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
            return; // DC operating point 中电容开路。
        case 'L':
            stampVoltageLikeSource(index, A, b, e, 0.0); // DC 中电感短路，等价 0V 源。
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

void stampElement(const CircuitIndex& index, SparseMatrix& A, vector<double>& b, const Element& e) {
    switch (e.type) {
        case 'D':
        case 'Q':
        case 'M':
            cerr << "提示: " << e.name << " 是非线性元件，当前线性 DC MNA 暂不 stamp。" << endl;
            return;
        default:
            stampLinearElement(index, A, b, e);
            if (e.type != '.' && e.type != 'R' && e.type != 'C' && e.type != 'L' &&
                e.type != 'V' && e.type != 'I' && e.type != 'G' && e.type != 'E' &&
                e.type != 'F' && e.type != 'H') {
                cerr << "提示: 暂不支持元件 " << e.name << "，已跳过。" << endl;
            }
            return;
    }
}

// 遍历整个 Element 链表，逐个元件 stamp。
//
// 这一步之后：
//   A 中会出现各个元件贡献出来的非零项。
//   b 中会出现独立源贡献出来的 RHS。
void stampCircuit(const list<Element>& circuit, const CircuitIndex& index,
                  SparseMatrix& A, vector<double>& b) {
    for (const Element& e : circuit) {
        stampElement(index, A, b, e);
    }
}

void stampLinearCircuit(const list<Element>& circuit, const CircuitIndex& index,
                        SparseMatrix& A, vector<double>& b) {
    for (const Element& e : circuit) {
        stampLinearElement(index, A, b, e);
    }
}

// 生成 MNA 的总入口。
//
// 输入：
//     parseNetlist 得到的 Element 链表。
//
// 输出：
//     一个完整的 MnaSystem，里面包含 index、A、b。
//
// 流程：
//   1. buildCircuitIndex(circuit)
//      先扫描元件链表，确定所有未知量，并给每个未知量分配下标。
//
//   2. MnaSystem system(...)
//      根据未知量个数创建空的 A 和 b。
//
//   3. stampCircuit(...)
//      再次遍历元件链表，把每个元件的 stamp 写入 A 和 b。
//
//   4. return system
//      把完整 MNA 系统返回给调用者。
MnaSystem generateMNA(const list<Element>& circuit) {
    MnaSystem system(buildCircuitIndex(circuit));
    stampCircuit(circuit, system.index, system.A, system.b);
    return system;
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

// 从稀疏矩阵里读取 A(row, col)。
//
// 这个函数主要用于测试打印 dense 表格。
// 真正求解稀疏矩阵时，不一定会把矩阵转成 dense。
double matrixValue(const SparseMatrix& A, int row, int col) {
    MatrixEntry* cur = A.rowHead[row];
    while (cur != nullptr) {
        if (cur->col == col) {
            return cur->value;
        }
        if (cur->col > col) {
            break;
        }
        cur = cur->next;
    }
    return 0.0;
}

// 打印未知量顺序。
//
// 这对调试很重要，因为矩阵第 i 行/第 i 列到底代表什么，
// 必须通过 variableNames 才能看懂。
void printVariableOrder(const CircuitIndex& index) {
    cout << "--- 变量顺序 ---" << endl;
    for (size_t i = 0; i < index.variableNames.size(); i++) {
        cout << setw(3) << i << ": " << index.variableNames[i] << endl;
    }
}

// 把稀疏矩阵按 dense 形式打印出来。
//
// 这个函数只是测试工具：
//   - 方便肉眼检查 stamp 是否正确。
//   - 不代表内部真的用 dense 矩阵存储。
//
// 内部每次通过 matrixValue(A, i, j) 去行链表中查找对应元素。
void printDenseMna(const SparseMatrix& A, const vector<double>& b,
                   const vector<string>& variableNames) {
    cout << "\n--- MNA 矩阵 A | RHS b ---" << endl;

    cout << setw(12) << "";
    for (const string& name : variableNames) {
        cout << setw(12) << name;
    }
    cout << setw(12) << "b" << endl;

    for (int i = 0; i < A.n; i++) {
        cout << setw(12) << variableNames[i];
        for (int j = 0; j < A.n; j++) {
            cout << setw(12) << setprecision(6) << matrixValue(A, i, j);
        }
        cout << setw(12) << setprecision(6) << b[i] << endl;
    }
}

// 测试入口：
// 这个 main 只负责验证“Element 链表 -> MNA 矩阵”的过程。
// 后续完整 DC 求解器会在别的文件中调用这里的建表和 stamp 函数。
//
// 和 parse.cpp 一样，这个 main 只在定义 MNA_TEST_MAIN 时参与编译。
// 这样 mna.cpp 平时可以作为模块被 lu.cpp 或 dc 主程序链接，不会产生多个 main。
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
        printVariableOrder(system.index);
        printDenseMna(system.A, system.b, system.index.variableNames);
    } catch (const exception& ex) {
        cerr << "生成 MNA 失败: " << ex.what() << endl;
        return 1;
    }

    return 0;
}
#endif
