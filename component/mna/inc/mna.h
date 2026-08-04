#ifndef LSPICE_MNA_H
#define LSPICE_MNA_H

#include <map>
#include <cstddef>
#include <string>
#include <utility>
#include <vector>

#include "../../parse/inc/argument_parse.h"
#include "dense_matrix.h"

// ============================================================
// mna.h
//
// 这一层是 DC MNA 的公共基础设施：
//   1. 保存 MNA 稀疏矩阵 A 和 RHS b。
//   2. 把 parser 里的节点名/支路名映射成矩阵下标。
//   3. 提供线性元件 stamp 函数。
//   4. 给 nonlinear_mna.cpp 复用基础 stamp helper。
//
// 注意：这个文件只声明“线性 DC stamp”和通用 MNA 工具。
// Diode/MOS 的非线性 companion model stamp 在 nonlinear_mna.cpp 里。
// ============================================================

// 稀疏矩阵的一个结构项。
// 当前实现是“每一列一个按 row 排序的单链表”。MNA 的所有 stamp 先写入
// 这里；一轮方程完整组装后，才一次性压缩成供 KLU 使用的 CSC。
struct MatrixEntry {
    int row = 0;
    int col = 0;
    double value = 0.0;
    MatrixEntry* next = nullptr;
};

// MNA 稀疏矩阵 A。
//
// colHead[col] 指向这一列链表的第一个 MatrixEntry。
// SparseMatrix 拥有这些 MatrixEntry 的内存，所以析构时会 clear/delete。
// 禁止拷贝是为了避免两个 SparseMatrix 同时拥有同一批链表节点。
// 允许 move 是为了 MnaSystem 可以作为返回值高效返回。
struct SparseMatrix {
    int n = 0;
    std::vector<MatrixEntry*> colHead;

    explicit SparseMatrix(int size) : n(size), colHead(size, nullptr) {}

    SparseMatrix(const SparseMatrix&) = delete;
    SparseMatrix& operator=(const SparseMatrix&) = delete;

    SparseMatrix(SparseMatrix&& other) noexcept
        : n(other.n), colHead(std::move(other.colHead)) {
        other.n = 0;
    }

    SparseMatrix& operator=(SparseMatrix&& other) noexcept {
        if (this != &other) {
            clear();
            n = other.n;
            colHead = std::move(other.colHead);
            other.n = 0;
        }
        return *this;
    }

    ~SparseMatrix() {
        clear();
    }

    void clear() {
        for (MatrixEntry*& head : colHead) {
            while (head != nullptr) {
                MatrixEntry* old = head;
                head = head->next;
                delete old;
            }
        }
    }
};

// 压缩列存储（CSC）。它是 SparseLU/KLU 的输入格式，不是 MNA stamp 的
// 工作存储。colPtr[col] 到 colPtr[col + 1] 是第 col 列的所有结构项，
// rowIndex 在列内递增。
struct CscMatrix {
    int rows = 0;
    int cols = 0;
    std::vector<int> colPtr;
    std::vector<int> rowIndex;
    std::vector<double> values;
};

// MNA 变量编号表。
//
// nodeToIndex:
//   节点名 -> V(node) 在解向量中的下标。地节点不进入这个表。
//
// branchToIndex:
//   支路电流未知量名 -> I(name) 在解向量中的下标。
//   独立电压源、VCVS、CCVS、DC 电感等需要额外支路电流未知量。
//
// variableNames:
//   index -> 可打印变量名，例如 V(OUT)、I(V1)。
//
// 目前 nonlinear solver 直接使用这个 index。以后如果器件内部节点增加，
// 也应该在进入 Newton 迭代前扩展好 index，而不是迭代中动态改变大小。
struct CircuitIndex {
    std::map<std::string, int> nodeToIndex;
    std::map<std::string, int> branchToIndex;
    std::vector<std::string> variableNames;
};

// 一次 MNA 方程：
//
//     A * x = b
//
// index 决定 x 每一项的含义；A 和 b 的大小由 index.variableNames.size()
// 决定。A 始终是链表工作矩阵：线性 DC 只生成一次 base；非线性 DC 每轮
// 深拷贝该 base 后继续在链表上 stamp，最后由 sparseToCscMatrix 转换。
struct MnaSystem {
    CircuitIndex index;
    SparseMatrix A;
    std::vector<double> b;

    explicit MnaSystem(CircuitIndex circuitIndex)
        : index(circuitIndex),
          A(static_cast<int>(index.variableNames.size())),
          b(index.variableNames.size(), 0.0) {}
};

// 字符串/节点工具。
std::string upperCopy(std::string s);
bool isGroundNode(const std::string& nodeName);

// index 构建和查询。
// addXXX 用于 buildCircuitIndex 阶段分配下标；lookupXXX 用于 stamp 阶段查询。
// lookupNodeIndex 遇到地节点会返回 -1，后续 addToMatrix/addToRhs 会跳过 -1。
void addNodeIndex(CircuitIndex& index, const std::string& nodeName);
int lookupNodeIndex(const CircuitIndex& index, const std::string& nodeName);
void addBranchIndex(CircuitIndex& index, const std::string& name);
int lookupBranchIndex(const CircuitIndex& index, const std::string& name);

// 判断一个元件是否需要额外支路电流未知量，并建立完整 MNA index。
bool needsBranchCurrent(const LinearInstance& e);
CircuitIndex buildCircuitIndex(const InstanceArguments& instances);

// transient 中电感使用 Norton companion，不再需要 I(L) branch unknown。
// DC index 仍通过 buildCircuitIndex 为电感分配 branch current。
CircuitIndex buildTransientCircuitIndex(const InstanceArguments& instances);

// 最底层 stamp helper。
// row/col/node 为 -1 时表示接地，函数会直接跳过；这样各元件 stamp
// 不需要反复写“如果不是地节点才 stamp”的判断。
// 所有 MNA stamp 都写入列链表。
void addToMatrix(SparseMatrix& A, int row, int col, double value);
void addToRhs(std::vector<double>& b, int row, double value);

// 线性元件 stamp。
// 这些函数只处理 DC 下的线性等效：
//   C: 开路，不 stamp。
//   L: 短路，用电压源形式引入支路电流。
//   D/M/Q: 不在这里处理；D/M 由 nonlinear_mna.cpp 线性化后 stamp。
void stampResistor(const CircuitIndex& index, SparseMatrix& A, const LinearInstance& e);
void stampCurrentSource(const CircuitIndex& index, std::vector<double>& b, const LinearInstance& e);
void stampVoltageLikeSource(const CircuitIndex& index, SparseMatrix& A,
                            std::vector<double>& b, const LinearInstance& e, double rhsValue);
void stampVccs(const CircuitIndex& index, SparseMatrix& A, const LinearInstance& e);
void stampVcvs(const CircuitIndex& index, SparseMatrix& A, const LinearInstance& e);
void stampCccs(const CircuitIndex& index, SparseMatrix& A, const LinearInstance& e);
void stampCcvs(const CircuitIndex& index, SparseMatrix& A, const LinearInstance& e);
void stampLinearElement(const CircuitIndex& index, SparseMatrix& A,
                        std::vector<double>& b, const LinearInstance& e);
void stampLinearCircuit(const std::vector<LinearInstance>& linear,
                        const CircuitIndex& index,
                        SparseMatrix& A, std::vector<double>& b);

// 生成可复用的线性 DC MNA base。
// 对于含 D/M 的电路，linear_solver 会先拒绝；nonlinear_solver 会调用
// cloneMnaSystem 后再补 nonlinear companion stamp。source stepping 在
// 收敛层缩放独立源 RHS；同一阶段的 Newton 迭代复用同一份 base。
MnaSystem generateMNA(const InstanceArguments& instances);

// 生成 transient 可复用的静态线性 base。它复用 MNA 的 index/stamp 基础，
// 只包含 R/G/E/F/H；C/L 和独立 V/I 源由每个时间步另外 stamp。
MnaSystem generateTransientStaticMna(const InstanceArguments& instances);

// 深拷贝一份 MNA system 的链表 A 和 RHS。每轮随后继续在该链表上补
// nonlinear companion stamp。
MnaSystem cloneMnaSystem(const MnaSystem& base);

// MNA 组装完成后的格式转换，以及 dense fallback。
DenseMatrix sparseToDense(const SparseMatrix& A);
DenseMatrix sparseToDense(const CscMatrix& A);
CscMatrix sparseToCscMatrix(const SparseMatrix& A);

// 调试/教学打印函数。
void printVariableOrder(const CircuitIndex& index);
void printDenseMna(const DenseMatrix& A, const std::vector<double>& b,
                   const std::vector<std::string>& variableNames);

#endif
