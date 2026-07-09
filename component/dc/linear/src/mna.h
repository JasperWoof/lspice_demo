#ifndef LSPICE_MNA_H
#define LSPICE_MNA_H

#include <list>
#include <map>
#include <cstddef>
#include <string>
#include <utility>
#include <vector>

#include "parse.h"
#include "lu.h"

struct MatrixEntry {
    int row = 0;
    int col = 0;
    double value = 0.0;
    MatrixEntry* next = nullptr;
};

struct SparseMatrix {
    int n = 0;
    std::vector<MatrixEntry*> rowHead;

    explicit SparseMatrix(int size) : n(size), rowHead(size, nullptr) {}

    SparseMatrix(const SparseMatrix&) = delete;
    SparseMatrix& operator=(const SparseMatrix&) = delete;

    SparseMatrix(SparseMatrix&& other) noexcept
        : n(other.n), rowHead(std::move(other.rowHead)) {
        other.n = 0;
    }

    SparseMatrix& operator=(SparseMatrix&& other) noexcept {
        if (this != &other) {
            clear();
            n = other.n;
            rowHead = std::move(other.rowHead);
            other.n = 0;
        }
        return *this;
    }

    ~SparseMatrix() {
        clear();
    }

    void clear() {
        for (MatrixEntry*& head : rowHead) {
            while (head != nullptr) {
                MatrixEntry* old = head;
                head = head->next;
                delete old;
            }
        }
    }
};

struct CircuitIndex {
    std::map<std::string, int> nodeToIndex;
    std::map<std::string, int> branchToIndex;
    std::vector<std::string> variableNames;
};

struct MnaSystem {
    CircuitIndex index;
    SparseMatrix A;
    std::vector<double> b;

    explicit MnaSystem(CircuitIndex circuitIndex)
        : index(circuitIndex),
          A(static_cast<int>(index.variableNames.size())),
          b(index.variableNames.size(), 0.0) {}
};

std::string upperCopy(std::string s);
bool isGroundNode(const std::string& nodeName);
void addNodeIndex(CircuitIndex& index, const std::string& nodeName);
int lookupNodeIndex(const CircuitIndex& index, const std::string& nodeName);
void addBranchIndex(CircuitIndex& index, const std::string& name);
int lookupBranchIndex(const CircuitIndex& index, const std::string& name);
bool needsBranchCurrent(const Element& e);
CircuitIndex buildCircuitIndex(const std::list<Element>& circuit);

void addToMatrix(SparseMatrix& A, int row, int col, double value);
void addToRhs(std::vector<double>& b, int row, double value);
int nodeOf(const CircuitIndex& index, const Element& e, size_t pos);

void stampResistor(const CircuitIndex& index, SparseMatrix& A, const Element& e);
void stampCurrentSource(const CircuitIndex& index, std::vector<double>& b, const Element& e);
void stampVoltageLikeSource(const CircuitIndex& index, SparseMatrix& A,
                            std::vector<double>& b, const Element& e, double rhsValue);
void stampVccs(const CircuitIndex& index, SparseMatrix& A, const Element& e);
void stampVcvs(const CircuitIndex& index, SparseMatrix& A, const Element& e);
void stampCccs(const CircuitIndex& index, SparseMatrix& A, const Element& e);
void stampCcvs(const CircuitIndex& index, SparseMatrix& A, const Element& e);
void stampLinearElement(const CircuitIndex& index, SparseMatrix& A,
                        std::vector<double>& b, const Element& e);
void stampLinearCircuit(const std::list<Element>& circuit, const CircuitIndex& index,
                        SparseMatrix& A, std::vector<double>& b);

MnaSystem generateMNA(const std::list<Element>& circuit);

DenseMatrix sparseToDense(const SparseMatrix& A);
double matrixValue(const SparseMatrix& A, int row, int col);
void printVariableOrder(const CircuitIndex& index);
void printDenseMna(const SparseMatrix& A, const std::vector<double>& b,
                   const std::vector<std::string>& variableNames);

#endif
