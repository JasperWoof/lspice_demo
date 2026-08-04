#ifndef LSPICE_SPARSE_LU_H
#define LSPICE_SPARSE_LU_H

#include <memory>
#include <vector>

#include "../mna/inc/mna.h"

// KLU 的 symbolic 阶段负责 BTF + fill-reducing ordering；numeric 阶段负责
// 数值 LU 与带对角偏好的 partial pivoting。这里的接口只接受 MNA 导出的 CSC。
enum class SparseLuOrdering {
    Amd,
    Colamd
};

struct SparseLuOptions {
    bool useBlockTriangularForm = true;
    SparseLuOrdering ordering = SparseLuOrdering::Amd;

    // KLU row scaling: 0 = none, 1 = row sum, 2 = row max.
    int rowScaling = 2;

    // KLU 的对角主元偏好阈值。更大的值更偏好数值更大的列主元；
    // 0.001 是 KLU 默认值。
    double pivotTolerance = 0.001;
    bool haltIfSingular = true;
};

// 保存一次固定 CSC pattern 的 KLU symbolic/numeric 分解。
// analyze 接收结构（colPtr/rowIndex）且在 topology 不变时只调用一次；
// 每轮 factorize 只接收同一 pattern 的 values，并重新调用 KLU factor，
// 让 KLU 按本轮数值重新选择 pivot。这里刻意不走 klu_refactor。
class SparseLuFactorization {
public:
    SparseLuFactorization();
    ~SparseLuFactorization();

    SparseLuFactorization(const SparseLuFactorization&) = delete;
    SparseLuFactorization& operator=(const SparseLuFactorization&) = delete;
    SparseLuFactorization(SparseLuFactorization&&) noexcept;
    SparseLuFactorization& operator=(SparseLuFactorization&&) noexcept;

    void analyze(const CscMatrix& matrix,
                 const SparseLuOptions& options = {});
    void factorize(const std::vector<double>& values);
    // 链表 MNA 每轮压缩后调用此 overload；它确认 CSC structure 没有变化，
    // 再取对应 values 做数值分解。
    void factorize(const CscMatrix& matrix);
    std::vector<double> solve(const std::vector<double>& rhs) const;

    // 返回当前 KLU 数值分解对应矩阵行列式的符号；0 表示奇异。
    int determinantSign() const;

    bool hasSymbolicAnalysis() const;
    bool hasNumericFactorization() const;
    int dimension() const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

#endif
