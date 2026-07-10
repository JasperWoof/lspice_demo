#ifndef LSPICE_LU_H
#define LSPICE_LU_H

#include <vector>

// 第一版 LU 先使用 dense 矩阵，方便对照公式学习。
// 后面接 MNA 时，可以先把 SparseMatrix 展开成 DenseMatrix 再调用这里。
using DenseMatrix = std::vector<std::vector<double>>;

// 保存 A = L * U 的分解结果。
//
// Doolittle:
//   L 的对角线为 1，主元在 U 的对角线上。
//
// Crout:
//   U 的对角线为 1，主元在 L 的对角线上。
struct LuFactorization {
    DenseMatrix L;
    DenseMatrix U;
    // rowPermutation[i] 表示分解后的第 i 行来自原矩阵的哪一行。
    // 不换行时，它就是 [0, 1, 2, ...]。
    std::vector<int> rowPermutation;
    // colPermutation[j] 表示分解后的第 j 列来自原矩阵的哪一列。
    // 不换列时，它就是 [0, 1, 2, ...]。
    std::vector<int> colPermutation;
    int rowSwapCount = 0;
    int colSwapCount = 0;
};

// Doolittle LU 分解，不做选主元。
// 如果遇到 0 或过小主元，会抛出 std::runtime_error。
LuFactorization decomposeDoolittle(const DenseMatrix& A);

// Crout LU 分解，不做选主元。
// 如果遇到 0 或过小主元，会抛出 std::runtime_error。
LuFactorization decomposeCrout(const DenseMatrix& A);

// Gauss row pivoting。
// 每一列从当前行到最后一行，选择绝对值最大的元素作为主元并只换行。
//
// 分解关系是：
//   P * A = L * U
//
// rowPermutation 保存 P 的效果。
// L 的对角线为 1，U 的对角线保存主元。
LuFactorization decomposeGaussRowPivoting(const DenseMatrix& A);

// Diagonal pivoting。
// 每一步在剩余子矩阵的对角元中选择绝对值最大的主元，
// 然后同步交换行和列，把这个对角元换到当前位置。
//
// 分解关系是：
//   P * A * Q = L * U
//
// rowPermutation 保存 P 的效果，colPermutation 保存 Q 的效果。
LuFactorization decomposeDoolittleDiagonalPivoting(const DenseMatrix& A);
LuFactorization decomposeCroutDiagonalPivoting(const DenseMatrix& A);

// 三角方程求解。
// 即使对角线是 1，也统一按普通公式除以对角元。
std::vector<double> solveLowerTriangular(const DenseMatrix& L,
                                         const std::vector<double>& b);
std::vector<double> solveUpperTriangular(const DenseMatrix& U,
                                         const std::vector<double>& y);

// 直接求解 A * x = b。
std::vector<double> solveByDoolittle(const DenseMatrix& A,
                                     const std::vector<double>& b);
std::vector<double> solveByCrout(const DenseMatrix& A,
                                 const std::vector<double>& b);

// Gauss row pivoting 直接求解。
std::vector<double> solveByGaussRowPivoting(const DenseMatrix& A,
                                            const std::vector<double>& b);

// Diagonal pivoting 直接求解。
std::vector<double> solveByDoolittleDiagonalPivoting(const DenseMatrix& A,
                                                     const std::vector<double>& b);
std::vector<double> solveByCroutDiagonalPivoting(const DenseMatrix& A,
                                                 const std::vector<double>& b);

#endif
