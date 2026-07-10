#include "lu.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

using namespace std;

// LU 模块分成两层：
//
//   1. decomposeXXX(A)
//      只负责把矩阵 A 分解成 L、U，以及可能出现的行/列置换。
//
//   2. solveByXXX(A, b)
//      先调用对应的 decomposeXXX(A)，再交给 solveFactoredSystem 统一求解。
//
// 这样不同算法只在“怎么分解”这里分开；
// 前代、后代、行置换、列恢复这些共同求解步骤只写一份。

namespace {

const double kPivotTolerance = 1e-12;

int matrixSize(const DenseMatrix& A) {
    return static_cast<int>(A.size());
}

void checkSquareMatrix(const DenseMatrix& A) {
    int n = matrixSize(A);
    for (int i = 0; i < n; i++) {
        if (static_cast<int>(A[i].size()) != n) {
            throw runtime_error("LU 分解要求输入矩阵是方阵");
        }
    }
}

void checkVectorSize(const vector<double>& v, int n, const string& name) {
    if (static_cast<int>(v.size()) != n) {
        throw runtime_error(name + " 的长度和矩阵维度不一致");
    }
}

DenseMatrix zeroMatrix(int n) {
    return DenseMatrix(n, vector<double>(n, 0.0));
}

//默认顺序
vector<int> identityPermutation(int n) {
    vector<int> permutation(n, 0);
    for (int i = 0; i < n; i++) {
        permutation[i] = i;
    }
    return permutation;
}

// 交换行后，原来的向量 b 也要跟着换顺序。
vector<double> applyRowPermutation(const vector<double>& b, const vector<int>& rowPermutation) {
    int n = static_cast<int>(rowPermutation.size());
    checkVectorSize(b, n, "b");

    vector<double> permuted(n, 0.0);
    for (int i = 0; i < n; i++) {
        permuted[i] = b[rowPermutation[i]];
    }
    return permuted;
}

// 交换列会使得输入x交换顺序
vector<double> restoreColumnPermutation(const vector<double>& z, const vector<int>& colPermutation) {
    int n = static_cast<int>(colPermutation.size());
    checkVectorSize(z, n, "z");

    vector<double> x(n, 0.0);
    for (int j = 0; j < n; j++) {
        x[colPermutation[j]] = z[j];
    }
    return x;
}

void checkPivot(double pivot, const string& message) {
    if (fabs(pivot) < kPivotTolerance) {
        throw runtime_error(message);
    }
}

// 行 pivot：交换工作矩阵的两行，并同步 L 中已完成的列。
//
// 每一步 Doolittle/Crout/Gauss 消元都维护着一个块 LU 等式：
//
//     P * A = [L11  0] [U11  U12]
//             [L21  I] [0     S ]
//
// 当在剩余矩阵 S 中做行交换 R 时，块等式要求 L21 也必须同步做同样的行交换：
//
//     S  → R * S
//     L21 → R * L21
//
// 否则左下块乘积 X*U11 不等于真实的 R*L21*U11，块等式被破坏。
//
// L21 是 L 中已经算完的前 completedColumns 列（当前消元步 k 之前的所有列）。
// 第 k 列及之后的列要么正在算、要么还没算，不能动——动了会破坏 L 的单位下三角结构。
// 所以这里只交换 L[a][j] <-> L[b][j] 对 j = 0 .. completedColumns-1。
void swapRowsForPivoting(DenseMatrix& work,
                         DenseMatrix& L,
                         vector<int>& rowPermutation,
                         int a,
                         int b,
                         int completedColumns) {
    if (a == b) {
        return;
    }
    
    swap(work[a], work[b]);
    swap(rowPermutation[a], rowPermutation[b]);

    for (int j = 0; j < completedColumns; j++) {
        swap(L[a][j], L[b][j]);
    }
}

// 列 pivot：交换工作矩阵的两列，并同步 U 中已完成的行。
//
// 做行列双 pivot 时，块等式扩展为：
//
//     P * A * Q = [L11  0] [U11  U12]
//                 [L21  I] [0     S ]
//
// 当在剩余矩阵 S 中做列交换 C 时，已算完的 U12 块也要同步换列：
//
//     S   → S * C
//     U12 → U12 * C
//
// 否则右上块乘积 L11*U12 中的列顺序和新 S 的列顺序不一致。
//
// U12 是 U 中已经算完的前 completedRows 行（通常是当前消元步 k 之前的所有行）。
// 第 k 行及之后还没有算，不需要同步。
// computedRows 为 nullptr 表示没有已完成的 U 行（例如 Gauss 只做行 pivot）。
void swapColumnsForPivoting(DenseMatrix& work,
                            vector<int>& colPermutation,
                            int a,
                            int b,
                            DenseMatrix* computedRows = nullptr,
                            int completedRows = 0) {
    if (a == b) {
        return;
    }

    int n = matrixSize(work);
    for (int i = 0; i < n; i++) {
        swap(work[i][a], work[i][b]);
    }
    swap(colPermutation[a], colPermutation[b]);

    if (computedRows != nullptr) {
        for (int i = 0; i < completedRows; i++) {
            swap((*computedRows)[i][a], (*computedRows)[i][b]);
        }
    }
}

} // namespace

LuFactorization decomposeDoolittle(const DenseMatrix& A) {
    checkSquareMatrix(A);
    int n = matrixSize(A);

    DenseMatrix L = zeroMatrix(n);
    DenseMatrix U = zeroMatrix(n);

    // Doolittle 约定：L 的对角线固定为 1。
    for (int i = 0; i < n; i++) {
        L[i][i] = 1.0;
    }

    for (int k = 0; k < n; k++) {
        // 先算 U 的第 k 行：
        //
        //   U(k,j) = A(k,j) - sum_{p=0}^{k-1} L(k,p) * U(p,j)
        //
        // 这里的 sum 是“以前轮次已经解释过的贡献”。
        for (int j = k; j < n; j++) {
            double sum = 0.0;
            for (int p = 0; p < k; p++) {
                sum += L[k][p] * U[p][j];
            }
            U[k][j] = A[k][j] - sum;
        }

        checkPivot(U[k][k], "Doolittle LU 遇到 0 主元，当前版本不做换行");

        // 再算 L 的第 k 列：
        //
        //   L(i,k) = (A(i,k) - sum_{p=0}^{k-1} L(i,p) * U(p,k)) / U(k,k)
        //
        // 因为 Doolittle 的主元在 U(k,k) 上，所以这里要除以 U(k,k)。
        for (int i = k + 1; i < n; i++) {
            double sum = 0.0;
            for (int p = 0; p < k; p++) {
                sum += L[i][p] * U[p][k];
            }
            L[i][k] = (A[i][k] - sum) / U[k][k];
        }
    }

    return {L, U, identityPermutation(n), identityPermutation(n), 0, 0};
}

LuFactorization decomposeCrout(const DenseMatrix& A) {
    checkSquareMatrix(A);
    int n = matrixSize(A);

    DenseMatrix L = zeroMatrix(n);
    DenseMatrix U = zeroMatrix(n);

    // Crout 约定：U 的对角线固定为 1。
    for (int i = 0; i < n; i++) {
        U[i][i] = 1.0;
    }

    for (int j = 0; j < n; j++) {
        // 先算 L 的第 j 列：
        //
        //   L(i,j) = A(i,j) - sum_{p=0}^{j-1} L(i,p) * U(p,j)
        //
        // 因为 Crout 的主元在 L(j,j) 上，所以 L 的列先算出来。
        for (int i = j; i < n; i++) {
            double sum = 0.0;
            for (int p = 0; p < j; p++) {
                sum += L[i][p] * U[p][j];
            }
            L[i][j] = A[i][j] - sum;
        }

        checkPivot(L[j][j], "Crout LU 遇到 0 主元，当前版本不做换行");

        // 再算 U 的第 j 行：
        //
        //   U(j,k) = (A(j,k) - sum_{p=0}^{j-1} L(j,p) * U(p,k)) / L(j,j)
        //
        // 因为 Crout 的 U(j,j) 固定为 1，所以这里只算 j 右边的元素。
        for (int k = j + 1; k < n; k++) {
            double sum = 0.0;
            for (int p = 0; p < j; p++) {
                sum += L[j][p] * U[p][k];
            }
            U[j][k] = (A[j][k] - sum) / L[j][j];
        }
    }

    return {L, U, identityPermutation(n), identityPermutation(n), 0, 0};
}

LuFactorization decomposeGaussRowPivoting(const DenseMatrix& A) {
    checkSquareMatrix(A);
    int n = matrixSize(A);

    // 教学版写法：L 和 U 分开存。
    // U 从 A 拷贝而来，后续会被高斯消元逐步变成上三角矩阵。
    // L 单独保存每一步的消元乘子。
    DenseMatrix U = A;
    DenseMatrix L = zeroMatrix(n);
    vector<int> rowPermutation = identityPermutation(n);
    int rowSwapCount = 0;

    for (int i = 0; i < n; i++) {
        L[i][i] = 1.0;
    }

    for (int k = 0; k < n; k++) {
        // Gauss row pivoting:
        // 在第 k 列，从第 k 行到最后一行找绝对值最大的元素作为主元。
        int pivotRow = k;
        double pivotAbs = fabs(U[k][k]);
        for (int i = k + 1; i < n; i++) {
            double candidateAbs = fabs(U[i][k]);
            if (candidateAbs > pivotAbs) {
                pivotAbs = candidateAbs;
                pivotRow = i;
            }
        }

        checkPivot(U[pivotRow][k], "Gauss row pivoting 找不到可用主元");

        if (pivotRow != k) {
            // 如果已经完成了前 k 列的消元，那么 L 的这些列也跟着行交换。
            // 只交换 0..k-1 列，不能交换 L 的整行，否则会破坏 L 的单位下三角结构。
            swapRowsForPivoting(U, L, rowPermutation, pivotRow, k, k);
            rowSwapCount++;
        }

        // 高斯消元更新。
        // multiplier 是第 i 行要减去多少倍的第 k 行。
        // L(i,k) 单独保存这个 multiplier。
        // U(i,k) 这里明确写成 0，表示这一列下面已经被消掉。
        for (int i = k + 1; i < n; i++) {
            double multiplier = U[i][k] / U[k][k];
            L[i][k] = multiplier;
            for (int j = k + 1; j < n; j++) {
                U[i][j] -= multiplier * U[k][j];
            }
            U[i][k] = 0.0;
        }
    }

    return {L, U, rowPermutation, identityPermutation(n), rowSwapCount, 0};
}

LuFactorization decomposeDoolittleDiagonalPivoting(const DenseMatrix& A) {
    checkSquareMatrix(A);
    int n = matrixSize(A);

    // 教学版写法：L 和 U 分开存。
    // U 负责保存被消元后的上三角矩阵。
    // L 负责保存每一步消元乘子。
    DenseMatrix U = A;
    DenseMatrix L = zeroMatrix(n);
    vector<int> rowPermutation = identityPermutation(n);
    vector<int> colPermutation = identityPermutation(n);
    int rowSwapCount = 0;
    int colSwapCount = 0;

    for (int i = 0; i < n; i++) {
        L[i][i] = 1.0;
    }

    for (int k = 0; k < n; k++) {
        // diagonal pivoting:
        // 在剩余子矩阵的对角元 U(p,p), p >= k 中找绝对值最大的主元。
        int pivotIndex = k;
        double pivotAbs = fabs(U[k][k]);
        for (int p = k + 1; p < n; p++) {
            double candidateAbs = fabs(U[p][p]);
            if (candidateAbs > pivotAbs) {
                pivotAbs = candidateAbs;
                pivotIndex = p;
            }
        }

        checkPivot(U[pivotIndex][pivotIndex],
                   "Doolittle diagonal pivoting 找不到可用对角主元");

        if (pivotIndex != k) {
            // 已经算完的 L 的前 k 列代表已完成的消元历史。
            // 行交换以后，这些历史乘子也要跟着对应方程移动。
            swapRowsForPivoting(U, L, rowPermutation, pivotIndex, k, k);
            rowSwapCount++;

            swapColumnsForPivoting(U, colPermutation, pivotIndex, k);
            colSwapCount++;
        }

        // 消元更新。
        // U(i,k) 会明确写成 0。
        // L(i,k) 单独保存消元乘子。
        for (int i = k + 1; i < n; i++) {
            double multiplier = U[i][k] / U[k][k];
            L[i][k] = multiplier;
            for (int j = k + 1; j < n; j++) {
                U[i][j] -= multiplier * U[k][j];
            }
            U[i][k] = 0.0;
        }
    }

    return {L, U, rowPermutation, colPermutation, rowSwapCount, colSwapCount};
}

LuFactorization decomposeCroutDiagonalPivoting(const DenseMatrix& A) {
    checkSquareMatrix(A);
    int n = matrixSize(A);

    // 教学版 Crout diagonal pivoting。
    //
    // M 是工作矩阵，保存“还没有被前面几轮解释掉的剩余部分”。
    // 数学上它就是每一步更新后的剩余子矩阵。
    //
    // Crout 约定：
    //   U 的对角线固定为 1
    //   L 的对角线保存主元
    DenseMatrix M = A;
    DenseMatrix L = zeroMatrix(n);
    DenseMatrix U = zeroMatrix(n);
    vector<int> rowPermutation = identityPermutation(n);
    vector<int> colPermutation = identityPermutation(n);
    int rowSwapCount = 0;
    int colSwapCount = 0;

    for (int i = 0; i < n; i++) {
        U[i][i] = 1.0;
    }

    for (int k = 0; k < n; k++) {
        // diagonal pivoting:
        // 在当前剩余矩阵 M 的对角元 M(p,p), p >= k 中找绝对值最大的主元。
        int pivotIndex = k;
        double pivotAbs = fabs(M[k][k]);
        for (int p = k + 1; p < n; p++) {
            double candidateAbs = fabs(M[p][p]);
            if (candidateAbs > pivotAbs) {
                pivotAbs = candidateAbs;
                pivotIndex = p;
            }
        }

        checkPivot(M[pivotIndex][pivotIndex],
                   "Crout diagonal pivoting 找不到可用对角主元");

        if (pivotIndex != k) {
            // 已经算完的 L 的前 k 列代表旧的消元历史。
            // 行交换以后，这些历史乘子也必须跟着方程移动。
            swapRowsForPivoting(M, L, rowPermutation, pivotIndex, k, k);
            rowSwapCount++;

            // 已经算完的 U 的前 k 行里，可能有第 k 列和 pivotIndex 列的系数。
            // 换列以后，这些旧系数也要跟着未知量顺序移动。
            swapColumnsForPivoting(M, colPermutation, pivotIndex, k, &U, k);
            colSwapCount++;
        }

        // Crout 先生成 L 的第 k 列。
        // 因为 U(k,k) 固定为 1，所以 L(i,k) 就是当前剩余矩阵的第 k 列。
        for (int i = k; i < n; i++) {
            L[i][k] = M[i][k];
        }

        checkPivot(L[k][k], "Crout diagonal pivoting 遇到 0 主元");

        // 再生成 U 的第 k 行。
        // U(k,k) 已经固定为 1，所以这里只算右边的元素。
        for (int j = k + 1; j < n; j++) {
            U[k][j] = M[k][j] / L[k][k];
        }

        // 用刚得到的 L 第 k 列和 U 第 k 行，更新右下角剩余矩阵。
        //
        // M(i,j) -= L(i,k) * U(k,j)
        //
        // 更新后，下一轮看到的 M(p,p) 就是新的剩余对角元，
        // 所以下一轮可以继续按对角元选主元。
        for (int i = k + 1; i < n; i++) {
            for (int j = k + 1; j < n; j++) {
                M[i][j] -= L[i][k] * U[k][j];
            }
        }
    }

    return {L, U, rowPermutation, colPermutation, rowSwapCount, colSwapCount};
}

vector<double> solveLowerTriangular(const DenseMatrix& L, const vector<double>& b) {
    checkSquareMatrix(L);
    int n = matrixSize(L);
    checkVectorSize(b, n, "b");

    vector<double> y(n, 0.0);

    // 前代：从第 0 行往下算。
    //
    //   y[i] = (b[i] - sum_{j=0}^{i-1} L(i,j) * y[j]) / L(i,i)
    //
    // 如果 L(i,i) 正好是 1，这个除法自然不会改变结果。
    for (int i = 0; i < n; i++) {
        double sum = 0.0;
        for (int j = 0; j < i; j++) {
            sum += L[i][j] * y[j];
        }

        checkPivot(L[i][i], "下三角求解遇到 0 对角元");
        y[i] = (b[i] - sum) / L[i][i];
    }

    return y;
}

vector<double> solveUpperTriangular(const DenseMatrix& U, const vector<double>& y) {
    checkSquareMatrix(U);
    int n = matrixSize(U);
    checkVectorSize(y, n, "y");

    vector<double> x(n, 0.0);

    // 后代：从最后一行往上算。
    //
    //   x[i] = (y[i] - sum_{j=i+1}^{n-1} U(i,j) * x[j]) / U(i,i)
    //
    // 如果 U(i,i) 正好是 1，这个除法自然不会改变结果。
    for (int i = n - 1; i >= 0; i--) {
        double sum = 0.0;
        for (int j = i + 1; j < n; j++) {
            sum += U[i][j] * x[j];
        }

        checkPivot(U[i][i], "上三角求解遇到 0 对角元");
        x[i] = (y[i] - sum) / U[i][i];
    }

    return x;
}

namespace {

vector<double> solveFactoredSystem(const LuFactorization& lu, const vector<double>& b) {
    // 统一求解已经分解好的线性方程。
    //
    // decomposeXXX 返回的 LuFactorization 统一按下面的关系理解：
    //
    //     P * A * Q = L * U
    //
    // 这里 P 是行置换，Q 是列置换。
    //
    // 原方程是：
    //
    //     A * x = b
    //
    // 左边乘 P：
    //
    //     P * A * x = P * b
    //
    // 又因为 P*A*Q = L*U，所以可以把变量顺序也换成 z：
    //
    //     L * U * z = P * b
    //
    // 求解流程就是：
    //
    //     1. pb = P*b
    //     2. 解 L*y = pb
    //     3. 解 U*z = y
    //     4. 根据 Q 把 z 恢复成原变量顺序 x
    //
    // 不换行/不换列时，rowPermutation 和 colPermutation 都是 identity，
    // 所以下面这套流程同样适用于普通 Doolittle / Crout。
    vector<double> pb = applyRowPermutation(b, lu.rowPermutation);
    vector<double> y = solveLowerTriangular(lu.L, pb);
    vector<double> z = solveUpperTriangular(lu.U, y);
    return restoreColumnPermutation(z, lu.colPermutation);
}

} // namespace

vector<double> solveByDoolittle(const DenseMatrix& A, const vector<double>& b) {
    return solveFactoredSystem(decomposeDoolittle(A), b);
}

vector<double> solveByCrout(const DenseMatrix& A, const vector<double>& b) {
    return solveFactoredSystem(decomposeCrout(A), b);
}

vector<double> solveByGaussRowPivoting(const DenseMatrix& A, const vector<double>& b) {
    return solveFactoredSystem(decomposeGaussRowPivoting(A), b);
}

vector<double> solveByDoolittleDiagonalPivoting(const DenseMatrix& A, const vector<double>& b) {
    return solveFactoredSystem(decomposeDoolittleDiagonalPivoting(A), b);
}

vector<double> solveByCroutDiagonalPivoting(const DenseMatrix& A, const vector<double>& b) {
    return solveFactoredSystem(decomposeCroutDiagonalPivoting(A), b);
}

#ifdef LU_TEST_MAIN
namespace {

void printMatrix(const string& name, const DenseMatrix& A) {
    cout << name << endl;
    for (const vector<double>& row : A) {
        for (double value : row) {
            cout << setw(12) << setprecision(6) << value;
        }
        cout << endl;
    }
}

void printVector(const string& name, const vector<double>& v) {
    cout << name << endl;
    for (size_t i = 0; i < v.size(); i++) {
        cout << "  x[" << i << "] = " << setprecision(10) << v[i] << endl;
    }
}

void printPermutation(const string& name, const vector<int>& permutation, const string& kind) {
    cout << name << endl;
    for (size_t i = 0; i < permutation.size(); i++) {
        cout << "  " << kind << " " << i << " <- original " << kind << " " << permutation[i] << endl;
    }
}

} // namespace

// 测试入口：
// 只在编译时加 -DLU_TEST_MAIN 才会启用。
// 这和 parse.cpp / mna.cpp 的测试 main 风格一致。
int main() {
    DenseMatrix A = {
        {2.0, -1.0, 1.0},
        {3.0, 3.0, 9.0},
        {3.0, 3.0, 5.0}
    };
    vector<double> b = {2.0, -1.0, 4.0};

    try {
        LuFactorization doolittle = decomposeDoolittle(A);
        printMatrix("--- Doolittle L ---", doolittle.L);
        printMatrix("--- Doolittle U ---", doolittle.U);
        printVector("--- Doolittle solution ---", solveByDoolittle(A, b));

        LuFactorization crout = decomposeCrout(A);
        printMatrix("\n--- Crout L ---", crout.L);
        printMatrix("--- Crout U ---", crout.U);
        printVector("--- Crout solution ---", solveByCrout(A, b));

        DenseMatrix pivotA = {
            {0.0, 2.0, 1.0},
            {1.0, 1.0, 0.0},
            {2.0, 0.0, 1.0}
        };
        vector<double> pivotB = {1.0, 2.0, 3.0};

        LuFactorization rowPivotLu = decomposeGaussRowPivoting(pivotA);
        printPermutation("\n--- Gauss row pivoting row permutation ---",
                         rowPivotLu.rowPermutation, "row");
        printMatrix("--- Gauss row pivoting L ---", rowPivotLu.L);
        printMatrix("--- Gauss row pivoting U ---", rowPivotLu.U);
        printVector("--- Gauss row pivoting solution ---",
                    solveByGaussRowPivoting(pivotA, pivotB));

        LuFactorization diagonalPivotLu = decomposeDoolittleDiagonalPivoting(pivotA);
        printPermutation("\n--- Doolittle diagonal pivoting row permutation ---",
                         diagonalPivotLu.rowPermutation, "row");
        printPermutation("--- Doolittle diagonal pivoting col permutation ---",
                         diagonalPivotLu.colPermutation, "col");
        printMatrix("--- Doolittle diagonal pivoting L ---", diagonalPivotLu.L);
        printMatrix("--- Doolittle diagonal pivoting U ---", diagonalPivotLu.U);
        printVector("--- Doolittle diagonal pivoting solution ---",
                    solveByDoolittleDiagonalPivoting(pivotA, pivotB));

        LuFactorization croutDiagonalPivotLu = decomposeCroutDiagonalPivoting(pivotA);
        printPermutation("\n--- Crout diagonal pivoting row permutation ---",
                         croutDiagonalPivotLu.rowPermutation, "row");
        printPermutation("--- Crout diagonal pivoting col permutation ---",
                         croutDiagonalPivotLu.colPermutation, "col");
        printMatrix("--- Crout diagonal pivoting L ---", croutDiagonalPivotLu.L);
        printMatrix("--- Crout diagonal pivoting U ---", croutDiagonalPivotLu.U);
        printVector("--- Crout diagonal pivoting solution ---",
                    solveByCroutDiagonalPivoting(pivotA, pivotB));
    } catch (const exception& ex) {
        cerr << "LU 测试失败: " << ex.what() << endl;
        return 1;
    }

    return 0;
}
#endif
