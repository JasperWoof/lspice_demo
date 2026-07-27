#include "homotopy.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

#include "lu.h"

using namespace std;

namespace {

double dotProduct(const vector<double>& a, const vector<double>& b) {
    if (a.size() != b.size()) {
        throw runtime_error("向量点积长度不一致");
    }

    double sum = 0.0;
    for (size_t i = 0; i < a.size(); i++) {
        sum += a[i] * b[i];
    }
    return sum;
}

double vectorNorm(const vector<double>& values) {
    return sqrt(dotProduct(values, values));
}

// Ax
vector<double> sparseMatVec(const SparseMatrix& A, const vector<double>& x) {
    if (x.size() != static_cast<size_t>(A.n)) {
        throw runtime_error("稀疏矩阵乘向量时维度不一致");
    }

    vector<double> result(x.size(), 0.0);
    for (int row = 0; row < A.n; row++) {
        for (MatrixEntry* entry = A.rowHead[row];
             entry != nullptr; entry = entry->next) {
            result[static_cast<size_t>(row)] +=
                entry->value * x[static_cast<size_t>(entry->col)];
        }
    }
    return result;
}

MnaSystem generateTargetSystem(const DcConvergenceProblem& problem,
                               const vector<double>& x) {
    // homotopy学习笔记里的 f(x) 是原始 DC 方程残差。
    // 因此这里固定使用目标电路：sourceScale=1，不使用临时 gmin override。
    NonlinearMnaOptions mnaOptions = problem.mnaOptions;
    mnaOptions.sourceScale = 1.0;
    mnaOptions.junctionGminOverride = -1.0;

    return generateNonlinearMnaForIteration(problem.circuit, problem.index,
                                            problem.models, x, mnaOptions);
}

vector<int> buildHomotopyRowOrder(const DcConvergenceProblem& problem) {
    int n = static_cast<int>(problem.index.variableNames.size());
    vector<int> rowOrder(static_cast<size_t>(n), 0);
    for (int i = 0; i < n; i++) {
        rowOrder[static_cast<size_t>(i)] = i;
    }

    // SFU/weg 对照实验里的行重排规则：
    // 对每个独立电压源，找一个非地端节点，把该节点的 KCL 行和
    // 电压源支路电流对应的约束行交换。
    //
    // 注意：这不是 modified FP homotopy 理论里必须的 MNA 结构，
    // 而是为了复现 SFU 手写 equation.m 的方程行顺序。
    for (const Element& e : problem.circuit) {
        if (e.type != 'V' || e.nodes.size() < 2) {
            continue;
        }

        int nodeRow = nodeOf(problem.index, e, 0);
        if (nodeRow < 0) {
            nodeRow = nodeOf(problem.index, e, 1);
        }
        if (nodeRow < 0) {
            continue;
        }

        int branchRow = lookupBranchIndex(problem.index, e.name);
        swap(rowOrder[static_cast<size_t>(nodeRow)],
             rowOrder[static_cast<size_t>(branchRow)]);
    }

    return rowOrder;
}

vector<double> reorderVectorRows(const vector<double>& values,
                                 const vector<int>& rowOrder) {
    if (values.size() != rowOrder.size()) {
        throw runtime_error("homotopy 行重排向量维度不一致");
    }

    vector<double> ordered(values.size(), 0.0);
    for (size_t row = 0; row < rowOrder.size(); row++) {
        ordered[row] = values[static_cast<size_t>(rowOrder[row])];
    }
    return ordered;
}

SparseMatrix reorderSparseRows(const SparseMatrix& matrix,
                               const vector<int>& rowOrder) {
    if (matrix.n != static_cast<int>(rowOrder.size())) {
        throw runtime_error("homotopy 行重排矩阵维度不一致");
    }

    SparseMatrix ordered(matrix.n);
    for (int row = 0; row < matrix.n; row++) {
        int sourceRow = rowOrder[static_cast<size_t>(row)];
        for (MatrixEntry* entry = matrix.rowHead[sourceRow];
             entry != nullptr; entry = entry->next) {
            addToMatrix(ordered, row, entry->col, entry->value);
        }
    }
    return ordered;
}

SparseMatrix reorderSparseRowsAndColumns(const SparseMatrix& matrix,
                                          const vector<int>& rowOrder) {
    if (matrix.n != static_cast<int>(rowOrder.size())) {
        throw runtime_error("homotopy 行列重排矩阵维度不一致");
    }

    // rowOrder[newIndex] = oldIndex。
    // 行列同时重排对应 A_new = P * A_old * P^T：
    //
    //     A_new(newRow, newCol)
    //       = A_old(rowOrder[newRow], rowOrder[newCol])
    //
    // 这样对角矩阵重排后仍然是对角矩阵。这里特别用于 homotopy 的
    // A_h，因为 A_h 本来就是 fixed-point 辅助方程的 diagonal G/A。
    vector<int> oldToNew(rowOrder.size(), 0);
    for (size_t newIndex = 0; newIndex < rowOrder.size(); newIndex++) {
        oldToNew[static_cast<size_t>(rowOrder[newIndex])] =
            static_cast<int>(newIndex);
    }

    SparseMatrix ordered(matrix.n);
    for (int newRow = 0; newRow < matrix.n; newRow++) {
        int oldRow = rowOrder[static_cast<size_t>(newRow)];
        for (MatrixEntry* entry = matrix.rowHead[oldRow];
             entry != nullptr; entry = entry->next) {
            int newCol = oldToNew[static_cast<size_t>(entry->col)];
            addToMatrix(ordered, newRow, newCol, entry->value);
        }
    }
    return ordered;
}

DenseMatrix buildAugmentedMatrix(const SparseMatrix& jacobianX,
                                 const vector<double>& jacobianT,
                                 const vector<double>& lastRow) {
    // arclength学习笔记里的曲线变量是 z=[x;t]。
    // 对 homotopy 曲线 h(x,t)=0 来说，h 对 z 的 Jacobian 是：
    //
    //     h_z = [ h_x  h_t ]
    //
    // 其中 h_x = dh/dx，h_t = dh/dt。
    //
    // 但 h(x,t)=0 只有 n 个方程，而 z 有 n+1 个未知量，所以
    // arclength 方法会额外补一行约束。这个函数把下面这个
    // 增广 Jacobian 拼成 dense 方阵：
    //
    //     [ h_x   h_t ]
    //     [ lastRow   ]
    //
    // lastRow 的具体含义由 arclength 阶段决定：
    //   1. 求切向量时，lastRow=q_old^T，解
    //        [h_x h_t; q_old^T] q = [0; 1]
    //   2. corrector Newton 时，lastRow=q_k^T，解
    //        [h_x h_t; q_k^T] Delta z
    //        = -[h(z); q_k^T (z - z_pred)]
    int n = jacobianX.n;
    // jacobianT 是右侧新增的 t 列，必须和 h 的 n 个方程一一对应；
    // lastRow 是底部新增的约束行，宽度必须覆盖 x 的 n 列和 t 的 1 列。
    if (jacobianT.size() != static_cast<size_t>(n) ||
        lastRow.size() != static_cast<size_t>(n + 1)) {
        throw runtime_error("homotopy 增广矩阵维度不一致");
    }

    // 这个拼装函数被两个 arclength 阶段共用：
    //   section 14 生成切线 q 的线性方程；
    //   section 13 生成 corrector Newton 每一步的线性方程。
    // 两者左上角都是 [h_x h_t]，只是在最后一行 lastRow 的含义不同。
    // 先建一个 (n+1) x (n+1) 的全零矩阵：
    //
    //     前 n 行     -> h 的线性化方程
    //     第 n 行     -> arclength 额外约束
    //     前 n 列     -> x 方向的未知量
    //     第 n 列     -> t 方向的未知量
    DenseMatrix matrix(n + 1, vector<double>(n + 1, 0.0));
    for (int row = 0; row < n; row++) {
        // jacobianX 是稀疏矩阵，逐行遍历非零元，把 h_x 块填到
        // 增广矩阵左上角的 n x n 区域。
        for (MatrixEntry* entry = jacobianX.rowHead[row];
             entry != nullptr; entry = entry->next) {
            matrix[static_cast<size_t>(row)]
                  [static_cast<size_t>(entry->col)] = entry->value;
        }

        // jacobianT 是 h_t 列，放在每个 h 方程的最后一列。
        matrix[static_cast<size_t>(row)][static_cast<size_t>(n)] =
            jacobianT[static_cast<size_t>(row)];
    }

    // 最后一整行放 arclength 补上的约束：
    // 求切向量时是 q_old^T；corrector 时是 q_k^T。
    matrix[static_cast<size_t>(n)] = lastRow;
    return matrix;
}

//产生z变量；z=[x;t]
vector<double> makeZ(const vector<double>& x, double t) {
    vector<double> z = x;
    z.push_back(t);
    return z;
}

vector<double> xFromZ(const vector<double>& z) {
    if (z.empty()) {
        throw runtime_error("homotopy z 向量为空");
    }
    return vector<double>(z.begin(), z.end() - 1);
}

double tFromZ(const vector<double>& z) {
    if (z.empty()) {
        throw runtime_error("homotopy z 向量为空");
    }
    return z.back();
}

void addConvergenceAttempt(DcConvergenceResult& total,
                           const DcConvergenceResult& attempt) {
    total.iterations += attempt.iterations;
    total.maxUpdate = attempt.maxUpdate;
    total.residualNorm = attempt.residualNorm;
    total.solution = attempt.solution;
    total.errorMessage = attempt.errorMessage;
}

// 使用组合容差判断两个解是否重复：
//   ||diff|| <= tolerance * max(1.0, ||candidate||, ||record||)
// 当解的幅值较大（> 1V）时，scale 取较大幅值，等价于相对容差；
// 当两个解都很小（< 1V）时，scale = 1，退化为绝对容差，避免小信号
// 时相对误差爆炸或除以零。
bool isDuplicateSolution(const vector<HomotopySolutionRecord>& records,
                         const vector<double>& candidate,
                         double tolerance) {
    double candidateScale = max(1.0, vectorNorm(candidate));
    for (const HomotopySolutionRecord& record : records) {
        if (record.solution.size() != candidate.size()) {
            continue;
        }

        vector<double> diff(candidate.size(), 0.0);
        for (size_t i = 0; i < candidate.size(); i++) {
            diff[i] = candidate[i] - record.solution[i];
        }

        double scale = max(candidateScale, max(1.0, vectorNorm(record.solution)));
        if (vectorNorm(diff) <= tolerance * scale) {
            return true;
        }
    }
    return false;
}

// 只适用于gauss pivoting消元的行列式正负号判别法
int determinantSignFromGaussRowPivoting(const DenseMatrix& matrix) {
    LuFactorization lu = decomposeGaussRowPivoting(matrix);

    int sign = (lu.rowSwapCount % 2 == 0) ? 1 : -1;
    for (size_t i = 0; i < lu.U.size(); i++) {
        double pivot = lu.U[i][i];
        if (pivot == 0.0) {
            return 0;
        }
        if (pivot < 0.0) {
            sign = -sign;
        }
    }
    return sign;
}

} // namespace

// ============================================================
// Homotopy 方程构造
// 默认采用 SFU/Matlab 风格的 row-reordered fixed-point homotopy：
//
//     h(x,t) = t * P*f(x) + (1 - t) * I * (x - x0)
//
// 其中 P 是 buildHomotopyRowOrder 给出的电压源相关方程行重排。
// ============================================================

SparseMatrix buildHomotopyA(const CircuitIndex& index) {
    // A_h = I。
    // 对应 MC 坐标下把 [F_gE; F_gg; F_E] 重排为
    // [F_E; F_gg; F_gE] 后使用普通 fixed-point homotopy。
    // 这里不再乘 1e-3，也不再使用 modified FP 的 +/- 对角符号。
    int n = static_cast<int>(index.variableNames.size());
    SparseMatrix homotopyA(n);
    for (int i = 0; i < n; i++) {
        addToMatrix(homotopyA, i, i, 1.0);
    }
    return homotopyA;
}

// 迭代中根据当前x和t计算残差向量h(x,t)。
vector<double> evalHomotopyResidual(const DcConvergenceProblem& problem,
                                    const SparseMatrix& homotopyA,
                                    const vector<double>& x0,
                                    const vector<double>& x,
                                    double t) {
    // homotopy 残差：
    //
    //     h(x,t) = t * f(x) + (1 - t) * A_h * (x - x0)
    //
    // f(x) 由当前 x 下的 companion MNA 给出：f(x)=A*x-b。
    // 非线性求解笔记 section 5 里，companion model 的 Ieq/cdreq
    // 等常数修正项会 stamp 到 RHS b；矩阵 A 只包含线性元件和
    // g_D、gm、gds 等导数 stamp，所以 A 依然是本轮 Jacobian。
    //
    // 直观理解：companion stamp 是在当前 x 附近给非线性器件做
    // 切线/切平面模型。Ieq/cdreq 的作用就是把这条线性化模型
    // 平移到经过当前切点；所以只要 A、b 和 x 来自同一个 stamp 点，
    // A*x-b 就会回到原始非线性残差 f(x)。如果用旧点 stamp 出来的
    // A、b 去乘新点 x，就只是线性近似残差，不是真实 f(x)。
    MnaSystem system = generateTargetSystem(problem, x);
    vector<int> rowOrder = buildHomotopyRowOrder(problem);
    vector<double> f =
        reorderVectorRows(computeMnaResidual(system, x), rowOrder);
    SparseMatrix orderedHomotopyA =
        reorderSparseRowsAndColumns(homotopyA, rowOrder);

    // 线性辅助项 A_h * (x - x0)，其中 x0 是 t=0 时的起点。
    vector<double> deltaX(x.size(), 0.0);
    for (size_t i = 0; i < x.size(); i++) {
        deltaX[i] = x[i] - x0[i];
    }
    // A_h*(x-x0) 
    vector<double> linear = sparseMatVec(orderedHomotopyA, deltaX);

    vector<double> residual(x.size(), 0.0);
    for (size_t i = 0; i < x.size(); i++) {
        residual[i] = t * f[i] + (1.0 - t) * linear[i];
    }
    return residual;
}

SparseMatrix evalHomotopyJacobianX(const DcConvergenceProblem& problem,
                                   const SparseMatrix& homotopyA,
                                   const vector<double>& x,
                                   double t) {
    // 对 x 求偏导：
    //
    //     h_x = dh/dx = t * df/dx + (1 - t) * A_h
    //
    // 当前 companion MNA 的 system.A 就是本轮 Jacobian df/dx。
    // Ieq/cdreq 等常数修正项已经进入 RHS system.b，不进入 A；
    // 它们参与残差 f(x)=A*x-b，但对 x 的偏导为 0。（b项不参与偏导）
    MnaSystem system = generateTargetSystem(problem, x);
    vector<int> rowOrder = buildHomotopyRowOrder(problem);
    SparseMatrix targetJacobian = reorderSparseRows(system.A, rowOrder);
    SparseMatrix orderedHomotopyA =
        reorderSparseRowsAndColumns(homotopyA, rowOrder);
    SparseMatrix jacobian(system.A.n);

    for (int row = 0; row < targetJacobian.n; row++) {
        for (MatrixEntry* entry = targetJacobian.rowHead[row];
             entry != nullptr; entry = entry->next) {
            addToMatrix(jacobian, row, entry->col, t * entry->value);
        }
    }

    for (int row = 0; row < orderedHomotopyA.n; row++) {
        for (MatrixEntry* entry = orderedHomotopyA.rowHead[row];
             entry != nullptr; entry = entry->next) {
            addToMatrix(jacobian, row, entry->col,
                        (1.0 - t) * entry->value);
        }
    }

    return jacobian;
}

vector<double> evalHomotopyJacobianT(const DcConvergenceProblem& problem,
                                     const SparseMatrix& homotopyA,
                                     const vector<double>& x0,
                                     const vector<double>& x) {
    // 对 t 求偏导：
    //
    //     h_t = dh/dt = f(x) - A_h * (x - x0)
    //
    // 这里 h_t 是 n x 1 列向量，代码里用 vector<double> 保存。
    MnaSystem system = generateTargetSystem(problem, x);
    // f=Ax-b
    vector<int> rowOrder = buildHomotopyRowOrder(problem);
    vector<double> f =
        reorderVectorRows(computeMnaResidual(system, x), rowOrder);
    SparseMatrix orderedHomotopyA =
        reorderSparseRowsAndColumns(homotopyA, rowOrder);

    vector<double> deltaX(x.size(), 0.0);
    for (size_t i = 0; i < x.size(); i++) {
        deltaX[i] = x[i] - x0[i];
    }
    vector<double> linear = sparseMatVec(orderedHomotopyA, deltaX);

    vector<double> jacobianT(x.size(), 0.0);
    for (size_t i = 0; i < x.size(); i++) {
        jacobianT[i] = f[i] - linear[i];
    }
    return jacobianT;
}

// ============================================================
// Arclength 曲线追踪
// 对应 arclength学习笔记：
//
//   1. 在 z=[x;t] 处求切向量 q；
//   2. predictor: z_pred = z + ds*q；
//   3. corrector: 解 h(z)=0 和 q^T(z-z_pred)=0。
//   4. direction check: 用 sign det D(z,q) 验收是否跳错方向。
// ============================================================

int homotopyDirectionSign(const DcConvergenceProblem& problem,
                          const SparseMatrix& homotopyA,
                          const vector<double>& x0,
                          const vector<double>& x,
                          double t,
                          const vector<double>& direction) {
    //     D(z,u) = [ f'(z); u^T ]
    //
    // 在 homotopy 里 f'(z) = [h_x h_t]，z=[x;t]。
    // 这里 direction 就是 u，通常取本步 predictor 使用的 tangent。
    SparseMatrix jacobianX = evalHomotopyJacobianX(problem, homotopyA, x, t);
    vector<double> jacobianT =
        evalHomotopyJacobianT(problem, homotopyA, x0, x);
    DenseMatrix directionMatrix =
        buildAugmentedMatrix(jacobianX, jacobianT, direction);

    // 只需要 determinant 的符号，不需要 determinant 的数值。
    // 由 P*A=L*U 得 sign(det A)=sign(P)*prod sign(U_ii)。
    return determinantSignFromGaussRowPivoting(directionMatrix);
}

vector<double> computeHomotopyTangent(const DcConvergenceProblem& problem,
                                      const SparseMatrix& homotopyA,
                                      const vector<double>& x0,
                                      const vector<double>& x,
                                      double t,
                                      const vector<double>& oldTangent) {
    int n = static_cast<int>(x.size());
    // arclength 笔记里的切向量方程是：
    //
    //     [h_x h_t] q = 0
    //
    // h_x 和 h_t 来自上面的 homotopy 构造层。
    SparseMatrix jacobianX = evalHomotopyJacobianX(problem, homotopyA, x, t);
    vector<double> jacobianT =
        evalHomotopyJacobianT(problem, homotopyA, x0, x);

    vector<double> lastRow(static_cast<size_t>(n + 1), 0.0);
    vector<double> rhs(static_cast<size_t>(n + 1), 0.0);
    if (oldTangent.empty()) {
        // 第一段还没有旧切向量，用 q_t=+1 指定初始追踪方向：
        //
        //     [h_x h_t; 0 ... 0 1] q = [0; 1]
        //
        // 单解和多解 homotopy 都从 +t 方向出发；-t 方向已从主流程删掉。
        lastRow[static_cast<size_t>(n)] = 1.0;
        rhs[static_cast<size_t>(n)] = 1.0;
    } else {
        if (oldTangent.size() != static_cast<size_t>(n + 1)) {
            throw runtime_error("旧 homotopy 切向量维度不一致");
        }
        // 后续步骤用 arclength 笔记里的方向条件：
        //
        //     oldTangent^T * q = 1
        lastRow = oldTangent;
        rhs[static_cast<size_t>(n)] = 1.0;
    }

    DenseMatrix augmented =
        buildAugmentedMatrix(jacobianX, jacobianT, lastRow);
    vector<double> tangent = solveByGaussRowPivoting(augmented, rhs);

    double norm = vectorNorm(tangent);
    if (norm == 0.0) {
        throw runtime_error("homotopy 切向量为零");
    }
    // 解出来的 q 先满足方向条件，再归一化成单位切向量。
    for (double& value : tangent) {
        value /= norm;
    }

    // 零空间方向有正负两个选择；保持和上一段方向同向。
    // 防御性检查：lastRow = oldTangent;rhs[static_cast<size_t>(n)] = 1.0;其实已经保证了
    if (!oldTangent.empty() && dotProduct(tangent, oldTangent) < 0.0) {
        for (double& value : tangent) {
            value = -value;
        }
    }

    return tangent;
}

HomotopyCorrectorResult solveHomotopyCorrector(
    const DcConvergenceProblem& problem,
    const SparseMatrix& homotopyA,
    const vector<double>& x0, 
    const vector<double>& zPred,// predictor输出的预测点
    const vector<double>& tangent,// 前面求得的切向量
    int stepIndex,
    const DcConvergenceOptions::HomotopyOptions& options) {
    int n = static_cast<int>(x0.size());
    if (zPred.size() != static_cast<size_t>(n + 1) ||
        tangent.size() != static_cast<size_t>(n + 1)) {
        throw runtime_error("homotopy corrector 输入维度不一致");
    }

    vector<double> x = xFromZ(zPred);
    double t = tFromZ(zPred);

    HomotopyCorrectorResult result;
    // 从给入的zPred开始迭代
    result.x = x;
    result.t = t;

    for (int iter = 1; iter <= options.correctorMaxIter; iter++) {
        // corrector 解增广非线性方程：
        //
        //     h(z) = 0
        //     tangent^T * (z - zPred) = 0
        //
        // Newton 线性化需要同一个增广 Jacobian：
        //
        //     [h_x h_t; tangent^T]
        vector<double> residual =
            evalHomotopyResidual(problem, homotopyA, x0, x, t);
        double residualNorm = vectorNorm(residual);
        SparseMatrix jacobianX =
            evalHomotopyJacobianX(problem, homotopyA, x, t);
        vector<double> jacobianT =
            evalHomotopyJacobianT(problem, homotopyA, x0, x);
        vector<double> z = makeZ(x, t);
        vector<double> rhs(static_cast<size_t>(n + 1), 0.0);
        for (int i = 0; i < n; i++) {
            // Newton 方程右侧的前 n 行是 -h(z)。
            // F'(z) Δz = -F(z)
            rhs[static_cast<size_t>(i)] = -residual[static_cast<size_t>(i)];
        }

        vector<double> zError(static_cast<size_t>(n + 1), 0.0);
        for (int i = 0; i < n + 1; i++) {
            // 这次迭代的 z 与预测点 zPred 的差值，用于计算最后一行的超平面约束。
            zError[static_cast<size_t>(i)] =
                z[static_cast<size_t>(i)] - zPred[static_cast<size_t>(i)];
        }
        // 最后一行是超平面方程的负残差：
        //
        //     -tangent^T * (z - zPred)
        double planeResidual = dotProduct(tangent, zError);
        rhs[static_cast<size_t>(n)] = -planeResidual;

        DenseMatrix augmented =
            buildAugmentedMatrix(jacobianX, jacobianT, tangent);
        //引入了t后，回退到了NR最忠实的增量求解，求出增量然后累加回去
        vector<double> update = solveByGaussRowPivoting(augmented, rhs);

        double oldT = t;
        for (int i = 0; i < n; i++) {
            x[static_cast<size_t>(i)] += update[static_cast<size_t>(i)];
        }
        t += update[static_cast<size_t>(n)];

        vector<double> nextZ = makeZ(x, t);
        double updateNorm = vectorNorm(update);
        double scale = 1.0 + vectorNorm(nextZ);
        result.newtonIterations = iter;
        result.x = x;
        result.t = t;

        if (options.printProgress && options.printCorrectorIterations) {
            cout << "         [homotopy corrector step "
                 << setw(3) << stepIndex
                 << "] iter " << setw(2) << iter
                 << "  t: " << setprecision(8) << oldT
                 << " -> " << t
                 << "  |h|_2 = " << residualNorm
                 << "  |plane| = " << fabs(planeResidual)
                 << "  |dz| = " << updateNorm << endl;
        }

        if (updateNorm <= options.correctorTol * scale) {
            result.converged = true;
            result.directionOk = true;
            return result;
        }
    }

    return result;
}

DcConvergenceResult solveHomotopyArclength(
    const DcConvergenceProblem& problem,
    const vector<double>& initialX,
    const DcConvergenceOptions& options) {
    DcConvergenceResult result;
    result.strategy = "homotopy arclength";
    result.solution = initialX;

    if (initialX.size() != problem.index.variableNames.size()) {
        result.errorMessage = "homotopy 初始向量长度和变量数不一致";
        return result;
    }

    DcConvergenceProblem localProblem{problem.circuit, problem.index,
                                      problem.models, problem.mnaOptions};
    localProblem.mnaOptions.temperature = options.temperature;

    auto homotopyOptions = options.homotopy;
    if (!options.printIterations) {
        homotopyOptions.printProgress = false;
        homotopyOptions.printCorrectorIterations = false;
    }
    SparseMatrix homotopyA = buildHomotopyA(localProblem.index);
    vector<double> x0 = initialX;
    vector<double> x = x0;
    double t = 0.0;
    double targetT = homotopyOptions.targetT;
    double step = min(homotopyOptions.stepMax,
                      max(homotopyOptions.stepMin,
                          homotopyOptions.stepInitial));
    int failureCount = 0;
    int referenceDirectionSign = 0;
    vector<double> oldTangent;

    for (int stepIndex = 1;
         stepIndex <= homotopyOptions.maxArclengthSteps;
         stepIndex++) {
        try {
            // 1. arclength: 在当前曲线点 z=[x;t] 求单位切向量。
            vector<double> tangent = computeHomotopyTangent(
                localProblem, homotopyA, x0, x, t, oldTangent);

            if (referenceDirectionSign == 0) {
                // section 15 的方向检查需要一个参考符号，这里先算初始符号
                // 第一次用起点处 D(z0,tangent0) 的 determinant sign 作为基准；
                // 后续候选点的 sign det D(z_new,tangent_k) 必须和它一致。
                referenceDirectionSign = homotopyDirectionSign(
                    localProblem, homotopyA, x0, x, t, tangent);
            }

            double trialStep = step;
            // tangent = dz/ds = [dx/ds; dt/ds]，最后一个元素是 t 方向分量。
            // 这里的 tangentT 是 dt/ds
            double tangentT = tangent.back();
            // 如果当前切向量会直接跨过目标 t=1，就先把预测步长夹到附近。
            // 因为 predictor 里 Delta t = trialStep * tangentT。
            if (tangentT > 0.0 && t < targetT &&
                t + trialStep * tangentT > targetT) { //超出1了
                trialStep = max(homotopyOptions.stepMin,
                                (targetT - t) / tangentT);
            }

            // 2. predictor: z_pred = z + ds * tangent。
            vector<double> zPred = makeZ(x, t);
            for (size_t i = 0; i < zPred.size(); i++) {
                zPred[i] += trialStep * tangent[i];
            }// 对应笔记里的y

            // 3. corrector: 用超平面约束把预测点拉回 h(x,t)=0。
            HomotopyCorrectorResult corrected = solveHomotopyCorrector(
                localProblem, homotopyA, x0, zPred, tangent,
                stepIndex, homotopyOptions);
            result.iterations += corrected.newtonIterations;

            if (corrected.converged) {
                int candidateDirectionSign = homotopyDirectionSign(
                    localProblem, homotopyA, x0, corrected.x, corrected.t,
                    tangent);
                // arclength学习笔记 section 15：
                // sign det D(z_new, tangent_k) 如果和初始参考符号不同，
                // 说明 corrector 很可能从反方向穿过超平面或跳错分支。
                corrected.directionOk =
                    candidateDirectionSign != 0 &&
                    candidateDirectionSign == referenceDirectionSign;
            }

            if (!corrected.converged || !corrected.directionOk) {
                step *= homotopyOptions.stepReductionFactor; //每次减半
                failureCount++;
                if (step < homotopyOptions.stepMin ||
                    failureCount >= homotopyOptions.maxConsecutiveFailures) {
                    result.solution = corrected.x;
                    result.errorMessage =
                        "homotopy corrector 失败，步长已缩到下限";
                    return result;
                }
                continue;
            }

            x = corrected.x;
            t = corrected.t;
            oldTangent = tangent;
            failureCount = 0;
            result.solution = x;
            result.maxUpdate = fabs(targetT - t);

            if (homotopyOptions.printProgress && options.printIterations) {
                cout << "[homotopy] step " << setw(3) << stepIndex
                     << "  t = " << setprecision(8) << t
                     << "  ds = " << trialStep
                     << "  corrector_iter = "
                     << corrected.newtonIterations << endl;
            }

            if (t >= targetT) {
                DcConvergenceResult finalAttempt = solveNewtonAttempt(
                    localProblem, x, options, true, 1.0, -1.0,
                    "homotopy final t=1");
                addConvergenceAttempt(result, finalAttempt);
                result.strategy = "homotopy arclength";
                result.converged = finalAttempt.converged;
                result.solution = finalAttempt.solution;
                if (!result.converged &&
                    result.errorMessage.empty()) {
                    result.errorMessage =
                        "homotopy 已到达 t=1，但最终 Newton 未收敛";
                }
                return result;
            }

            if (corrected.newtonIterations <=
                max(2, homotopyOptions.correctorMaxIter / 4)) {
                step = min(homotopyOptions.stepMax,
                           step * homotopyOptions.stepGrowthFactor);
            } else {
                step = trialStep;
            }
        } catch (const exception& ex) {
            step *= homotopyOptions.stepReductionFactor;
            failureCount++;
            if (step < homotopyOptions.stepMin ||
                failureCount >= homotopyOptions.maxConsecutiveFailures) {
                result.errorMessage = ex.what();
                return result;
            }
        }
    }

    result.errorMessage = "homotopy arclength 达到最大步数仍未到达 t=1";
    return result;
}

HomotopyMultiSolutionResult traceHomotopyArclengthDirection(
    const DcConvergenceProblem& problem,
    const vector<double>& initialX,
    const DcConvergenceOptions& options) {
    HomotopyMultiSolutionResult result;
    result.strategy = "homotopy arclength multi-solution";

    if (initialX.size() != problem.index.variableNames.size()) {
        result.errorMessage = "homotopy 多解追踪初始向量长度和变量数不一致";
        return result;
    }

    DcConvergenceProblem localProblem{problem.circuit, problem.index,
                                      problem.models, problem.mnaOptions};
    localProblem.mnaOptions.temperature = options.temperature;

    auto homotopyOptions = options.homotopy;
    if (!options.printIterations) {
        homotopyOptions.printProgress = false;
        homotopyOptions.printCorrectorIterations = false;
    }

    SparseMatrix homotopyA = buildHomotopyA(localProblem.index);
    vector<double> x0 = initialX;
    vector<double> x = x0;
    double t = 0.0;
    double arcLength = 0.0;
    double targetT = homotopyOptions.targetT;
    double targetTol = max(homotopyOptions.correctorTol, 1e-8);
    double step = min(homotopyOptions.stepMax,
                      max(homotopyOptions.stepMin,
                          homotopyOptions.stepInitial));
    int failureCount = 0;
    int referenceDirectionSign = 0;
    vector<double> oldTangent;

    for (int stepIndex = 1;
         stepIndex <= homotopyOptions.maxArclengthSteps;
         stepIndex++) {
        try {
            double oldT = t;
            double oldArcLength = arcLength;

            // SFU 代码的多解思路不是在第一次 t=1 处停止，而是沿
            // homotopy 路径继续积分/追踪；每次路径接近或跨过目标
            // lambda=1，就把附近点拿去收敛到一个真实 DC 解。
            vector<double> tangent = computeHomotopyTangent(
                localProblem, homotopyA, x0, x, t, oldTangent);

            if (referenceDirectionSign == 0) {
                referenceDirectionSign = homotopyDirectionSign(
                    localProblem, homotopyA, x0, x, t, tangent);
            }

            double trialStep = step;
            vector<double> zPred = makeZ(x, t);
            for (size_t i = 0; i < zPred.size(); i++) {
                zPred[i] += trialStep * tangent[i];
            }

            HomotopyCorrectorResult corrected = solveHomotopyCorrector(
                localProblem, homotopyA, x0, zPred, tangent,
                stepIndex, homotopyOptions);
            result.iterations += corrected.newtonIterations;

            if (corrected.converged) {
                int candidateDirectionSign = homotopyDirectionSign(
                    localProblem, homotopyA, x0, corrected.x, corrected.t,
                    tangent);
                    // 判断没有跳到反方向
                corrected.directionOk =
                    candidateDirectionSign != 0 &&
                    candidateDirectionSign == referenceDirectionSign;
            }

            if (!corrected.converged || !corrected.directionOk) {
                step *= homotopyOptions.stepReductionFactor;
                failureCount++;
                if (step < homotopyOptions.stepMin ||
                    failureCount >= homotopyOptions.maxConsecutiveFailures) {
                    result.errorMessage =
                        "homotopy 多解 corrector 失败，步长已缩到下限";
                    return result;
                }
                continue;
            }

            x = corrected.x;
            t = corrected.t;
            arcLength += trialStep;
            oldTangent = tangent;
            failureCount = 0;
            result.acceptedSteps++;

            bool nearTarget = fabs(t - targetT) <= targetTol;
            bool crossedTarget =
                (oldT < targetT && t > targetT) ||
                (oldT > targetT && t < targetT);

            if (homotopyOptions.printProgress && options.printIterations) {
                cout << "[homotopy multi] step " << setw(3) << stepIndex
                     << "  t = " << setprecision(8) << t
                     << "  ds = " << trialStep
                     << "  arclength = " << arcLength
                     << "  solutions = " << result.solutions.size()
                     << endl;
            }

            if (nearTarget || crossedTarget) {
                // 这里对应 SFU pchomotopy.m 里的 close/cross 判断。
                // SFU 之后会用 endgame/Hermite 插值把点精确拉到
                // lambda=1；我们先复用已有 NR：从 crossing 附近的
                // x 出发，在真实目标电路 t=1 上再收敛一次。
                DcConvergenceResult finalAttempt = solveNewtonAttempt(
                    localProblem, x, options, true, 1.0, -1.0,
                    "homotopy multi final t=1");
                result.iterations += finalAttempt.iterations;

                if (finalAttempt.converged &&
                    //判断有没有重复
                    !isDuplicateSolution(
                        result.solutions, finalAttempt.solution,
                        homotopyOptions.duplicateSolutionTolerance)) {
                    HomotopySolutionRecord record;
                    record.solution = finalAttempt.solution;
                    record.residualNorm = finalAttempt.residualNorm;
                    record.arcLength = crossedTarget ?
                        oldArcLength +
                            trialStep * fabs(targetT - oldT) /
                                max(fabs(t - oldT), targetTol) :
                        arcLength;
                    record.tAtCrossing = t;
                    record.stepIndex = stepIndex;
                    record.finalNewtonIterations = finalAttempt.iterations;
                    result.solutions.push_back(record);

                    if (homotopyOptions.printProgress &&
                        options.printIterations) {
                        cout << "         recorded DC solution #"
                             << result.solutions.size()
                             << "  residual_l2 = "
                             << setprecision(8)
                             << finalAttempt.residualNorm << endl;
                    }

                    if (static_cast<int>(result.solutions.size()) >=
                        homotopyOptions.maxSolutions) {
                        result.completed = true;
                        result.errorMessage =
                            "homotopy 多解追踪达到 maxSolutions";
                        return result;
                    }
                }
            }

            if (corrected.newtonIterations <=
                max(2, homotopyOptions.correctorMaxIter / 4)) {
                step = min(homotopyOptions.stepMax,
                           step * homotopyOptions.stepGrowthFactor);
            } else {
                step = trialStep;
            }
        } catch (const exception& ex) {
            step *= homotopyOptions.stepReductionFactor;
            failureCount++;
            if (step < homotopyOptions.stepMin ||
                failureCount >= homotopyOptions.maxConsecutiveFailures) {
                result.errorMessage = ex.what();
                return result;
            }
        }
    }

    result.completed = true;
    result.errorMessage = "homotopy 多解追踪达到最大 arclength 步数";
    return result;
}

HomotopyMultiSolutionResult traceHomotopyArclengthSolutions(
    const DcConvergenceProblem& problem,
    const vector<double>& initialX,
    const DcConvergenceOptions& options) {
    // 多解追踪只沿 +t 初始方向走：
    //   第一段切线满足 q_t=+1。
    //
    // 之前试过从同一个 t=0 起点再跑 -t 方向，但目前测试里收益很小，
    // 还会显著增加步数和输出噪声，所以先从主流程删掉。
    return traceHomotopyArclengthDirection(problem, initialX, options);
}
