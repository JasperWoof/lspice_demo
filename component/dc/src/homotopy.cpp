#include "homotopy.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

#include "../../SparseLU/sparse_lu.h"
#include "../../mna/inc/mna.h"

using namespace std;

namespace {

double dotProduct(const vector<double>& a, const vector<double>& b) {
    double sum = 0.0;
    for (size_t i = 0; i < a.size(); i++) {
        sum += a[i] * b[i];
    }
    return sum;
}

double vectorNorm(const vector<double>& values) {
    return sqrt(dotProduct(values, values));
}

// Ax。链表按列存储，因此直接把每个 A(row,col)*x[col] 累加到 row。
vector<double> sparseMatVec(const SparseMatrix& A, const vector<double>& x) {
    vector<double> result(x.size(), 0.0);
    for (int col = 0; col < A.n; ++col) {
        for (const MatrixEntry* entry = A.colHead[static_cast<size_t>(col)];
             entry != nullptr; entry = entry->next) {
            result[static_cast<size_t>(entry->row)] +=
                entry->value * x[static_cast<size_t>(col)];
        }
    }
    return result;
}

// destination += scale * source。scale 为零时仍保留结构项，使最终交给
// KLU 的 CSC pattern 在不同 t/切线下保持一致。
void addScaledSparseMatrix(SparseMatrix& destination,
                           const SparseMatrix& source,
                           double scale) {
    for (int col = 0; col < source.n; ++col) {
        for (const MatrixEntry* entry = source.colHead[static_cast<size_t>(col)];
             entry != nullptr; entry = entry->next) {
            addToMatrix(destination,
                        entry->row,
                        col,
                        scale * entry->value);
        }
    }
} // 方便生成总的拿来做homotopy的总矩阵

//每一步迭代生成的MNA
MnaSystem generateTargetSystem(const DcConvergenceProblem& problem,
                               const vector<double>& x) {
    // homotopy学习笔记里的 f(x) 是原始 DC 方程残差。
    // 因此这里固定使用目标电路的 linear base，不使用临时 gmin override。
    NonlinearMnaOptions mnaOptions = problem.mnaOptions;
    mnaOptions.junctionGminOverride = -1.0;

    return generateNonlinearMnaForIteration(problem.linearBase,
                                            problem.instances, x, mnaOptions);
}

vector<int> buildHomotopyRowOrder(const DcConvergenceProblem& problem) {
    int n = static_cast<int>(problem.linearBase.index.variableNames.size());
    vector<int> rowOrder(static_cast<size_t>(n), 0);
    // 初始化为恒等映射
    for (int i = 0; i < n; i++) {
        rowOrder[static_cast<size_t>(i)] = i;
    }

    // 行重排规则：
    // 对每个独立电压源，找一个非地端节点，把该节点的 KCL 行和
    // 电压源支路电流对应的约束行交换。
    //
    // 注意：这不是 modified FP homotopy 理论里必须的 MNA 结构，
    // 而是为了复现 SFU 手写 equation.m 的方程行顺序。
    for (const LinearInstance& e : problem.instances.linear) {
        // 找到dependent voltage source
        if (e.type != 'V') {
            continue;
        }
    //一般默认是第一个节点是非地节点，第二个节点是地
        int nodeRow = lookupNodeIndex(problem.linearBase.index, e.nodes[0]);
        if (nodeRow < 0) {
            nodeRow = lookupNodeIndex(problem.linearBase.index, e.nodes[1]);
        }
        if (nodeRow < 0) {
            continue;
        }

        int branchRow = lookupBranchIndex(problem.linearBase.index, e.name);
        //电压源节点和支路电流约束行交换
        swap(rowOrder[static_cast<size_t>(nodeRow)],
             rowOrder[static_cast<size_t>(branchRow)]);
    }

    return rowOrder;
}

SparseMatrix buildAugmentedMatrix(const SparseMatrix& jacobianX,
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
    SparseMatrix augmented(n + 1);
    addScaledSparseMatrix(augmented, jacobianX, 1.0);
    for (int row = 0; row < n; ++row) {
        addToMatrix(augmented, row, n, jacobianT[static_cast<size_t>(row)]);
    }
    for (int col = 0; col <= n; ++col) {
        addToMatrix(augmented, n, col, lastRow[static_cast<size_t>(col)]);
    }
    return augmented;
}

//产生z变量；z=[x;t]
vector<double> makeZ(const vector<double>& x, double t) {
    vector<double> z = x;
    z.push_back(t);
    return z;
}

vector<double> xFromZ(const vector<double>& z) {
    return vector<double>(z.begin(), z.end() - 1);
}

double tFromZ(const vector<double>& z) {
    return z.back();
}

// 在一个 arclength 段 s∈[s0,s1] 上，用两端的值和切线导数作三次
// Hermite 插值。切向量已经按 arclength 归一化，因此 derivative 就是
// dz/ds；span 负责把它换到归一化坐标 u=(s-s0)/(s1-s0)。
double hermiteValue(double value0,
                    double value1,
                    double derivative0,
                    double derivative1,
                    double span,
                    double u) {
    double u2 = u * u;
    double u3 = u2 * u;
    // 插值多项式
    double h00 = 2.0 * u3 - 3.0 * u2 + 1.0;
    double h10 = u3 - 2.0 * u2 + u;
    double h01 = -2.0 * u3 + 3.0 * u2;
    double h11 = u3 - u2;
    return h00 * value0 + h10 * span * derivative0 +
           h01 * value1 + h11 * span * derivative1;
}

// 已知 t 在这一段两端跨过 targetT，用 SFU endgame 同样的 Hermite
// 曲线 t(s) 找到 t=targetT 的位置。端点异号，二分即可定位该交点。
double hermiteTargetPosition(double t0,
                             double t1,
                             double tangentT0,
                             double tangentT1,
                             double span,
                             double targetT) {
    double low = 0.0;
    double high = 1.0;
    double lowResidual = t0 - targetT;
    //二分法找对应t=1的s和插值出来的z
    for (int iteration = 0; iteration < 60; ++iteration) {
        double middle = 0.5 * (low + high);
        double middleResidual =
            hermiteValue(t0, t1, tangentT0, tangentT1, span, middle) -
            targetT;
        if ((lowResidual < 0.0) == (middleResidual < 0.0)) {
            low = middle;
            lowResidual = middleResidual;
        } else {
            high = middle;
        }
    }
    return 0.5 * (low + high);
}

vector<double> hermiteState(const vector<double>& z0,
                            const vector<double>& z1,
                            const vector<double>& tangent0,
                            const vector<double>& tangent1,
                            double span,
                            double u) {
    vector<double> state(z0.size(), 0.0);
    for (size_t i = 0; i < state.size(); ++i) {
        state[i] = hermiteValue(z0[i], z1[i], tangent0[i], tangent1[i],
                                span, u);
    }
    return state;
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

vector<double> solveAugmented(SparseLuFactorization& factorization,
                              const SparseMatrix& matrix,
                              const vector<double>& rhs) {
    CscMatrix csc = sparseToCscMatrix(matrix);
    if (!factorization.hasSymbolicAnalysis()) {
        factorization.analyze(csc);
    }
    factorization.factorize(csc);
    return factorization.solve(rhs);
}

//通过LU分解的行列式符号判断当前方向是否正确
int factorizedDeterminantSign(SparseLuFactorization& factorization,
                              const SparseMatrix& matrix) {
    CscMatrix csc = sparseToCscMatrix(matrix);
    if (!factorization.hasSymbolicAnalysis()) {
        factorization.analyze(csc);
    }
    factorization.factorize(csc);
    return factorization.determinantSign();
}

} // namespace

// ============================================================
// Homotopy 方程构造
// 默认采用 SFU/Matlab 风格的 fixed-point homotopy：
//
//     h(x,t) = t * f(x) + (1 - t) * A_h * (x - x0)
//
// 其中 A_h=P^T，P 是 buildHomotopyRowOrder 给出的电压源相关方程行重排。
// ============================================================

SparseMatrix buildHomotopyA(const CircuitIndex& index,
                            const vector<int>& rowOrder) {
    // 原始写法为 t*P*f(x)+(1-t)*(x-x0)。左乘 P^T 后得到
    // t*f(x)+(1-t)*P^T*(x-x0)，零点完全相同。这样 F 和 J_F 都保持
    // 原始 MNA 顺序，方程重排只体现在这个固定辅助矩阵中。
    int n = static_cast<int>(index.variableNames.size());
    SparseMatrix homotopyA(n);
    for (int newRow = 0; newRow < n; ++newRow) {
        // 传入了rowOdrder，所以这里就已经实现了重排
        int oldRow = rowOrder[static_cast<size_t>(newRow)];
        addToMatrix(homotopyA, oldRow, newRow, 1.0);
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
    vector<double> f = computeMnaResidual(system, x);

    // 线性辅助项 A_h * (x - x0)，其中 x0 是 t=0 时的起点。
    vector<double> deltaX(x.size(), 0.0);
    for (size_t i = 0; i < x.size(); i++) {
        deltaX[i] = x[i] - x0[i];
    }
    // A_h*(x-x0)
    vector<double> linear = sparseMatVec(homotopyA, deltaX);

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
    SparseMatrix jacobian(system.A.n);
    addScaledSparseMatrix(jacobian, system.A, t);
    addScaledSparseMatrix(jacobian, homotopyA, 1.0 - t);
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
    vector<double> f = computeMnaResidual(system, x);

    vector<double> deltaX(x.size(), 0.0);
    for (size_t i = 0; i < x.size(); i++) {
        deltaX[i] = x[i] - x0[i];
    }
    vector<double> linear = sparseMatVec(homotopyA, deltaX);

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
                          const vector<double>& direction,
                          SparseLuFactorization& factorization) {
    //     D(z,u) = [ f'(z); u^T ]
    //
    // 在 homotopy 里 f'(z) = [h_x h_t]，z=[x;t]。
    // 这里 direction 就是 u，通常取本步 predictor 使用的 tangent。
    SparseMatrix jacobianX =
        evalHomotopyJacobianX(problem, homotopyA, x, t);
    vector<double> jacobianT =
        evalHomotopyJacobianT(problem, homotopyA, x0, x);
    SparseMatrix directionMatrix =
        buildAugmentedMatrix(jacobianX, jacobianT, direction);

    return factorizedDeterminantSign(factorization, directionMatrix);
}

vector<double> computeHomotopyTangent(const DcConvergenceProblem& problem,
                                      const SparseMatrix& homotopyA,
                                      const vector<double>& x0,
                                      const vector<double>& x,
                                      double t,
                                      const vector<double>& oldTangent,
                                      SparseLuFactorization& factorization) {
    int n = static_cast<int>(x.size());
    // arclength 笔记里的切向量方程是：
    //
    //     [h_x h_t] q = 0
    //
    // h_x 和 h_t 来自上面的 homotopy 构造层。
    SparseMatrix jacobianX =
        evalHomotopyJacobianX(problem, homotopyA, x, t);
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
        // 后续步骤用 arclength 笔记里的方向条件：
        //
        //     oldTangent^T * q = 1
        lastRow = oldTangent;
        rhs[static_cast<size_t>(n)] = 1.0;
    }

    SparseMatrix augmented =
        buildAugmentedMatrix(jacobianX, jacobianT, lastRow);
    vector<double> tangent = solveAugmented(factorization, augmented, rhs);

    double norm = vectorNorm(tangent);
    if (norm == 0.0) {
        throw runtime_error("homotopy 切向量为零");
    }
    // 解出来的 q 先满足方向条件，再归一化成单位切向量。
    for (double& value : tangent) {
        value /= norm;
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
    const DcConvergenceOptions::HomotopyOptions& options,
    SparseLuFactorization& factorization) {
    int n = static_cast<int>(x0.size());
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
        //讲道理永远是0,不过有可能还依然有浮点误差
        double planeResidual = dotProduct(tangent, zError);
        rhs[static_cast<size_t>(n)] = -planeResidual;

        SparseMatrix augmented =
            buildAugmentedMatrix(jacobianX, jacobianT, tangent);
        //引入了t后，回退到了NR最忠实的增量求解，求出增量然后累加回去
        vector<double> update = solveAugmented(factorization, augmented, rhs);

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
        //判断是否真的H(x)=0了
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

    DcConvergenceProblem localProblem{problem.instances, problem.linearBase,
                                      problem.mnaOptions};
    localProblem.mnaOptions.temperature = options.temperature;

    auto homotopyOptions = options.homotopy;
    if (!options.printIterations) {
        homotopyOptions.printProgress = false;
        homotopyOptions.printCorrectorIterations = false;
    }
    vector<int> rowOrder = buildHomotopyRowOrder(localProblem);
    SparseMatrix homotopyA =
        buildHomotopyA(localProblem.linearBase.index, rowOrder);
    vector<double> x0 = initialX;
    vector<double> x = x0;
    double t = 0.0;
    //默认的目标t=1
    double targetT = homotopyOptions.targetT;
    double step = min(homotopyOptions.stepMax,
                      max(homotopyOptions.stepMin,
                          homotopyOptions.stepInitial));
    int failureCount = 0;
    int referenceDirectionSign = 0;
    vector<double> oldTangent;
    SparseLuFactorization augmentedFactorization;

    for (int stepIndex = 1;
         stepIndex <= homotopyOptions.maxArclengthSteps;
         stepIndex++) {
        try {
            // 1. arclength: 在当前曲线点 z=[x;t] 求单位切向量。
            vector<double> tangent = computeHomotopyTangent(
                localProblem, homotopyA, x0, x, t, oldTangent,
                augmentedFactorization);

            if (referenceDirectionSign == 0) {
                // section 15 的方向检查需要一个参考符号，这里先算初始符号
                // 第一次用起点处 D(z0,tangent0) 的 determinant sign 作为基准；
                // 后续候选点的 sign det D(z_new,tangent_k) 必须和它一致。
                referenceDirectionSign = homotopyDirectionSign(
                    localProblem, homotopyA, x0, x, t, tangent,
                    augmentedFactorization);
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
                stepIndex, homotopyOptions, augmentedFactorization);
            result.iterations += corrected.newtonIterations;

            if (corrected.converged) {
                //某次NR收敛
                int candidateDirectionSign = homotopyDirectionSign(
                    localProblem, homotopyA, x0, corrected.x, corrected.t,
                    tangent, augmentedFactorization);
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
                    localProblem, x, options, true, 1.0, -1.0, 0.0,
                    "homotopy final t=1");
                accumulateResult(result, finalAttempt);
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
                    //这次收敛次数少的话那么就尝试增大步长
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

//多解homotopy的解法
HomotopyMultiSolutionResult traceHomotopyArclengthDirection(
    const DcConvergenceProblem& problem,
    const vector<double>& initialX,
    const DcConvergenceOptions& options) {
    HomotopyMultiSolutionResult result;
    result.strategy = "homotopy arclength multi-solution";

    DcConvergenceProblem localProblem{problem.instances, problem.linearBase,
                                      problem.mnaOptions};
    localProblem.mnaOptions.temperature = options.temperature;

    auto homotopyOptions = options.homotopy;
    if (!options.printIterations) {
        homotopyOptions.printProgress = false;
        homotopyOptions.printCorrectorIterations = false;
    }

    vector<int> rowOrder = buildHomotopyRowOrder(localProblem);
    SparseMatrix homotopyA =
        buildHomotopyA(localProblem.linearBase.index, rowOrder);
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
    SparseLuFactorization augmentedFactorization;

    for (int stepIndex = 1;
         stepIndex <= homotopyOptions.maxArclengthSteps;
         stepIndex++) {
        try {
            vector<double> oldX = x;
            double oldT = t;
            double oldArcLength = arcLength;

            // SFU 代码的多解思路不是在第一次 t=1 处停止，而是沿
            // homotopy 路径继续积分/追踪；每次路径接近或跨过目标
            // lambda=1，就把附近点拿去收敛到一个真实 DC 解。
            vector<double> tangent = computeHomotopyTangent(
                localProblem, homotopyA, x0, x, t, oldTangent,
                augmentedFactorization);
            // 初始分母：det D(z0, tangent0) 的符号作为参考，后续 corrector 的 det D(z_new, tangent_k) 必须和它一致。
            if (referenceDirectionSign == 0) {
                referenceDirectionSign = homotopyDirectionSign(
                    localProblem, homotopyA, x0, x, t, tangent,
                    augmentedFactorization);
            }

            double trialStep = step;
            vector<double> zPred = makeZ(x, t);
            for (size_t i = 0; i < zPred.size(); i++) {
                zPred[i] += trialStep * tangent[i];
            }

            HomotopyCorrectorResult corrected = solveHomotopyCorrector(
                localProblem, homotopyA, x0, zPred, tangent,
                stepIndex, homotopyOptions, augmentedFactorization);
            result.iterations += corrected.newtonIterations;

            if (corrected.converged) {
                int candidateDirectionSign = homotopyDirectionSign(
                    localProblem, homotopyA, x0, corrected.x, corrected.t,
                    tangent, augmentedFactorization);
                    // 判断没有跳到反方向
                corrected.directionOk =
                    candidateDirectionSign != 0 &&
                    candidateDirectionSign == referenceDirectionSign;
            //先不返回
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
            //每次沿着切线走的弧长步长累加就是当前的总弧长，切线已经归一化了
            arcLength += trialStep;
            oldTangent = tangent;
            failureCount = 0;
            result.acceptedSteps++;

            bool nearTarget = fabs(oldT - targetT) <= targetTol ||
                              fabs(t - targetT) <= targetTol;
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
                // 对跨过 targetT 的一段，用两端 t(s) 和切线做三次
                // Hermite 插值，先找 t=targetT 的弧长位置，再插值出
                // 对应 x 作为最终 DC Newton 的初值。
                vector<double> finalInitialX = x;
                double targetArcLength = arcLength;
                if (crossedTarget && !nearTarget) {
                    vector<double> endTangent = computeHomotopyTangent(
                        localProblem, homotopyA, x0, x, t, tangent,
                        augmentedFactorization);
                        //找到t=targetT的弧长位置,起点从oldT开始,然后返回的是归一化的位置
                    double targetPosition = hermiteTargetPosition(
                        oldT, t, tangent.back(), endTangent.back(), trialStep,
                        targetT);
                        //用 Hermite 插值在该位置插值出对应的 z=[x;t]，再取 x 作为最终 Newton 的初值
                    vector<double> targetZ = hermiteState(
                        makeZ(oldX, oldT), makeZ(x, t), tangent, endTangent,
                        trialStep, targetPosition);
                    finalInitialX = xFromZ(targetZ);
                    //targetArcLength 就是为了更准确记录“曲线穿过 t=1 时”的弧长，而不是把这一整步走到越界端点的长度记给该 DC 解
                    targetArcLength =
                        oldArcLength + targetPosition * trialStep;
                }

                DcConvergenceResult finalAttempt = solveNewtonAttempt(
                    localProblem, finalInitialX, options, true, 1.0, -1.0, 0.0,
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
                    record.arcLength = targetArcLength;
                    record.tAtCrossing = targetT;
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
