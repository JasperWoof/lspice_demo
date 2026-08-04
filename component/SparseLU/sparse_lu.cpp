#include "sparse_lu.h"

#include <cassert>
#include <algorithm>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <utility>

#include <klu.h>

using namespace std;

namespace {

string kluError(const string& operation, int status) {
    return operation + " 失败，KLU status=" + to_string(status);
}

// 置换矩阵的 determinant 只可能是 +1 或 -1，等于该置换的奇偶性。
// 把置换拆成 cycle：长度为 m 的 cycle 等价于 m-1 次交换；因此只有
// 偶长度 cycle 会贡献一次符号翻转。Pnum 和 Q 都可直接用此函数取
// determinant 符号，无须真的构造置换矩阵。
int permutationSign(const int32_t* permutation, int n) {
    // visited[i] 表示 i 已经归入前面找到的某个 cycle，之后不再重复走它。
    vector<bool> visited(static_cast<size_t>(n), false);
    int sign = 1;
    for (int start = 0; start < n; ++start) {
        // 一个置换由若干互不相交的 cycle 组成；只从尚未归类的点开始找新 cycle。
        if (visited[static_cast<size_t>(start)]) {
            continue;
        }

        int cycleLength = 0;
        // for 的执行顺序是：
        //   先令 current=start；只要 current 尚未访问，就把它计入当前 cycle；
        //   循环体结束后沿 current -> permutation[current] 走到 cycle 的下一个点。
        //   最终会回到本 cycle 已访问的点，于是条件为 false 并停止。
        for (int current = start;
             !visited[static_cast<size_t>(current)];
             current = permutation[current]) {
            // 当前点属于本 cycle；先标记，避免稍后回到它时无限循环。
            visited[static_cast<size_t>(current)] = true;
            ++cycleLength;
        }

        // 长度 m 的 cycle 等价于 m-1 次交换。m 为偶数时交换次数为奇数，
        // 因而该 cycle 令置换 determinant 的符号翻转一次。
        if (cycleLength % 2 == 0) {
            sign = -sign;
        }
    }
    return sign;
}

} // namespace

struct SparseLuFactorization::Impl {
    klu_common common{};
    klu_symbolic* symbolic = nullptr;
    klu_numeric* numeric = nullptr;
    int dimension = 0;
    vector<int32_t> colPtr;
    vector<int32_t> rowIndex;
    vector<double> values;

    ~Impl() {
        if (numeric != nullptr) {
            klu_free_numeric(&numeric, &common);
        }
        if (symbolic != nullptr) {
            klu_free_symbolic(&symbolic, &common);
        }
    }

    void clearNumeric() {
        if (numeric != nullptr) {
            klu_free_numeric(&numeric, &common);
        }
    }

    void clearAll() {
        clearNumeric();
        if (symbolic != nullptr) {
            klu_free_symbolic(&symbolic, &common);
        }
        dimension = 0;
        colPtr.clear();
        rowIndex.clear();
        values.clear();
    }

    void configureKlu(const SparseLuOptions& options) {
        klu_defaults(&common);
        common.btf = options.useBlockTriangularForm ? 1 : 0;
        common.ordering = options.ordering == SparseLuOrdering::Amd ? 0 : 1;
        common.scale = options.rowScaling;
        common.tol = options.pivotTolerance;
        common.halt_if_singular = options.haltIfSingular ? 1 : 0;
    }

    void analyzeKluPattern(const CscMatrix& matrix) {
        colPtr.assign(matrix.colPtr.begin(), matrix.colPtr.end());
        rowIndex.assign(matrix.rowIndex.begin(), matrix.rowIndex.end());
        symbolic = klu_analyze(static_cast<int32_t>(matrix.cols),
                               colPtr.data(), rowIndex.data(), &common);
        if (symbolic == nullptr) {
            throw runtime_error(kluError("KLU symbolic analyze", common.status));
        }
        dimension = matrix.rows;
    }
};
//使得新创建的这个class里impl_指向非空
SparseLuFactorization::SparseLuFactorization()
    : impl_(make_unique<Impl>()) {}

SparseLuFactorization::~SparseLuFactorization() = default;
//允许转移，但不允许复制，和unique_ptr的性质一样
SparseLuFactorization::SparseLuFactorization(SparseLuFactorization&&) noexcept = default;
SparseLuFactorization& SparseLuFactorization::operator=(SparseLuFactorization&&) noexcept = default;

void SparseLuFactorization::analyze(const CscMatrix& matrix,
                                    const SparseLuOptions& options) {
    //不变量检查
    assert(matrix.rows == matrix.cols);
    assert(matrix.colPtr.size() == static_cast<size_t>(matrix.cols) + 1);
    assert(!matrix.colPtr.empty() && matrix.colPtr.front() == 0);
    assert(matrix.rowIndex.size() == matrix.values.size());
    assert(matrix.colPtr.back() == static_cast<int>(matrix.values.size()));
    impl_->clearAll();
    impl_->configureKlu(options);

    // 将来固定一次的 MC64 预处理放在这里：先由首轮矩阵构造预处理后的
    // CSC pattern，再传给 analyzeKluPattern。此公开 analyze 不进入 NR 循环。
    impl_->analyzeKluPattern(matrix);
}

void SparseLuFactorization::factorize(const vector<double>& values) {
    assert(impl_->symbolic != nullptr);
    assert(values.size() == impl_->rowIndex.size());

    int32_t* colPtr = impl_->colPtr.data();
    int32_t* rowIndex = impl_->rowIndex.data();
    impl_->values = values;
    double* numericValues = impl_->values.data();

    // 每轮新的 MNA values 都 fresh factor：KLU 会重新进行数值 pivot，
    // 写出本轮 Pnum/Pinv。不能用 klu_refactor，因为它固定旧 Pnum，
    // 整个 refactor 过程中都不再做 numerical pivoting。
    impl_->clearNumeric();
    impl_->numeric = klu_factor(colPtr, rowIndex, numericValues,
                                impl_->symbolic, &impl_->common);
    if (impl_->numeric == nullptr) {
        throw runtime_error(kluError("KLU numeric factor", impl_->common.status));
    }
}

void SparseLuFactorization::factorize(const CscMatrix& matrix) {
    assert(matrix.rows == impl_->dimension);
    assert(matrix.cols == impl_->dimension);
    if (matrix.colPtr.size() != impl_->colPtr.size() ||
        matrix.rowIndex.size() != impl_->rowIndex.size() ||
        !equal(matrix.colPtr.begin(), matrix.colPtr.end(), impl_->colPtr.begin()) ||
        !equal(matrix.rowIndex.begin(), matrix.rowIndex.end(), impl_->rowIndex.begin())) {
        throw runtime_error("链表压缩后的 CSC 结构发生变化；需要重新 symbolic analyze");
    }
    factorize(matrix.values);
}

vector<double> SparseLuFactorization::solve(const vector<double>& rhs) const {
    assert(impl_->symbolic != nullptr);
    assert(impl_->numeric != nullptr);
    assert(rhs.size() == static_cast<size_t>(impl_->dimension));
    vector<double> solution = rhs;
    if (!klu_solve(impl_->symbolic, impl_->numeric,
                   static_cast<int32_t>(impl_->dimension), 1,
                   solution.data(), &impl_->common)) {
        throw runtime_error(kluError("KLU solve", impl_->common.status));
    }
    return solution;
}

int SparseLuFactorization::determinantSign() const {
    assert(impl_->symbolic != nullptr);
    assert(impl_->numeric != nullptr);

    int sign = permutationSign(impl_->numeric->Pnum, impl_->dimension) *
               permutationSign(impl_->symbolic->Q, impl_->dimension);
    const double* diagonal =
        static_cast<const double*>(impl_->numeric->Udiag);
    for (int i = 0; i < impl_->dimension; ++i) {
        if (diagonal[i] == 0.0) {
            return 0;
        }
        if (diagonal[i] < 0.0) {
            sign = -sign;
        }
    }
    return sign;
}

bool SparseLuFactorization::hasSymbolicAnalysis() const {
    return impl_->symbolic != nullptr;
}

bool SparseLuFactorization::hasNumericFactorization() const {
    return impl_->numeric != nullptr;
}

int SparseLuFactorization::dimension() const {
    return impl_->dimension;
}
