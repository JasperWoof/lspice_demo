# KLU 学习笔记：从 CSC 到一次数值稀疏 LU

这份笔记接在 `稀疏矩阵学习笔记.md` 之后。默认已经理解：

- COO、CSR、CSC 的基本含义；
- CSC 的 `value / row / colptr` 三数组；
- 消元会产生 fill-in；
- 行列置换不改变原方程的解，只要 RHS 和未知量按对应关系处理；
- “fill 少”与“pivot 数值稳定”是两件不同的事。

KLU 是 SuiteSparse 中面向电路矩阵的稀疏直接 LU 库。这里不试图学习
SuiteSparse 的全部模块，只学习 lspice 当前要用的实数、32-bit 下标 KLU C API：

```text
CSC 格式
→ klu_defaults
→ klu_analyze             （固定结构时一次）
→ klu_factor              （每次新的数值矩阵一次）
→ klu_solve               （每个 RHS 一次）
→ free
```

`klu_refactor`、`klu_analyze_given`、数值诊断函数放在主链理解后再看。

## 1. KLU 在 MNA 中究竟接收什么

某一轮 Newton-Raphson 会生成：

```text
A_k x_{k+1} = b_k
```

其中：

```text
A_k：线性元件 + 本轮非线性器件线性化后的 Jacobian/伴随模型
b_k：线性源 + companion 等效电流源
x：节点电压和支路电流未知量
```

KLU 不知道 diode、MOS、Newton 或 transient。它只接收：

```text
方阵 A 的 CSC 数组 Ap, Ai, Ax
右端项 B
```

然后解：

```text
A x = b
```

所以先把 CSC 格式彻底说清楚。

## 2. KLU 的 CSC：`Ap`、`Ai`、`Ax`

KLU 的函数参数名沿用稀疏矩阵传统记号：

```text
Ap  = column pointer      = 我们的 colPtr
Ai  = row index           = 我们的 rowIndex
Ax  = numerical values    = 我们的 values
```

项目类型：

```cpp
struct CscMatrix {
    int rows;
    int cols;
    vector<int> colPtr;
    vector<int> rowIndex;
    vector<double> values;
};
```

传 KLU 时对应：

```cpp
Ap = csc.colPtr.data();
Ai = csc.rowIndex.data();
Ax = csc.values.data();
```

### 2.1 和稀疏矩阵笔记的 CSC 有何不同：KLU 是 0-based

稀疏矩阵笔记为配合教材使用了 1-based 下标。例如教材中的：

```text
colptr = [1, 3, 5, 6, 8]
```

表示第一列的数据从第 1 个元素开始。

KLU 是 C 库，所有数组下标从 0 开始。因此同一个矩阵传给 KLU 时必须写成：

```text
Ap[0] = 0
```

不是 1。

用稀疏矩阵笔记里的矩阵：

```text
A = [ 10  0  0  2
       3  9  0  0
       0  0  7  0
       0  4  0  8 ]
```

按列扫描：

```text
第 0 列：A(0,0)=10, A(1,0)=3
第 1 列：A(1,1)=9,  A(3,1)=4
第 2 列：A(2,2)=7
第 3 列：A(0,3)=2,  A(3,3)=8
```

KLU 的 0-based CSC 是：

```cpp
Ap = {0, 2, 4, 5, 7};
Ai = {0, 1, 1, 3, 2, 0, 3};
Ax = {10, 3, 9, 4, 7, 2, 8};
```

读取第 `j` 列的固定公式：

```cpp
for (int p = Ap[j]; p < Ap[j + 1]; ++p) {
    int i = Ai[p];
    double aij = Ax[p];
    // 这就是 A(i, j)
}
```

因此：

```text
第 0 列：p = 0, 1
第 1 列：p = 2, 3
第 2 列：p = 4
第 3 列：p = 5, 6
```

`Ap[0] = 0` 的含义不是“第 0 列编号为 0”，而是：

```text
第 0 列的第一项放在 Ai[0] / Ax[0]
```

如果误写 `Ap[0] = 1`，第 0 项 `Ai[0]/Ax[0]` 会被跳过，整个数组解释都会错位。

### 2.2 `Ap` 的完整不变量

对于 `n × n` CSC：

```text
Ap 的长度必须是 n + 1
Ap[0] 必须是 0
Ap[j] <= Ap[j+1]
Ap[n] = nnz = Ai/Ax 的长度
```

允许：

```text
Ap[j] == Ap[j+1]
```

这表示第 `j` 列为空。空列在格式上合法，但对 MNA 往往意味着浮空节点或奇异问题。

每一列内部，我们当前项目还要求：

```text
Ai[p] 严格递增
0 <= Ai[p] < n
同一 (row,col) 不重复
```

这样每一个坐标恰好对应一个 `Ax[p]` 槽位，直接 CSC stamp 才能写成：

```cpp
Ax[slot(row, col)] += contribution;
```

### 2.3 本项目如何保证 CSC 边界合法

`SparseLu` 只接收 `mna::buildCscPattern` 生成的矩阵，而不是把 `CscMatrix`
当作任意外部输入格式解析。该 builder 使用 `vector<set<int>> rowsByColumn`：

```text
matrix.rows == matrix.cols == n
colPtr 先写入 0，再为 n 个列各写一个边界，因此长度必为 n + 1
set<int> 使 rowIndex 在列内递增且不重复
最后一次 colPtr 写入 rowIndex.size()，values 同样按该长度分配
```

所以 `colPtr[0] == 0`、`colPtr.back() == rowIndex.size() == values.size()` 和每列
行号有序，都是 MNA 生产端的不变量。Newton/transient 的 clone 与 stamp 只更新
`values`，不改 `colPtr/rowIndex`。`SparseLu` 仅用 debug `assert` 记录这些前提，
把运行时错误留给 KLU 实际可能报告的内存不足、数值奇异等情况。

### 2.4 结构 pattern 与当前数值非零元

这里有两个容易混淆的“非零”：

```text
结构非零位置：Ap/Ai 中登记的、可能被 stamp 的位置
当前数值非零：本轮 Ax 中恰好不等于 0 的位置
```

固定 topology 的 MNA 应构建前者的并集。

例如 MOS 在截止区可能有：

```text
gm = 0
```

但 drain-gate 的可能 stamp 位置仍登记在 `Ai` 中；该轮只是：

```text
Ax[slot(d,g)] = 0
```

下一轮变成非零时只改 `Ax`，不插入新 `Ai`。这正是后面可以复用
`klu_analyze` 的前提。

## 3. 一次 KLU 求解的对象和生命周期

KLU 把“结构”和“数值分解”分成两个对象：

```text
Ap/Ai ── klu_analyze ──> Symbolic
Ap/Ai/Ax + Symbolic ── klu_factor ──> Numeric
Symbolic + Numeric + B ── klu_solve ──> B 被改写成 x
```

这里最重要的时间尺度是：

```text
Symbolic：属于固定的结构 pattern
Numeric：属于某一轮具体 Ax
```

因此固定 topology 下：

```text
程序/分析开始时：一个 Symbolic
每轮 NR：一个新的 Numeric
同一 A 的多个 RHS：复用同一个 Numeric
```

### 3.1 `klu_symbolic` 里面保存什么

`klu_analyze` 返回：

```cpp
klu_symbolic* symbolic;
```

常用字段：

```text
symbolic->P        BTF/结构预处理使用的行置换
symbolic->Q        BTF + AMD/COLAMD 使用的列置换
symbolic->R        每个 BTF block 的起止边界
symbolic->nblocks  block 数量
symbolic->Lnz      L 的非零数估计，供 factor 分配空间
```

它没有本轮的 `L/U` 数值，也没有本轮 pivot 结果。

更根本地说，`Symbolic` 是由 `Ap/Ai`（本项目的 `colPtr/rowIndex`）和
已选的 BTF/ordering 选项决定的结构分析结果；`Ax` 不属于它的输入。因此 `Ai` 中已登记的一个位置，即使本轮对应 `Ax[p] == 0.0`，对 `Symbolic` 仍是“可能非零”的结构项。固定 topology 时应复用这一个对象；每轮 NR 交给 `klu_factor` 的才是新的 `Ax`
和随数值而变的 pivot 结果。

### 3.2 `klu_numeric` 里面保存什么

`klu_factor` 返回：

```cpp
klu_numeric* numeric;
```

常用字段：

```text
numeric->Pnum  本轮数值 pivot 后的最终行置换
numeric->Pinv  Pnum 的逆置换
numeric->Udiag 本轮 U 的对角 pivot
numeric->Rs    本轮 row scaling 因子（若 scale > 0）
numeric->LUbx  每个 block 的 L/U 存储
```

这份 Numeric 只对应生成它时那一轮 `Ax`。下一轮器件小信号参数改变后，必须重新
`factor`，不能拿旧 `L/U` 解新矩阵。

## 4. `klu_defaults`：先得到一组合法控制参数

KLU 所有函数共享：

```cpp
klu_common common;
```

调用任何主要 API 前先：

```cpp
if (!klu_defaults(&common)) {
    throw runtime_error("KLU 默认参数初始化失败");
}
```

`klu_common` 同时保存控制参数、错误状态和运行统计。

当前需要先理解五个控制项：

```cpp
common.btf = 1;
common.ordering = 0;
common.scale = 2;
common.tol = 0.001;
common.halt_if_singular = 1;
```

它们分属两个阶段：`btf/ordering` 只影响 `analyze` 的结构预处理；
`scale/tol/halt_if_singular` 在每次 `factor` 时影响当前数值矩阵。

```text
btf = 1
  用 Ap/Ai 做 BTF，得到 PAQ 的上块三角形式，再逐个处理对角 block。
  0 表示不做 BTF：整个矩阵视为一个 block；AMD/COLAMD 仍会在该大 block 上执行。

ordering = 0 / 1
  0 = AMD：对每个 block 的 C+C' 结构做近似最小度排序，减少预期 fill。
  1 = COLAMD：对每个 block 的原 CSC 列结构 C 做列排序，也以减少 fill 为目标。
  两者只读结构；KLU 另有 2 = 自然顺序、3 = 用户排序函数。

scale = -1 / 0 / 1 / 2
  -1 = 不缩放，也跳过输入检查。
   0 = 不缩放，但仍检查输入。
   1 = 每行除以该行元素绝对值和。
   2 = 每行除以该行元素绝对值的最大值。

tol（KLU 会限制到 [0, 1]）
  每列数值 pivot 时，若对角候选 d 满足 |d| >= tol * m，便优先选它；
  m 是这一列候选中绝对值最大的项。否则选绝对值为 m 的 partial pivot。
  tol 越小越偏好保留对角位置；tol = 1 时对角元必须同为最大才会被保留。

halt_if_singular
  factor 发现零 pivot 时：1 = 立刻停止并返回失败；0 = 尽量继续，返回的
  Numeric 可能含零 U 对角元，通常不能当作可正常 solve 的结果。
```

### 4.1 `scale` 做了什么，为什么可能更稳定

设第 `i` 行的缩放因子为 `Rs[i]`。KLU 在 factor 中使用的是：

```text
A'(i,j) = A(i,j) / Rs[i]
b'(i)   = b(i)   / Rs[i]
```

即把原方程：

```text
A x = b
```

变成：

```text
D^(-1) A x = D^(-1) b
```

其中 `D = diag(Rs)`。这是把每个方程整体除以一个非零数；方程的解 `x` 不变。
KLU 保存 `Rs`，并在 solve 时对 RHS 做相容处理。

例如两行分别有量级 `1e12` 与 `1` 的系数：

```text
1e12*x + 1e12*y = 2e12
1*x    + 1.001*y = 2.001
```

第一行的“大”可能只来自单位或方程写法，并不表示它比第二行更可靠、更应主导
pivot 选择。按行最大值缩放后，近似成为：

```text
1*x + 1*y       = 2
1*x + 1.001*y   = 2.001
```

这样数值消元和 pivot 比较不再把 `1e12` 对 `1` 的单位差异误当成矩阵本身的数值
优势；同时减少中间运算出现上溢、下溢或“用很小的数加到极大的数上而被舍掉”的风险。

它是改善数值尺度的启发式，不是万能修复：若矩阵本身接近奇异，或方程高度相关，
row scaling 不能使它变成良态矩阵。`scale` 也只是行缩放，不等同于 MC64 的匹配、
列置换和双边缩放。

`common.status` 是每次调用后应检查的状态来源。常见状态：

```text
KLU_OK            成功
KLU_SINGULAR      数值奇异警告
KLU_OUT_OF_MEMORY 内存不足
KLU_INVALID       输入格式不合法
```

## 5. `klu_analyze`：结构分析、BTF 和 fill-reducing 排序

函数：

```cpp
klu_symbolic* klu_analyze(
    int32_t n,
    int32_t Ap[],
    int32_t Ai[],
    klu_common* common);
```

注意它没有 `Ax` 参数。因此它：

```text
能看见：矩阵维度、哪些位置有结构项
看不见：每项是 1e3、1e-20，还是当前恰好为 0
```

所以它解决的是“少 fill”，不是“数值 pivot 稳定”。

### 5.1 BTF：先把结构拆成块

BTF 是 Block Triangular Form。KLU 尝试找行列置换，使结构变成：

```text
[ B0  *   *  ]
[ 0   B1  *  ]
[ 0   0   B2 ]
```

`B0/B1/B2` 是对角 block；`R` 记录这些 block 的边界。

例如：

```text
R = [0, 2, 5]
```

表示：

```text
block 0：重排后下标 0,1
block 1：重排后下标 2,3,4
```

LU 可按 block 做，较小 block 往往减少 fill 和工作量。BTF 只由结构图决定；
它不根据本轮电导大小改变。

#### 5.1.1 源码中的“只看结构”到底是什么意思

KLU 源码的接口已经把这一点写死：

```cpp
klu_symbolic* klu_analyze(int n, int Ap[], int Ai[], klu_common* common);
```

它没有 `Ax` 参数。源码先调用：

```cpp
BTF_order(n, Ap, Ai, ...);
```

再从 `Ap/Ai` 抽取每个对角 block 的局部 CSC `Cp/Ci`，最后调用：

```cpp
AMD_order(nk, Cp, Ci, Pblk, ..., amd_Info);
// 或 COLAMD(nk, nk, ..., Ci, Cp, ...)
```

整个过程没有读取数值数组。只有后面的数值分解接口才接收它：

```cpp
klu_factor(Ap, Ai, Ax, symbolic, common);
```

因此，`Ai` 里有位置 `(i,j)` 对 symbolic 的含义是“`A(i,j)` 在未来可能非零”，不是“它在本轮必定非零”。`Ax[p] == 0.0` 不会让 analyze 忽略该位置。

对 fill 的预判也是同样的保守规则。数值消元会产生：

```text
A'(i,j) = A(i,j) - A(i,k) * A(k,j) / A(k,k)
```

symbolic 不计算这个数值，只做结构上的布尔推演：

```text
S'(i,j) = S(i,j) OR (S(i,k) AND S(k,j))
```

`S(i,j)` 只表示该位置是否在 pattern 中。若经由 `k` 的两条结构连接都存在，
就把 `(i,j)` 当成可能产生 fill；即使本轮某项为零或数值恰好相消，它也不会提前删掉这个可能性。

这不是用具体 `Ax` 精确模拟一遍 LU。它给出的是泛型数值下的结构判断和规模估计；
实际 `factor` 仍可因当前数值为零、相消或数值 pivoting 而出现不同的实际 `L/U`非零数。

### 5.2 AMD / COLAMD：在 block 内减少 fill-in

BTF 切块后，KLU 对每个对角 block 再做 AMD 或 COLAMD。

```text
Markowitz / T-W：消元过程中动态考虑某一步的 fill
AMD / COLAMD：分析阶段根据结构预先给出一个较好的整体顺序
```

KLU 的 `P/Q` 就保存这一步的结构置换。它们在固定 `Ap/Ai` 下可复用。

### 5.3 `klu_analyze` 后，原矩阵没有被调用者重排

我们把原始 CSC 的 `Ap/Ai/Ax` 交给 KLU；KLU 把它算出的 `P/Q/R` 保存在 Symbolic 中。

调用者仍保存原始 MNA 顺序：

```text
b：CircuitIndex 顺序
x：CircuitIndex 顺序
```

以后 `klu_factor` 和 `klu_solve` 使用 Symbolic 内的映射处理内部排列；外层不用
自己改 `CircuitIndex`。

### 5.4 什么时候必须重新 analyze

必须重新 analyze：

```text
1. 矩阵维度 n 变了；
2. Ap 或 Ai 变了，也就是结构 pattern 真变了；
3. 外层采用新的 MC64 行列匹配置换，并决定把它纳入 KLU 的最终排列。
```

不需要重新 analyze：

```text
普通 NR 中只有 Ax(values) 改变；
某个预留 slot 由数值 0 变成数值非零；
source stepping 只改变源值；
正常 transient 中只有历史项/器件线性化数值改变。
```

## 6. `klu_factor`：一轮数值 LU 和 numerical pivot

函数：

```cpp
klu_numeric* klu_factor(
    int32_t Ap[],
    int32_t Ai[],
    double Ax[],
    klu_symbolic* symbolic,
    klu_common* common);
```

此时 `Ap/Ai` 仍是原始 CSC 结构，`Ax` 是本轮 MNA 的 values。

KLU 会：

```text
读取 Symbolic 的固定 BTF/AMD 排列 P/Q/R
→ 对当前 Ax 做本轮 row scaling（若开启）
→ 对每个 block 做数值稀疏 LU
→ 在消元每一步选择本轮 pivot 行
→ 产生本轮 Numeric：Pnum、L、U、Udiag、Rs
```

### 6.1 factor 内部按列推进时的逻辑

对一个 block 的第 `k` 个消元步骤，概念流程是：

```text
1. 取当前结构排列下的第 k 列，读入本轮 Ax
2. 用已经得到的前 k 列 L/U 消去前面的影响
3. 得到当前候选 pivot 行及其数值大小
4. 根据本轮数值和 tol 选择 pivot 行
5. 记录这次行选择到 Pnum
6. 形成 U 的第 k 列；pivot 成为 U(k,k)
7. 以 U(k,k) 除剩余列元素，形成 L 的第 k 列
```

第 4 步每轮都会重新做。这就是 KLU `factor` 对数值稳定性的主要处理。

### 6.2 一个为什么需要 pivot 的小例子

```text
A = [ 1e-20   1 ]
    [ 1       1 ]
```

若第 0 步死板地拿 `A(0,0)=1e-20` 做 pivot，后续计算会出现巨大的除法和严重
舍入误差。

数值 pivot 会发现第 1 行的候选 `1` 大得多，于是交换行，优先用它做 pivot。
这次行交换记录在本轮：

```text
numeric->Pnum
```

下一轮若矩阵数值变成别的形态，`klu_factor` 可以产生另一份 `Pnum`。

### 6.3 `tol` 的角色

KLU 不必每一步都机械地取绝对值最大的候选。电路矩阵常有有意义的对角项，保留
对角 pivot 往往对稀疏性和效率有利。

```text
tol 较小：更容易接受对角候选
tol 较大：对角候选必须相对更好，才会保留
```

若对角候选不满足数值要求，factor 会寻找其他行 pivot。这里的 pivot 是 block 内
的数值 row pivot，不是 AMD/COLAMD 的结构列排序，也不是 MC64 全局匹配。

### 6.4 `factor` 与“每轮 NR”的关系

固定 topology 时：

```text
analyze：一次
factor：每一轮新 Ax 一次
solve：每次需要解 RHS 一次
```

这正是当前项目的默认策略。每轮 factor 前要释放上一轮 Numeric，避免同时持有两份
L/U；Symbolic 保留。

## 7. `klu_solve`：KLU 怎样把内部排列还原成原问题的解

函数：

```cpp
int klu_solve(
    klu_symbolic* symbolic,
    klu_numeric* numeric,
    int32_t ldim,
    int32_t nrhs,
    double B[],
    klu_common* common);
```

`B` 是输入输出数组：

```text
调用前：B 放原始方程 A x = b 的 b
调用后：B 被覆盖为同一原始变量顺序的 x
```

`ldim` 是每个 RHS 的长度。只有一个 RHS 时：

```cpp
ldim = n;
nrhs = 1;
```

内部概念流程：

```text
原始 b
→ 按本轮 scaling、Symbolic P/Q、Numeric Pnum 转成内部排列
→ BTF block 依次前代/回代
→ 逆置换
→ 原始 CircuitIndex 顺序的 x
```

因此：

```cpp
vector<double> solution = rhs;
klu_solve(symbolic, numeric, n, 1, solution.data(), &common);
return solution;
```

外层传入的 `rhs` 不会被修改，因为我们先复制到 `solution`；KLU 本身会原地覆盖它收到
的 `B`。

同一个 Numeric 对多个 RHS：

```cpp
x1 = solve(b1);
x2 = solve(b2);
```

不需要再次 factor。只有 A 的 `Ax` 变了才需要新 factor。

### 7.1 `klu_tsolve`

```cpp
klu_tsolve(...)
```

用于解：

```text
A^T x = b
```

它不是普通正向 SPICE 求解的主接口，但做伴随灵敏度、某些 adjoint 分析时会有用。

## 8. `klu_refactor`：它快在哪里，为什么当前不用

函数：

```cpp
int klu_refactor(Ap, Ai, Ax, symbolic, numeric, common);
```

前提是已经有一次成功的 `klu_factor`，且 `Ap/Ai` 完全相同。

它会复用已有 Numeric 中的结构，尤其是已有的：

```text
Pnum / Pinv
L/U 的存储布局
```

因此 refactor 内部每一个消元步骤都相当于：

```text
按旧 Pnum 的行顺序散射本轮 Ax
→ 消元
→ 直接取固定位置为 pivot U(k,k)
→ 继续
```

关键点：

```text
它不会在本轮候选行中重新搜索 pivot。
```

所以：

```text
klu_factor：每一列/每一消元步骤都会基于本轮数值重新 pivot
klu_refactor：从第一步到最后一步都固定旧 Pnum，不重新 numerical pivot
```

对数值变化很小、已验证稳定的序列，refactor 可能很快；但普通 NR 的器件导通状态、
小信号导数和矩阵条件可能变化明显。当前 lspice 不把它放在默认路径。

## 9. 内存释放：`klu_free_numeric` 与 `klu_free_symbolic`

每轮 fresh factor 前：

```cpp
if (numeric != nullptr) {
    klu_free_numeric(&numeric, &common);
}
numeric = klu_factor(...);
```

分析结束或 pattern 改变时：

```cpp
klu_free_numeric(&numeric, &common);
klu_free_symbolic(&symbolic, &common);
```

先 Numeric 后 Symbolic，因为 Numeric 的含义依赖 Symbolic。

项目由 `SparseLuFactorization::Impl` 的析构函数和 `clearNumeric()` 负责这些释放，
外层 solver 不直接管理裸 KLU 指针。

## 10. 当前项目封装怎样对应 KLU 原始 API

项目不让 solver 直接碰 KLU 指针，而是提供：

```cpp
SparseLuFactorization lu;

lu.analyze(csc);          // 内部 klu_defaults + klu_analyze
lu.factorize(csc.values); // 内部 fresh klu_factor
vector<double> x = lu.solve(b); // 内部复制 b，再 klu_solve
```

对应表：

| 项目接口 | KLU 原始调用 | 生命周期 |
| --- | --- | --- |
| `lu.analyze(csc)` | `klu_defaults` + `klu_analyze` | pattern 建立后一次 |
| `lu.factorize(values)` | `klu_free_numeric` + `klu_factor` | 每轮新 Ax |
| `lu.solve(b)` | `klu_solve` | 每个 RHS |
| 对象析构 | `klu_free_numeric` + `klu_free_symbolic` | 结束时 |

当前封装刻意令 `factorize` 只接收 `values`，而不是另一份完整 CSC：

```text
它已经在 analyze 时保存 Ap/Ai。
后续调用无法偷偷换掉结构 pattern。
```

若 topology 改变，应该创建/重新 analyze 新的 KLU solver，而不是把另一份 `Ap/Ai`
塞入当前 Numeric。

## 11. `klu_analyze_given`：将来接 MC64 时的接口

函数：

```cpp
klu_analyze_given(n, Ap, Ai, P, Q, &common);
```

它让调用方给 KLU 行列置换 `P/Q`。将来 MC64 会根据当前 Ax 做 matching/scaling，
可能给出新的匹配置换；这时外层可研究：

```text
原始 CSC
→ MC64 的匹配/缩放/置换
→ 组合 MC64 与 AMD/METIS 的排列
→ analyze_given 或构造预处理后的 CSC 再 analyze
→ factor / solve
```

这是后续 `SparseLU/MC64` 模块的工作，不属于当前 KLU 基础调用链。

## 12. factor 完成后的数值诊断

KLU 提供一些诊断函数；它们不参与求解主链，但能判断 factor 是否健康。

```cpp
klu_rcond(symbolic, numeric, &common);
// common.rcond = min(abs(diag(U))) / max(abs(diag(U)))
```

`rcond` 很便宜，是基于 U 对角项的粗略指标；太小意味着 pivot 尺度差异大。

```cpp
klu_rgrowth(Ap, Ai, Ax, symbolic, numeric, &common);
// common.rgrowth = reciprocal pivot growth
```

它比较分解前后的元素增长；通常越接近 1 越安心。

```cpp
klu_condest(Ap, Ax, symbolic, numeric, &common);
// common.condest = 1-范数条件数估计
```

它更贵，但比 `rcond` 更接近“该线性系统条件是否很坏”。

```cpp
klu_flops(symbolic, numeric, &common);
// common.flops = 本轮 numeric factor 的浮点操作估计
```

以后可以用这些量决定是否触发 Gmin、source stepping 或重新 MC64；第一版不应每轮把
所有昂贵诊断都打开。
