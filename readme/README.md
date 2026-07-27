# lspice

`lspice` 是一个用于学习 SPICE solver的 C++ demo 项目。当前初步实现了dc求解和trans求解。

代码、网表、输出和学习笔记放在一起，主要是便于自己学习。

## 当前功能

### Netlist 和器件

当前 parser 支持：

```text
R, C, L
V, I
E, F, G, H
D
Q
M
.MODEL
```

非线性器件目前包括：

- diode companion model
- MOSFET Level 1 companion model
- 简单 Ebers-Moll BJT companion model

MNA 矩阵内部以行单链表形式保存为稀疏矩阵，但当前求解阶段仍然会转成 dense matrix（手写LU分解用dense更好实现），再用 Gauss row pivoting LU 求解。这一点是后续可能会替换的地方。

### DC 单工作点求解

单工作点电路默认使用下面的 fallback 顺序：

```text
NR
-> damped NR
-> source stepping
-> junction gmin stepping
-> homotopy
```

也就是说，普通 NR 能收敛就直接结束；如果失败，再逐级尝试更强的 continuation/辅助电路策略。

可以强制指定某一种单解策略：

```bash
./build/lspice_nonlinear_dc component/dc/netlists/stress_01_forward_diode_hard.sp --only nr
./build/lspice_nonlinear_dc component/dc/netlists/stress_01_forward_diode_hard.sp --only damped
./build/lspice_nonlinear_dc component/dc/netlists/stress_01_forward_diode_hard.sp --only source
./build/lspice_nonlinear_dc component/dc/netlists/stress_03_mos_cascode_no_mid_leak.sp --only gmin
./build/lspice_nonlinear_dc component/dc/netlists/stress_04_cmos_inverter_trip.sp --only homotopy
```

### 多解 DC 求解

多稳态电路不走单工作点 fallback，而是直接使用多解 homotopy：

```bash
./build/lspice_nonlinear_dc component/dc/netlists/sfu_schmitt1_bjt.sp --multi homotopy
```

也可以写成：

```bash
./build/lspice_nonlinear_dc component/dc/netlists/sfu_schmitt1_bjt.sp --multi-homotopy
```

单解 homotopy 到第一个 `t=1` crossing 后就结束；多解 homotopy 会继续沿曲线追踪，记录后续所有到达 `t=1` 的候选解，直到达到最大 arclength 步数、最大解数或追踪失败。

## 构建和运行

```bash
cmake -S . -B build
cmake --build build
```

查看 nonlinear DC 命令：

```bash
./build/lspice_nonlinear_dc --help
```

当前主要入口：

```text
lspice_linear_dc       线性 DC
lspice_nonlinear_dc    非线性 DC、单工作点策略、多解 homotopy
lspice_transient       BE/TR 自适应步长瞬态分析
lspice_device_smoke    器件模型 smoke test
```

### Transient

瞬态分析默认使用 BE，也可以在命令行选择 TR：

```bash
./build/lspice_transient component/trans/netlists/rlc_pulse_response.sp --method be
./build/lspice_transient component/trans/netlists/rlc_pulse_response.sp --method tr
```

支持 BE/TR 自适应步长瞬态分析；`.PROBE` 结果会写入对应 output 目录。测试电路、结果和已知限制见下方 `lab/trans_analysis.md`。

## DC 使用方式

DC求解，直接给一个网表时，它会按默认单工作点 fallback 顺序求 DC operating point：

```bash
./build/lspice_nonlinear_dc component/dc/netlists/stress_04_cmos_inverter_trip.sp
```

默认顺序是：

```text
NR -> damped NR -> source stepping -> junction gmin stepping -> homotopy
```

如果想单独观察某一种收敛策略，可以用 `--only`：

```bash
./build/lspice_nonlinear_dc component/dc/netlists/stress_01_forward_diode_hard.sp --only nr
./build/lspice_nonlinear_dc component/dc/netlists/stress_01_forward_diode_hard.sp --only damped
./build/lspice_nonlinear_dc component/dc/netlists/stress_01_forward_diode_hard.sp --only source
./build/lspice_nonlinear_dc component/dc/netlists/stress_03_mos_cascode_no_mid_leak.sp --only gmin
./build/lspice_nonlinear_dc component/dc/netlists/stress_04_cmos_inverter_trip.sp --only homotopy
```

如果是多稳态电路，直接用多解 homotopy：

```bash
./build/lspice_nonlinear_dc component/dc/netlists/sfu_schmitt1_bjt.sp --multi homotopy
```

多解 homotopy 可以调整 arclength 追踪参数：

```bash
./build/lspice_nonlinear_dc component/dc/netlists/sfu_schmitt1_bjt.sp \
    --multi homotopy \
    --max-steps 500 \
    --max-solutions 8 \
    --step-initial 0.05 \
    --step-max 0.2
```

命令最后还可以追加变量名，用来打印迭代 trace。例如：

```bash
./build/lspice_nonlinear_dc component/dc/netlists/stress_04_cmos_inverter_trip.sp V(OUT) I(VDD)
```

完整参数可以看：

```bash
./build/lspice_nonlinear_dc --help
```

## 收敛策略

DC 的默认 fallback 顺序为 `NR -> damped NR -> source stepping -> junction gmin stepping -> homotopy`。各算法只保留实现名称如下；参数和实验细节见 `lab/dc_lab_analysis.md`。

| 策略 | 当前采用的算法 |
| --- | --- |
| NR | Newton-Raphson，直接接受完整 Newton step。 |
| Damped NR | Newton-Raphson + 基于残差 merit function 的 Armijo backtracking line search。 |
| Source stepping | 独立源 continuation；每个源缩放子问题用 damped NR 作为 corrector。 |
| Junction gmin stepping | 对 diode/MOS PN junction 的局部 `gmin` 做 continuation，不是全节点 global gmin stepping。 |
| Homotopy | modified fixed-point homotopy；tangent predictor + pseudo-arclength corrector + determinant-sign direction check。 |

瞬态非线性步同样采用 Newton-Raphson，并在失败后使用 Armijo-damped NR；收敛同时检查变量更新量和 MNA residual。当前 MOS1 电荷模型在分段边界的限制及 SRAM 复现实验见 `lab/trans_analysis.md`。

## 测试网表与实验记录

| 分析类型 | 网表 | 输出 | 实验记录 |
| --- | --- | --- | --- |
| DC | `component/dc/netlists` | `component/dc/output` | `lab/dc_lab_analysis.md` |
| Transient | `component/trans/netlists` | `component/trans/output` | `lab/trans_analysis.md` |

README 只保留入口和当前实现概览；具体测试电路、运行结果、失败案例与分析均在对应 lab 文档中维护。

## Transient 实现

瞬态求解采用 companion model，将储能器件离散后 stamp 到每一步的 MNA 系统中。当前支持两种单步积分法：

| 方法 | 伴随模型 |
| --- | --- |
| BE（Backward Euler） | 一阶后向欧拉 companion model。 |
| TR（Trapezoidal Rule） | 二阶梯形 companion model。 |

TR 在仿真起点及独立源 PULSE 断点之后先走一步 BE，以重新建立所需历史量；求解器也会将时间步截到 PULSE 的边沿、上升沿、下降沿等断点上，避免跨越源的不连续点。

### 自适应步长与 LTE

LTE 由非均匀历史时间点上的 divided difference 估计。对阶数为 \(p\) 的积分方法，取 \(p+1\) 阶差商近似 \(x^{(p+1)}\)，再估计局部截断误差：

\[
\operatorname{LTE}\approx C h^{p+1}\left|x^{(p+1)}\right|
\]

其中 BE 使用二阶导数估计，TR 使用三阶导数估计。求解器以受控变量中最大的 \(\operatorname{LTE}/\operatorname{tolerance}\) 决定接受或拒绝当前步；接受时增大或保持步长，拒绝时缩步并重算。下一个步长按误差阶的反比律计算：

\[
h_{new}=h\cdot \mathrm{safety}\cdot
\left(\frac{1}{\mathrm{normalizedError}}\right)^{1/(p+1)}
\]

并对单次增长或缩小的倍率施加边界。LTE 控制的变量为节点电压和电感支路电流。

### 非线性器件与当前限制

非线性瞬态器件目前采用 MOS Level-1 模型及 Meyer 电容模型；每个时间步通过 Newton-Raphson 求解，失败时使用 Armijo-damped NR。非 `UIC` 的非线性瞬态会先求 DC operating point，并直接复用 DC 单工作点求解器及其完整 fallback 策略；不另设 transient 专用的 DC 算法。`UIC` 下则直接使用初始条件。

当前 Meyer 分段电容直接构造端口电荷，在工作区边界可能使总电荷和 Jacobian 不够连续；这会导致严格收敛条件下反复缩步。具体 SRAM 复现、Newton 改动的效果和后续模型修复方向记录在 `lab/trans_analysis.md`。

## 后续计划

后续主要有三条主线。

### 1. 在现有 DC/Transient 基础上学习 PTA

已有 DC operating point 和单步 transient 求解器后，下一步学习并实现 pseudo-transient analysis（PTA），把 DC 收敛问题放到受控的动态演化框架中理解，并比较它和现有 continuation 策略的边界与作用。

### 2. 整理 DC/Transient 共用代码与 MNA 接口

优先整理 DC 和 transient 已经重复或概念相同的部分：MNA index、stamp/残差操作、非线性迭代、线性系统求解入口和结果结构。MNA 操作应留出清晰接口，使矩阵存储、稀疏线性求解和矩阵预处理能够在后续接入，而不反向侵入器件模型和分析控制流。

后续在这个边界上接入 sparse linear solver、symbolic/numeric factorization、MC64 scaling/matching 以及 METIS / AMD / MMD 等重排与预处理。

### 3. Homotopy 的数学原理和电路语义

继续理解 homotopy 的两面：

- 数学上：modified FP homotopy、arclength continuation、regularity、turning point、多解路径和方向检查；
- 电路上：辅助矩阵 `G_h` 到底对应什么图像，source/gmin/homotopy 各自改变了什么电路，哪些模拟单元可以提供更好的初值或辅助路径。

还会继续核对 Homotopy 相关证明，并研究当前对方程行与辅助矩阵的重排，能否对应 Yamamura 论文中用于有界性论证的 `G` 构造，并在其前提下给出解曲线有界性的证明。这里是待验证的问题，不预设“重排一定保留或产生该有界性”。

### 4. 基于内部测试集反复实验

基于实验室内部测试集多做 DC 和 transient 实验，熟悉从网表、求解日志到波形/工作点检查的完整流程；通过失败 case 发现边界条件、积累直觉，并寻找后续实现的具体切入点。

### 附加任务：整理代码和笔记

还有一个很现实的任务：整理代码和笔记。

代码和 notes 都开始有一点“屎山”味道了（无奈）。

代码侧主要是将 DC/Transient 的共用部分合并，并将工具层、算法层和分析控制流尽量分开；会参考 ngspice 等开源 solver 的模块边界和工程组织。这样后续增加 PTA、稀疏矩阵或新的积分/收敛算法时，不必在同一处反复改动。

笔记侧主要是统一符号、术语和推导链路。现有内容来自多本书和论文，记号并不完全一致；会在整理代码与笔记的过程中回看、校对并复习，而不是只搬运结论。

原有的ideas换成了lab，里面记录了一些我已经跑过的例子和个人想法。所以其实ideas都在lab里了（笑）。


