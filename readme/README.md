# lspice

`lspice` 是一个用于学习 SPICE solver的 C++ demo 项目。当前重点在 DC operating point：从最基础的 Newton-Raphson 出发，逐步加入 damped NR、source stepping、junction gmin stepping 和 homotopy continuation，并用一组模拟电路测试这些方法的收敛行为。

代码、网表、输出和学习笔记放在一起，用来把数学推导、MNA stamp、器件伴随模型和具体电路语义对应起来。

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
lspice_device_smoke    器件模型 smoke test
```

## Solver 使用方式

最常用的是 nonlinear DC solver。直接给一个网表时，它会按默认单工作点 fallback 顺序求 DC operating point：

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

### 1. NR

普通 Newton-Raphson 每轮根据当前工作点生成 companion model，得到线性化后的 MNA：

```text
A(x^k) x^{k+1} = b(x^k)
```

然后直接接受完整 Newton 步。这里的 `A(x^k)` 就是当前非线性残差的 Jacobian；器件 companion model 中的等效电流源进入 RHS，不进入矩阵。

这个方法最快，但对初值最敏感。

### 2. Damped NR

Damped NR 使用 Armijo line search。每轮先求完整 Newton candidate，然后只接受：

```text
x_next = x_old + alpha * (candidate - x_old)
```

其中 `alpha` 从 `1` 开始。如果不满足 Armijo 条件，就不断乘以当前配置的 backtracking factor。当前默认：

```text
backtrackingFactor = 0.5
armijoCoefficient = 1e-4（armijo条件内部自带的c）
minimumLineSearchScale = 1e-8
```

所以实际行为是：

```text
alpha = 1
如果真实非线性残差下降不够：
    alpha *= 0.5
继续尝试
```

它不再使用简单的最大电压步长限制，而是根据真实残差决定这一步能走多远。

### 3. Source stepping

Source stepping 把独立源乘上路径参数：

```text
lambda: 0 -> 1
```

在 `lambda=0` 时先求所有独立源为零的问题，然后逐步恢复到原始电路。每一个 `lambda` 子问题仍然调用 damped NR，并用上一层的解作为下一层初值。

当前代码用 NR 迭代次数判断 source step 是否可以放大：

```text
sourceStepInitial = 0.1
sourceStepGrowth = 10.0
sourceStepMin = 1e-3
sourceStepGrowthIterationLimit = 10
```

逻辑是：

```text
如果当前 lambda 子问题收敛：
    接受这个解
    如果本轮 NR iterations <= 10:
        step *= 10
    否则:
        step 保持不变

如果当前 lambda 子问题失败：
    step *= 0.5
    如果 step < 1e-3:
        source stepping 失败
```

所以 source stepping 的步长判断不是直接看电路拓扑，也不是看 homotopy 曲线几何，而是把“这一层 NR 收敛用了多少次迭代”当成路径难度的粗略指标。

### 4. Junction gmin stepping

当前实现的是 junction gmin stepping，不是全节点对地的 global gmin stepping。

它会临时覆盖 diode/MOS PN junction 的 `gmin`，让高阻内部节点先获得一些小信号泄放路径，然后逐步把 `gmin` 降回目标值。

当前默认：

```text
junctionGminInitial = 1e-3
junctionGminTarget = 1e-12
junctionGminReduction = 0.005
```

也就是每次成功后：

```text
gmin = max(target, gmin * 0.005)
```

这个倍率是目前测试网表下调出来的经验值。它比 `0.1` 激进很多，在 stress03/stress05 这类 cascode/high-Z internal node 电路上能明显减少层数。

### 5. Homotopy

当前 homotopy 使用 modified fixed-point homotopy：

```text
h(x,t) = t * f(x) + (1 - t) * A_h * (x - x0)
```

其中：

```text
f(x): 原始 DC 方程残差
x0: 初始点
t: homotopy 参数，目标是到达 t=1
```

当前代码里的 `A_h` 是一个对角矩阵：

```text
V(...) 变量，对角元 +1
I(...) 变量，对角元 -1
```

这里的 `V(...)` 是节点电压未知量，`I(...)` 是 MNA 里独立电压源等引入的支路电流未知量。这个符号结构来自 modified FP homotopy 的 `diag(+I_N, -I_M)`。

曲线追踪部分目前实现的是：

```text
tangent predictor
+ pseudo-arclength corrector
+ determinant sign direction check
+ adaptive arclength step
```

也就是说，现在是 pseudo-corrector，不是正式 ODE/path integration。Chua 这类路径更绕的多解问题，很可能需要后续补 ODE/path integration、event detection 或 endgame 之类的技术。

## 测试网表和实验结果

主要测试网表放在：

```text
component/dc/netlists
```

对应输出放在：

```text
component/dc/output
```

详细分析放在：

```text
notes/dc_lab_analysis.md
```

### 单工作点电路

目前跑过的普通 DC/stress case 包括：

- 正向二极管硬导通
- Zener breakdown knee
- MOS cascode 无中间泄放
- MOS cascode 加中间泄放
- CMOS inverter trip point
- cascoded differential pair
- MOS tail current source differential pair
- feedback common-source

这些 case 主要用来观察不同收敛策略的电路图像：

- diode/zener 主要体现 Newton 步长控制问题；
- cascode/high-Z internal node 主要体现小信号锚点问题；
- cascoded differential pair 暴露了电流源、current mirror、cascode stack 同时存在时的冷启动困难；
- 加入很弱的物理泄放路径或语义弱连接后，MNA companion model 会更早进入合理工作区。

其中某些优化带有明显电路语义，目前还是人为写死的实验性质：

- cascode 中间节点可以用弱连接或语义初值帮助建立合理工作区；
- current mirror 的 diode-connected 管可以把 drain/gate 近似看成应该相近；
- 对 cascoded differential pair，`TAIL-TAILG`、`MID-TAIL`、`PCAS-VDD` 这类 weak ties 可以让辅助问题更贴近电路结构。

这些不是通用自动识别算法，目前只是为了验证“电路语义能否帮助 DC 收敛”。

### 多稳态电路

多解 homotopy 已经用于：

- CMOS latch 
- SFU BJT Schmitt 1
- SFU BJT Schmitt 2
- MOS feedback CMOS Schmitt
- cascode feedback CMOS Schmitt
- SFU Chua BJT

目前结果：

- 两个 SFU Schmitt 电路能抓到 3 个 DC 解；
- 两个 CMOS Schmitt 电路能抓到 3 个 DC 解；
- latch 的对称/非对称版本能反映强正反馈下的分支选择问题；
- SFU Chua 目前只能抓到 1 个解，不能说明原电路只有一个解，只说明当前 pseudo-arclength corrector/path tracing 还不够强。

Chua 也和 SFU MATLAB homotopy 代码做过对照。差异主要有两点：

1. SFU MATLAB 例子里的辅助矩阵更像缩放单位矩阵，例如 `1e-3 * I`；当前代码用的是 modified FP homotopy 的 `diag(+1, -1)`。
2. 即使临时换成 MATLAB 风格的 `A`，当前实现仍然推进太慢，说明核心瓶颈更可能在路径追踪/corrector，而不是只在 `A_h` 的选取。

## 后续计划

后续主要有三条主线。

### 1. 数值 ODE、ODE corrector、TRAN 和 PTA

先复习数值微分方程，再回到 homotopy path tracing：

- 实现更正式的 ODE/path integration corrector；
- 用更可靠的 path integration 改善 Chua 这类多解追踪；
- 在数值微分方程基础上实现 transient analysis；
- 进一步实现 pseudo-transient analysis，把 DC 收敛和动态系统视角连起来。

### 2. Parser、稀疏求解和矩阵预处理

当前 dense LU 已经不适合继续扩展。后续需要引入更可靠的基础设施：

- 更完整的 parser；
- sparse linear solver；
- MC64 scaling/matching；
- METIS / AMD / MMD 等 ordering；
- 更清楚地区分 symbolic factorization 和 numeric factorization。

### 3. Homotopy 的数学原理和电路语义

继续理解 homotopy 的两面：

- 数学上：modified FP homotopy、arclength continuation、regularity、turning point、多解路径和方向检查；
- 电路上：辅助矩阵 `A_h` 到底对应什么图像，source/gmin/homotopy 各自改变了什么电路，哪些模拟单元可以提供更好的初值或辅助路径。

目前最大的感受是：只看数学推导会太宏观（其实我感觉还是证明看不懂导致的），只看代码又容易失去结构。这个项目的目标就是把两者对齐到每一轮 MNA stamp、每一次 Newton update 和每一个电路 case 上。

### 附加任务：整理代码和笔记

还有一个很现实的任务：整理代码和笔记。

代码和 notes 都开始有一点“屎山”味道了（无奈）。

代码侧主要需要：

- 梳理 nonlinear solver 的入口、策略调度和输出逻辑；
- 区分正式 solver 代码和实验性 semantic x0 / weak ties 代码；
- 整理单解 homotopy 和多解 homotopy 的数据结构；
- 把重复的小工具函数、结果结构、trace 输出统一一下；
- 在继续加 ODE/sparse/TRAN 之前，先让 DC 部分的边界更清楚。

笔记侧主要需要：

- 把学习过程中的临时理解和最终稳定理解分开；
- 把数学推导、代码对应、实验分析拆成更清楚的层次，现在符号因为看了不同版本的论文和书，所以符号也需要统一；
- 删除重复内容，保留真正踩坑后得到的关键点；
- 让 `dc_lab_analysis.md`、`dc收敛方法.md`、`homotopy学习笔记.md`、`arclength学习笔记.md` 之间的职责更明确。

短期目标不是把所有东西写得很漂亮，而是避免后续自己看不懂自己写的东西。

本周暂时不单独写 `idea` 文档，因为主要想法已经分散写进 README 和笔记里了，尤其是 `notes/dc_lab_analysis.md`。
