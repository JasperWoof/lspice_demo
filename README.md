# lspice

`lspice` 是一个用于学习 SPICE solver的 C++ demo 项目。当前初步实现了dc求解和trans求解。

代码、网表、输出和学习笔记放在一起，主要是便于自己学习。

## 当前功能

### Netlist 和器件

网表不区分大小写，节点 `0` 是地。数值支持常见 SPICE 后缀：`T`、`G`、`MEG`、`K`、`M`、`U`、`N`、`P`、`F`；`*`、`;`、`%`、`$` 可作注释，行首 `+` 可续接上一行。

目前支持的元件卡及格式如下。`n+`/`n-` 分别是元件的正、负端节点；方括号表示可选项。

```text
Rname n+ n- resistance
Cname n+ n- capacitance [IC=value]
Lname n+ n- inductance [IC=value]

Vname n+ n- dcValue
Vname n+ n- DC dcValue
Vname n+ n- PULSE(v1 v2 [td [tr [tf [pw [per]]]]])
Vname n+ n- SIN(vo va freq [td [theta [phase]]])
Vname n+ n- PWL(t0 v0 [t1 v1 ...])
Iname n+ n- dcValue
Iname n+ n- DC dcValue
Iname n+ n- PULSE(i1 i2 [td [tr [tf [pw [per]]]]])
Iname n+ n- SIN(io ia freq [td [theta [phase]]])
Iname n+ n- PWL(t0 i0 [t1 i1 ...])

Ename out+ out- ctrl+ ctrl- voltageGain
Gname out+ out- ctrl+ ctrl- transconductance
Fname out+ out- controlVoltageSourceName currentGain
Hname out+ out- controlVoltageSourceName transresistance

Dname anode cathode modelName [area | AREA=area] [M=multiplier]
Qname collector base emitter modelName [area | AREA=area] [M=multiplier]
Mname drain gate source bulk modelName
    [W=width] [L=length] [M=multiplier]
    [AD=area] [AS=area] [PD=perimeter] [PS=perimeter]
    [NRD=squares] [NRS=squares]

.MODEL modelName D|DIODE (parameter=value ...)
.MODEL modelName NPN|PNP|BJT (parameter=value ...)
.MODEL modelName NMOS|PMOS|MOS|MOS1 (parameter=value ...)
.MODEL modelName MOS2 (parameter=value ...)
.MODEL modelName NMOS|PMOS|MOS (LEVEL=2 parameter=value ...)

.PARAM name=expression [name=expression ...]
.SUBCKT subcktName pin1 pin2 ... [PARAMS: name=default ...]
Xinstance node1 node2 ... subcktName [PARAMS: name=value ...]
.ENDS [subcktName]
```

`E/G` 是电压控制源，`F/H` 的控制量是名为 `controlVoltageSourceName` 的独立电压源支路电流。`SIN` 支持标准的偏置、幅度、频率、延迟、阻尼和相位参数；`PWL` 在相邻时间点之间线性插值，并把拐点交给瞬态步进器。

文本层读取完后会先进行预处理：顺序求值 `.PARAM`（支持 `+ - * /`、括号、`sqrt/abs/exp/log/sin/cos/tan/pow/min/max` 与 SPICE 数值后缀），收集 `.SUBCKT`，递归展开 `X` 实例并给内部节点/元件改名。展开后的扁平网表才进入模型与元件实例的两遍语义扫描。

`D/Q/M` 的 `modelName` 必须对应一条 `.MODEL`。模型与当前识别的参数如下：

- 二极管：`IS`、`N`、`BV`、`GMIN`、`CJO`/`CJ`、`VJ`/`PB`、`M`/`MJ`、`FC`、`TT`。
- BJT：简单 Ebers--Moll 模型，支持 `IS`、`AF`/`ALPHA_F`、`AR`/`ALPHA_R`、`N`、`GMIN`，以及瞬态结电容参数 `CJE`、`CJC`、`VJE`、`VJC`、`MJE`、`MJC`、`FC`、`TF`、`TR`。
- MOS Level 1：支持 `KP`、`VTO`/`VT0`、`LAMBDA`/`LAMB`、`GAMMA`、`PHI`、`IS`/`JS`、`N`、`GMIN`、`W`、`L`、`CBS`、`CBD`、`CJ`、`CJSW`、`PB`/`VJ`、`MJ`、`MJSW`、`FC`、`CGSO`、`CGDO`、`CGBO`、`COX`、`TOX`、`RD`、`RS`、`RSH`。
- MOS Level 2：独立于 Level 1 解析；除上述共同参数外，还支持 `LD`、`U0`、`NSUB`、`NSS`、`NFS`、`DELTA`、`UEXP`、`UCRIT`、`VMAX`、`XJ`、`NEFF`。`RD/RS` 或 `RSH*NRD/NRS` 有效时，模型会自动加入 D′/S′ 内部节点和对应的串联电阻。

瞬态控制命令为：

```text
.TRAN step stop [start] [UIC]
.DC sourceName start stop step
.OP
.PSTRAN [convval=value initstep=value minstep=value maxstep=value tau=value ...]
.TEMP celsius
.OPTIONS DELMAX=value [RELTOL=value VNTOL=value ABSTOL=value ITL4=value ...]
.IC V(node)=value [I(branch)=value ...]
.PROBE V(node) [I(voltageSourceOrInductor) ...]
.PRINT DC V(node) [V(node,node) I(source) ...]
.END
```

`.OP` 对 DC runner 表示单工作点（没有 `.DC` 时也是默认行为）。`.DC` 会逐点改写指定独立电压/电流源并输出 `.PRINT DC` 请求；目前其输出表达式支持 `V(node)`、`V(node,node)`、`I(source)`。

`.PSTRAN` 被映射到 CEPTA：若命令行未强制指定策略，DC runner 选择 CEPTA，并接收 `initstep/minstep/maxstep/tau/convval`（以及 `endtime`）中和当前实现同义的设置。`.TEMP` 会转换为 K 后传给 DC 与 transient；`.OPTIONS` 中 `DELMAX/RELTOL/VNTOL/ABSTOL` 会作用于 transient，`RELTOL/VNTOL/ABSTOL/ITL4` 会作用于 DC。`.WIDTH` 和只影响传统列表输出的选项会被识别但不改变方程。`.PRINT AC` 可以解析，但 AC 小信号分析器尚未实现。

### 求解器

MNA 工作矩阵先以按列链表组装，再压缩为 CSC（Compressed Sparse Column）格式送入 SuiteSparse 的 KLU。对于固定拓扑，CSC 的非零结构只做一次 symbolic analysis；之后每轮 Newton 或瞬态迭代只更新数值并重新做 numeric factorization。

KLU 的 symbolic 阶段先做 BTF（Block Triangular Form）分块，再以 AMD（Approximate Minimum Degree）降低各块 LU 分解的 fill-in；numeric 阶段在该结构上做带主元选择的稀疏 LU 分解，最后求解 MNA 方程 `A x = b`。

### DC 单工作点求解

单工作点电路默认使用下面的 fallback 顺序：

```text
NR
-> damped NR
-> source stepping
-> junction gmin stepping
-> ground gmin stepping
-> homotopy
```

也就是说，普通 NR 能收敛就直接结束；如果失败，再逐级尝试更强的 continuation/辅助电路策略。

可以强制指定某一种单解策略：

```bash
./build/lspice_nonlinear_dc component/dc/test/netlists/stress_01_forward_diode_hard.sp --only nr
./build/lspice_nonlinear_dc component/dc/test/netlists/stress_01_forward_diode_hard.sp --only damped
./build/lspice_nonlinear_dc component/dc/test/netlists/stress_01_forward_diode_hard.sp --only source
./build/lspice_nonlinear_dc component/dc/test/netlists/stress_03_mos_cascode_no_mid_leak.sp --only gmin
./build/lspice_nonlinear_dc component/dc/test/netlists/stress_03_mos_cascode_no_mid_leak.sp --only ground-gmin
./build/lspice_nonlinear_dc component/dc/test/netlists/stress_04_cmos_inverter_trip.sp --only homotopy
```

#### 收敛策略

各策略的当前实现如下；参数和实验细节见 `lab/dc_lab_analysis.md`。

| 策略 | 当前采用的算法 |
| --- | --- |
| NR | Newton-Raphson，直接接受完整 Newton step。 |
| Damped NR | Newton-Raphson + 基于残差 merit function 的 Armijo backtracking line search。 |
| Source stepping | 独立源 continuation；每个源缩放子问题用 damped NR 作为 corrector。 |
| Junction gmin stepping | 对 diode/MOS PN junction 的局部 `gmin` 做 continuation，不是全节点 global gmin stepping。 |
| Ground gmin stepping | 对每个非地节点电压未知量到地加入 `gmin`，再逐步减小该辅助导纳。 |
| PTA | 仅由 `--PTA-only` 显式启用，不加入默认 fallback。当前为 CEPTA：独立 V 源串入 `L0 || Gv`（GVL）；独立 I 源、BJT 的 B-C/B-E 支路及 MOS 的 G-D'/G-S' 支路并联 `Rv + C0`（RVC）。`Rv/Gv` 随 pseudo-time 指数增大，最终使 RVC 开路、GVL 短路。每个 pseudo-step 由 damped NR corrector 求解，内层 NR 在 7 轮以内才放大步长。 |
| Homotopy | modified fixed-point homotopy；tangent predictor + pseudo-arclength corrector + determinant-sign direction check。 |

CEPTA 可用 `--only cepta` 强制启用。为 benchmark 调参时，可覆写 `--cepta-h0`、`--cepta-c0`、`--cepta-rv0`、`--cepta-l0`、`--cepta-gv0`、`--cepta-tau` 和 `--cepta-grow`；其中 `--cepta-tau` 是 \(R_v/G_v\) 指数增长的实际伪时间常数 \(T\)，不随 \(h_0\) 改变。MOS 始终在 G-D' 与 G-S' 支路各插入一条 RVC，符合 Honbun 图 3-1 的标准 CEPTA 插入规则。

### 多解 DC 求解

多稳态电路不走单工作点 fallback，而是直接使用多解 homotopy：

```bash
./build/lspice_nonlinear_dc component/dc/test/netlists/sfu_schmitt1_bjt.sp --multi homotopy
```

也可以写成：

```bash
./build/lspice_nonlinear_dc component/dc/test/netlists/sfu_schmitt1_bjt.sp --multi-homotopy
```

单解 homotopy 到第一个 `t=1` crossing 后就结束；多解 homotopy 会继续沿曲线追踪，记录后续所有到达 `t=1` 的候选解，直到达到最大 arclength 步数、最大解数或追踪失败。

### Transient

瞬态求解采用 companion model，将储能器件离散后 stamp 到每一步的 MNA 系统中。当前支持两种单步积分法：

| 方法 | 伴随模型 |
| --- | --- |
| BE（Backward Euler） | 一阶后向欧拉 companion model。 |
| TR（Trapezoidal Rule） | 二阶梯形 companion model。 |

TR 在仿真起点及独立源 PULSE 断点之后先走一步 BE，以重新建立所需历史量；求解器也会将时间步截到 PULSE 的边沿、上升沿、下降沿等断点上，避免跨越源的不连续点。

#### 自适应步长与 LTE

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

#### 非线性器件

瞬态 MNA 会加入 diode/BJT 的结电荷 companion，以及 MOS Level 1/2 的端口结电荷和 Meyer 栅电荷 companion。器件层返回当前 Newton 点的电荷 \(Q(x^{(k)})\) 与导数 \(\partial Q/\partial x\)，MNA 层据此构造 BE/TR 的电流伴随模型并线性化。

MOS 的 Meyer 栅电荷不再由求解器用 \(C(V)V\) 临时构造。首次工作点以 \(Q_0=C_0V_0\) 初始化；随后按 ngspice Meyer 的离散递推 \(Q_{n+1}=Q_n+C_{\mathrm{step}}(V_{n+1}-V_n)\) 更新，并将当前电荷、历史电荷和微分电容送入通用 charge companion。

每个时间步通过 Newton-Raphson 求解，失败时使用 Armijo-damped NR。非 `UIC` 的非线性瞬态会先求 DC operating point，并直接复用 DC 单工作点求解器及其完整 fallback 策略；不另设 transient 专用的 DC 算法。`UIC` 下则直接使用初始条件。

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
lspice_nonlinear_dc    非线性 DC、单工作点策略、多解 homotopy
lspice_transient       BE/TR 自适应步长瞬态分析
```

### DC 使用方式

DC求解，直接给一个网表时，它会按默认单工作点 fallback 顺序求 DC operating point：

```bash
./build/lspice_nonlinear_dc component/dc/test/netlists/stress_04_cmos_inverter_trip.sp
```

默认顺序是：

```text
NR -> damped NR -> source stepping -> junction gmin stepping
   -> ground gmin stepping -> homotopy
```

如果想单独观察某一种收敛策略，可以用 `--only`：

```bash
./build/lspice_nonlinear_dc component/dc/test/netlists/stress_01_forward_diode_hard.sp --only nr
./build/lspice_nonlinear_dc component/dc/test/netlists/stress_01_forward_diode_hard.sp --only damped
./build/lspice_nonlinear_dc component/dc/test/netlists/stress_01_forward_diode_hard.sp --only source
./build/lspice_nonlinear_dc component/dc/test/netlists/stress_03_mos_cascode_no_mid_leak.sp --only gmin
./build/lspice_nonlinear_dc component/dc/test/netlists/stress_03_mos_cascode_no_mid_leak.sp --only ground-gmin
./build/lspice_nonlinear_dc component/dc/test/netlists/stress_04_cmos_inverter_trip.sp --only homotopy
```

如果是多稳态电路，直接用多解 homotopy：

```bash
./build/lspice_nonlinear_dc component/dc/test/netlists/sfu_schmitt1_bjt.sp --multi homotopy
```

多解 homotopy 可以调整 arclength 追踪参数：

```bash
./build/lspice_nonlinear_dc component/dc/test/netlists/sfu_schmitt1_bjt.sp \
    --multi homotopy \
    --max-steps 500 \
    --max-solutions 8 \
    --step-initial 0.05 \
    --step-max 0.2
```

命令最后还可以追加变量名，用来打印迭代 trace。例如：

```bash
./build/lspice_nonlinear_dc component/dc/test/netlists/stress_04_cmos_inverter_trip.sp V(OUT) I(VDD)
```

完整参数可以看：

```bash
./build/lspice_nonlinear_dc --help
```

### Trans 使用方法

Transient 命令需要一个包含 `.TRAN` 的网表：

```text
./build/lspice_transient NETLIST
    [--method be|tr] [--be] [--tr]
    [--step-initial H] [--step-min H] [--step-max H]
    [--reltol X] [--vntol X] [--abstol X]
```

默认方法是 BE；下面显式选择 BE 或 TR：

```bash
./build/lspice_transient component/trans/test/netlists/rlc_pulse_response.sp --method be
./build/lspice_transient component/trans/test/netlists/rlc_pulse_response.sp --method tr
```

`--step-initial`、`--step-min`、`--step-max` 覆盖自适应步长的边界；`--reltol`、`--vntol`、`--abstol` 分别覆盖相对、电压绝对和电流绝对容差。`.PROBE` 结果会写入相应的 output 目录。

## 测试网表与实验记录

| 分析类型 | 网表 | 输出 | 实验记录 |
| --- | --- | --- | --- |
| DC | `component/dc/test/netlists` | `component/dc/test/output` | `lab/dc_lab_analysis.md` |
| Transient | `component/trans/test/netlists` | `component/trans/test/output` | `lab/trans_analysis.md` |

README 只保留入口和当前实现概览；具体测试电路、运行结果、失败案例与分析均在对应 lab 文档中维护。

## 后续计划

### 1. 基于内部测试集反复实验

基于实验室内部测试集多做 DC 和 transient 实验，熟悉从网表、求解日志到波形/工作点检查的完整流程；通过失败 case 发现边界条件、积累直觉，并寻找后续实现的具体切入点。

### 2. Homotopy 的数学原理和电路语义

继续理解 homotopy 的两面：

- 数学上：modified FP homotopy、arclength continuation、regularity、turning point、多解路径和方向检查；
- 电路上：辅助矩阵 `G_h` 到底对应什么图像，source/gmin/homotopy 各自改变了什么电路，哪些模拟单元可以提供更好的初值或辅助路径。

还会继续核对 Homotopy 相关证明，并研究当前对方程行与辅助矩阵的重排，能否对应 Yamamura 论文中用于有界性论证的 `G` 构造，并在其前提下给出解曲线有界性的证明。这里是待验证的问题，不预设“重排一定保留或产生该有界性”。
