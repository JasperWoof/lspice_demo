# Level1 Transient 非线性伴随模型

这份笔记对应当前 transient 代码里 diode、BJT、MOS1 三类非线性器件的动态部分。

相关代码：

```text
component/device/diode_model.*
component/device/bjt_model.*
component/device/mos1_model.*
component/trans/src/transient_mna.*
component/trans/src/transient_state.*
component/trans/src/transient_solver.*
```

当前 transient 第一版使用固定步长 Backward Euler。系统层面可以把 MNA/DAE 写成：

$$
f(x,t)+\frac{d q(x)}{dt}=0
$$

其中：

```text
x:
  MNA 未知量，包括节点电压和电压型支路电流

f(x,t):
  静态/导电/约束项，比如电阻、独立源、受控源、
  diode/BJT/MOS 的 DC conductive current、KVL 约束等

q(x):
  储能项，比如线性电容电荷、线性电感磁链、
  diode/BJT/MOS junction/gate charge 等
```

整个瞬态系统里有两类贡献：

```text
f(x,t)        -> 不含时间导数的代数项
d q(x) / dt  -> 储能历史项
```

线性电容只贡献 \(q(x)\)。电阻只贡献 \(f(x,t)\)。MOS 这类器件比较特殊：它同时有 channel/bulk-junction conductive current 贡献到 \(f\)，也有 gate/bulk junction charge 贡献到 \(q\)。

每一个时间点都会做 Newton 迭代。每一轮迭代会 stamp：

```text
1. 线性静态元件
2. 线性 R/C/L transient 伴随模型
3. diode/BJT/MOS 的 DC conductive companion
4. diode/BJT/MOS 的 transient charge companion
```

其中第 3 步来自 `stampNonlinearCompanions()`，第 4 步来自 `stampNonlinearChargeCompanions()`。

## 1. 瞬态系统和 Charge Companion

对系统方程：

$$
f(x,t)+\frac{d q(x)}{dt}=0
$$

Backward Euler 把储能项离散成：

$$
\frac{d q(x)}{dt}
\approx
\frac{q(x_{n+1})-q_n}{h}
$$

所以当前时间步要求解：

$$
F_{tran}(x_{n+1})
=
f(x_{n+1},t_{n+1})
+
\frac{q(x_{n+1})-q_n}{h}
=0
$$

其中：

```text
h   = 当前 transient time step
q_n = 上一个 accepted step 保存的系统储能状态
```

代码里没有真的构造一个全局 \(q(x)\) 向量，而是让每个动态元件各自把自己的局部 companion stamp 进 MNA。

对某个二端 charge \(Q(v)\)，BE 动态电流为：

$$
i_{Q,n+1}
=
\frac{Q(v_{n+1})-Q_n}{h}
$$

其中：

```text
h   = 当前 transient time step
Q_n = accepted previous step 保存下来的历史电荷
```

Newton 第 \(k\) 轮在当前猜测 \(v^k\) 上线性化这个 charge contribution：

$$
i_Q(v)
=
\frac{Q(v)-Q_n}{h}
$$

$$
G_Q^k
=
\frac{1}{h}
\frac{dQ}{dv}(v^k)
$$

$$
I_{eq,Q}^k
=
\frac{Q(v^k)-Q_n}{h}
-
G_Q^k v^k
$$

所以二端 charge companion 的形式是：

$$
i_Q(v)
\approx
G_Q^k v + I_{eq,Q}^k
$$

代码里对应：

```cpp
double conductance = dChargeDVoltage / timeStep;
double current = (charge - previousCharge) / timeStep;
double ieq = current - conductance * voltage;

stampTwoTerminalConductance(A, p, m, conductance);
stampCurrentFromPToM(b, p, m, ieq);
```

也就是 `component/trans/src/transient_mna.cpp` 里的：

```text
stampTwoTerminalChargeCompanion()
```

accepted step 后，`updateNonlinearTransientState()` 会重新计算当前 \(Q\)，存进 `TransientState`，作为下一步的 \(Q_n\)。

对 diode/BJT/MOS 这样的非线性器件，conductive part 和 charge part 是两个 stamp：

```text
conductive part:
  贡献到 f(x,t)
  由 DC companion stamp

charge part:
  贡献到 q(x)
  由 transient charge companion stamp
```

## 2. Diode

网表形式：

```text
Dname anode cathode model
```

节点和电压约定：

$$
p=\text{anode}
$$

$$
m=\text{cathode}
$$

$$
v_D=V_p-V_m
$$

电流方向为：

$$
i_D:\quad p\rightarrow m
$$

### 2.1 当前 Diode 里的动态参数

当前 transient charge 用到这些模型参数：

```cpp
double junctionCap;          // CJO/CJ
double junctionPot;          // VJ/PB
double gradingCoeff;         // M/MJ
double depletionCapCoeff;    // FC
double transitTime;          // TT
```

它们在 netlist parser 中由 `.MODEL` 和 instance 参数填入。

### 2.2 Diode 里包含的电容

当前 diode 动态电荷包含两部分：

```text
1. depletion charge / depletion capacitance
2. diffusion charge / diffusion capacitance
```

#### Depletion capacitance

由 `junctionCap`、`junctionPot`、`gradingCoeff`、`depletionCapCoeff` 计算。

当：

$$
v_D < F_C V_J
$$

使用 PN 结 depletion charge 公式：

$$
Q_{dep}
=
V_J C_{J0}
\frac{1-(1-v_D/V_J)^{1-M}}{1-M}
$$

电容为：

$$
C_{dep}
=
\frac{dQ_{dep}}{dv_D}
=
C_{J0}(1-v_D/V_J)^{-M}
$$

当：

$$
v_D \ge F_C V_J
$$

代码使用 ngspice 风格的二次多项式 continuation，避免正向接近 \(V_J\) 时出现奇异电容。

#### Diffusion capacitance

由 `transitTime = TT` 提供：

$$
Q_{diff}
=
TT \cdot i_D(v_D)
$$

$$
C_{diff}
=
TT \cdot g_D(v_D)
$$

注意当前代码里 `i_D` 和 `g_D` 来自 `computeDiodeCurrentAndConductance()`，已经包含 `gmin` 分支。这是当前实现的行为，文档这里按代码为准。

### 2.3 Diode Charge 接口

`evaluateDiodeCharge()` 返回：

```cpp
struct DiodeCharge {
    double vd;
    double q;
    double dqDvd;
};
```

其中：

$$
Q_D(v_D)
=
Q_{dep}(v_D)+Q_{diff}(v_D)
$$

$$
\frac{dQ_D}{dv_D}
=
C_{dep}(v_D)+C_{diff}(v_D)
$$

### 2.4 Diode Transient Stamp

每轮 Newton：

```text
stampDiodeChargeCompanion()
```

做的事是：

```text
1. 取当前 vp/vm
2. evaluateDiodeCharge(vp, vm)
3. 从 state.diodeCharge[name] 取上一 accepted step 的 Qn
4. 按二端 charge companion stamp 到 p/m
```

动态部分 stamp 为：

$$
G_Q=\frac{1}{h}\frac{dQ_D}{dv_D}
$$

$$
I_{eq,Q}
=
\frac{Q_D(v_D^k)-Q_{D,n}}{h}
-
G_Q v_D^k
$$

然后：

```text
p/m 之间 stamp G_Q
p -> m 方向 stamp I_eq,Q
```

DC 导电电流仍然由 `stampDiodeCompanion()` 单独 stamp。

## 3. BJT

网表形式：

```text
Qname collector base emitter model
```

当前 BJT DC 是简单 Ebers-Moll 模型。transient 第一版按两个 diode-like junction charge 处理：

```text
1. base-emitter junction charge
2. base-collector junction charge
```

### 3.1 当前 BJT 里的动态参数

```cpp
double cje;    // BE zero-bias depletion capacitance
double cjc;    // BC zero-bias depletion capacitance
double vje;    // BE junction potential
double vjc;    // BC junction potential
double mje;    // BE grading coefficient
double mjc;    // BC grading coefficient
double fc;     // forward-bias splice
double tf;     // BE diffusion charge transit time
double tr;     // BC diffusion charge transit time
```

### 3.2 Type-normalized Junction Voltage

代码里先把 NPN/PNP 统一到 type-normalized 电压：

$$
type=
\begin{cases}
+1,&NPN\\
-1,&PNP
\end{cases}
$$

$$
v_{be}=type\cdot(V_b-V_e)
$$

$$
v_{bc}=type\cdot(V_b-V_c)
$$

这样 NPN 和 PNP 可以共用一套 junction charge 公式。

### 3.3 BJT 里包含的电容

当前 BJT 有两组结电容：

```text
BE:
  CJE, VJE, MJE, FC, TF

BC:
  CJC, VJC, MJC, FC, TR
```

BE charge：

$$
Q_{BE}
=
Q_{dep,BE}(v_{be})
+
TF\cdot i_{BE}(v_{be})
$$

BC charge：

$$
Q_{BC}
=
Q_{dep,BC}(v_{bc})
+
TR\cdot i_{BC}(v_{bc})
$$

其中 depletion 部分和 diode 使用同一种分段 PN 结 charge 公式。

扩散部分使用简单指数结电流：

$$
i_{BE}
=
\frac{I_S}{\alpha_F}
\left(e^{n v_{be}}-1\right)
$$

$$
i_{BC}
=
\frac{I_S}{\alpha_R}
\left(e^{n v_{bc}}-1\right)
$$

因此：

$$
\frac{dQ_{BE}}{dv_{be}}
=
C_{dep,BE}
+
TF\cdot g_{BE}
$$

$$
\frac{dQ_{BC}}{dv_{bc}}
=
C_{dep,BC}
+
TR\cdot g_{BC}
$$

### 3.4 BJT Charge 接口

`evaluateBjtCharge()` 返回：

```cpp
struct BjtCharge {
    double vbe;
    double vbc;
    double qbe;
    double qbc;
    double dqbeDvbe;
    double dqbcDvbc;
};
```

`TransientState` 中保存：

```cpp
struct BjtChargeState {
    double qbe;
    double qbc;
};
```

### 3.5 BJT Transient Stamp

每轮 Newton：

```text
stampBjtChargeCompanion()
```

会把 BJT 拆成两个二端 charge companion。

BE junction：

```text
base -> emitter
voltage = Vb - Ve
charge  = type * QBE
history = type * QBE,n
```

BC junction：

```text
base -> collector
voltage = Vb - Vc
charge  = type * QBC
history = type * QBC,n
```

这里 charge 乘上 `type`，是为了让外部二端 current direction 和 NPN/PNP 极性一致；而 \(dQ/dv\) 不再额外乘 `type`，因为：

$$
Q_{ext}=type\cdot Q(v_{norm})
$$

$$
v_{norm}=type\cdot v_{ext}
$$

所以：

$$
\frac{dQ_{ext}}{dv_{ext}}
=
type\cdot \frac{dQ}{dv_{norm}}\cdot type
=
\frac{dQ}{dv_{norm}}
$$

动态 stamp 仍然走统一二端公式：

$$
G_Q=\frac{1}{h}\frac{dQ}{dv}
$$

$$
I_{eq,Q}
=
\frac{Q^k-Q_n}{h}
-
G_Qv^k
$$

DC 的 BJT Ebers-Moll conductive companion 仍然由 `stampBjtCompanion()` 直接 stamp 三端 Jacobian。

## 4. MOS1

网表形式：

```text
Mname drain gate source bulk model
```

MOS 比 diode/BJT 特殊一点：gate oxide 本身没有 DC 导电电流，gate 侧动态项主要来自 \(Q_{gs}\)、\(Q_{gd}\)、\(Q_{gb}\) 这些电荷。MOS 的 `i_cond` 指的是另外那部分静态器件方程，也就是 channel current 以及 bulk-source/bulk-drain PN 结导电电流。

只有在 MOS 方程形成导电沟道时，channel conductive companion 才有明显贡献；gate 电容/terminal charge companion 本身仍然只是储能项。

当前 MOS1 transient 使用四端 terminal charge 接口：

```text
terminal order = [drain, gate, source, bulk]
```

也就是：

$$
Q=
\begin{bmatrix}
Q_d\\
Q_g\\
Q_s\\
Q_b
\end{bmatrix}
$$

对应当前代码：

```cpp
struct Mos1Charge {
    std::array<double, 4> terminalCharge;
    double chargeJacobian[4][4];
};
```

### 4.1 当前 MOS1 里的动态参数

Bulk junction 相关：

```cpp
double sourceJunctionCap;          // CBS or CJ*AS
double drainJunctionCap;           // CBD or CJ*AD
double sourceSidewallCap;          // CJSW*PS
double drainSidewallCap;           // CJSW*PD
double bulkJunctionCapDensity;     // CJ
double sidewallJunctionCapDensity; // CJSW
double bulkJunctionPot;            // PB/VJ
double bulkJunctionBotGradingCoeff;// MJ
double bulkJunctionSideGradingCoeff;// MJSW
double depletionCapCoeff;          // FC
```

Gate Meyer/overlap 相关：

```cpp
double gateSourceOverlapCapFactor; // CGSO
double gateDrainOverlapCapFactor;  // CGDO
double gateBulkOverlapCapFactor;   // CGBO
double oxideCapFactor;             // COX
double oxideThickness;             // TOX, used to derive COX
```

### 4.2 MOS1 里包含的电容

当前 MOS1 动态部分包含五类电容/电荷：

```text
1. bulk-source bottom depletion capacitance
2. bulk-source sidewall depletion capacitance
3. bulk-drain bottom depletion capacitance
4. bulk-drain sidewall depletion capacitance
5. gate-source / gate-drain / gate-bulk Meyer + overlap capacitance
```

也可以按端口关系写成：

```text
bulk-source:
  Qbs, Cbs

bulk-drain:
  Qbd, Cbd

gate-source:
  Qgs, Cgs

gate-drain:
  Qgd, Cgd

gate-bulk:
  Qgb, Cgb
```

所以就当前这版 MOS1 charge model 来说，它确实可以从模型内部看成一组二端电荷/电容贡献拼起来：

```text
bulk-source depletion charge:
  在 bulk/source 两端之间形成 Qbs

bulk-drain depletion charge:
  在 bulk/drain 两端之间形成 Qbd

gate-source oxide/overlap charge:
  在 gate/source 两端之间形成 Qgs

gate-drain oxide/overlap charge:
  在 gate/drain 两端之间形成 Qgd

gate-bulk oxide/overlap charge:
  在 gate/bulk 两端之间形成 Qgb
```

这些二端贡献各自先按自己的端电压计算电荷，然后按电荷守恒分配到四个 terminal 上。也就是说，模型内部目前是“几只电容/结电荷拼 MOS”；但 solver 看到的不是一只只离散电容，而是 MOS 对四个端口给出的：

```text
Qd, Qg, Qs, Qb
d[Qd,Qg,Qs,Qb] / d[Vd,Vg,Vs,Vb]
```

这样写的好处是，现在的简化 Meyer/overlap 写法可以自然落到 companion stamp；以后如果换成更严格的 charge partition 模型，比如 Ward-Dutton，也只需要改 `evaluateMos1Charge()` 内部怎么给 terminal charge，transient solver 的 stamp 形式不用改。

### 4.3 Bulk Junction Charge

MOS 的 bulk junction 先用 type-normalized 电压：

$$
v_{ds}=type(V_d-V_s)
$$

$$
v_{bs}=type(V_b-V_s)
$$

$$
v_{bd}=v_{bs}-v_{ds}
$$

source-bulk 和 drain-bulk depletion charge 分别由：

```text
sourceJunctionCap + sourceSidewallCap
drainJunctionCap  + drainSidewallCap
```

计算。bottom 和 sidewall 各自使用 PN 结 depletion charge 公式，然后相加。

得到：

$$
Q_{bs}(v_{bs})
$$

$$
Q_{bd}(v_{bd})
$$

再分配到 terminal charge：

$$
Q_b \mathrel{+}= type(Q_{bs}+Q_{bd})
$$

$$
Q_s \mathrel{-}= type Q_{bs}
$$

$$
Q_d \mathrel{-}= type Q_{bd}
$$

### 4.4 Gate Meyer Charge

Gate 部分使用 Meyer-style 三电容：

```text
Cgs
Cgd
Cgb
```

代码先通过 `linearizeMos1()` 得到当前工作点的：

```text
mode
von
vdsat
```

然后 `meyerCapacitances()` 根据当前区域分配 oxide capacitance。

当前实现是第一版简化模型：

```text
cutoff / below threshold:
  主要给 Cgb

near threshold:
  Cgb 逐渐转移到 Cgs

saturation:
  Cgs = 2/3 Cox

linear:
  Cgs/Cgd 按 vds/overdrive 做简单分配
```

最后再加 overlap：

$$
C_{gs}=C_{gs,Meyer}+CGSO\cdot W
$$

$$
C_{gd}=C_{gd,Meyer}+CGDO\cdot W
$$

$$
C_{gb}=C_{gb,Meyer}+CGBO\cdot L
$$

其中 oxide capacitance：

$$
C_{ox,total}=COX\cdot W\cdot L
$$

如果没有直接给 `COX`，但给了 `TOX`，则：

$$
COX=\frac{3.9\epsilon_0}{TOX}
$$

当前 gate charge 按三只二端电容形成：

$$
Q_{gs}=C_{gs}(V_g-V_s)
$$

$$
Q_{gd}=C_{gd}(V_g-V_d)
$$

$$
Q_{gb}=C_{gb}(V_g-V_b)
$$

分配到 terminal charge：

$$
Q_g \mathrel{+}= Q_{gs}+Q_{gd}+Q_{gb}
$$

$$
Q_s \mathrel{-}= Q_{gs}
$$

$$
Q_d \mathrel{-}= Q_{gd}
$$

$$
Q_b \mathrel{-}= Q_{gb}
$$

### 4.5 MOS1 Charge Jacobian

MOS transient stamp 不把 MOS 当成几只互易二端电容直接 stamp，而是使用 terminal charge Jacobian：

$$
J_Q
=
\frac{\partial Q}{\partial V}
$$

其中：

$$
V=
\begin{bmatrix}
V_d\\
V_g\\
V_s\\
V_b
\end{bmatrix}
$$

$$
Q=
\begin{bmatrix}
Q_d\\
Q_g\\
Q_s\\
Q_b
\end{bmatrix}
$$

当前代码用中心差分计算：

```cpp
chargeJacobian[row][col] =
    (Q_plus[row] - Q_minus[row]) / (2 * delta);
```

这里的 `dQ/dV` 不是 solver 凭空硬填一个电容进去，而是由 MOS charge model 里那几项 \(Q_{bs}\)、\(Q_{bd}\)、\(Q_{gs}\)、\(Q_{gd}\)、\(Q_{gb}\) 对 terminal voltage 的变化一起导出来。当前代码用中心差分算这个 Jacobian，所以表面上是直接得到一个四端矩阵；从模型内容看，它仍然来自上面这些二端电荷贡献的组合。

这样做的好处是 transient MNA stamp 只依赖 `Q(V)` 和 `dQ/dV`，后面如果要把 Meyer 换成 Ward-Dutton terminal charge，stamp 结构不用变。

### 4.6 MOS1 Transient Stamp

每轮 Newton：

```text
stampMosChargeCompanion()
```

局部动态电流为：

$$
I_Q(V)
=
\frac{Q(V)-Q_n}{h}
$$

线性化：

$$
G_Q^k
=
\frac{1}{h}
\frac{\partial Q}{\partial V}(V^k)
$$

$$
I_{eq,Q}^k
=
\frac{Q(V^k)-Q_n}{h}
-
G_Q^k V^k
$$

MNA stamp 使用 direct Taylor form：

$$
A_{local} \mathrel{+}= G_Q^k
$$

$$
b_{local} \mathrel{+}= G_Q^k V^k
-
\frac{Q(V^k)-Q_n}{h}
$$

对应代码：

```cpp
double value = q.chargeJacobian[row][col] / timeStep;
addToMatrix(A, nodes[row], nodes[col], value);
jx += value * voltages[col];

double current =
    (q.terminalCharge[row] - previous.terminalCharge[row]) / timeStep;
addToRhs(b, nodes[row], jx - current);
```

这里 `nodes` 的顺序是：

```text
[drain, gate, source, bulk]
```

所以矩阵 row 就是某个 terminal 的 KCL row，column 就是某个 terminal voltage。

MOS 的 DC conductive companion，包括：

```text
gbs/gbd bulk junction conductance
gds channel conductance
gm gate transconductance
gmb body transconductance
cdreq/ceqbs/ceqbd equivalent current source
```

仍然由 `stampMos1Companion()` 单独 stamp。

也就是说，当前 MOS transient 的实现结构是：

```text
MOS conductive part:
  channel current + bulk junction conductive current
  -> stampMos1Companion()

MOS charge part:
  bulk junction charge + Meyer/overlap gate charge
  -> stampMosChargeCompanion()
```

gate 相关的 \(C_{gs}/C_{gd}/C_{gb}\) 只进入 charge part，不会产生额外的 DC `i_cond`。

## 5. Transient State

当前 `TransientState` 保存：

```cpp
std::map<std::string, double> capacitorVoltage;
std::map<std::string, double> inductorCurrent;

std::map<std::string, double> diodeCharge;
std::map<std::string, BjtChargeState> bjtCharge;
std::map<std::string, MosChargeState> mosCharge;
```

其中：

```text
capacitorVoltage:
  线性电容历史电压

inductorCurrent:
  线性电感历史电流

diodeCharge:
  diode accepted step 的 QD

bjtCharge:
  BJT accepted step 的 QBE/QBC

mosCharge:
  MOS accepted step 的 [Qd, Qg, Qs, Qb]
```

每个 accepted time step 后：

```text
updateTransientState()
updateNonlinearTransientState()
```

分别更新线性动态状态和非线性 charge state。

## 6. 每个 Time Step 的求解流程

当前 `solveLinearTransient()` 仍然是 transient 对外入口。内部会先判断电路里有没有：

```text
D/Q/M
```

如果没有，就走线性 transient，一步只解一次 MNA。

如果有，就走 nonlinear transient：

```text
for each accepted time step:
    x_guess = previous accepted solution

    try NR
    if failed:
        try damped NR
    if failed:
        try damped NR with tiny node-gmin

    accept x
    update linear dynamic state
    update nonlinear charge state
```

每轮 nonlinear transient Newton 都调用：

```text
generateNonlinearTransientMnaForIteration()
```

它内部按顺序：

```text
1. generateLinearTransientMnaForStep()
2. stampNonlinearCompanions()
3. stampNonlinearChargeCompanions()
```

也就是说，当前 transient 非线性模型是在系统方程：

$$
f(x,t)+\frac{dq(x)}{dt}=0
$$

下面实现的。DC companion 负责 \(f(x,t)\) 里非线性导电部分的 Newton 线性化，charge companion 负责 \(q(x)\) 经过 BE 后的 Newton 线性化：

$$
\frac{Q_{n+1}-Q_n}{h}
$$

这两类 stamp 叠加后，得到每一轮 transient Newton 使用的：

$$
A(x^k)x^{k+1}=b(x^k)
$$
