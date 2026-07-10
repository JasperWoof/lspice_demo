# MNA Stamp 学习笔记

参考：

- Farid N. Najm, *Circuit Simulation*, Chapter 2 Network Equations, Chapter 5 Dynamic Circuit Equations
- 《电子电路的计算机辅助分析与设计方法（第二版）》2.1 建立电路方程的常用方法

说明：本笔记以 vdoc 那本 *Circuit Simulation* 的 MNA stamp 为主线。中文书 2.1 更偏“表矩阵法/拓扑矩阵法”的统一方程写法，其中电容、电感常在频域/运算域写成 `sC` 和 `sL`；vdoc 更贴近 SPICE 实现，第二章讲线性 MNA stamp，第五章讲动态元件的 companion model。

## 1. 统一约定

### 1.1 MNA 的大矩阵长什么样

MNA 最常见的整体形式是：

$$
\begin{bmatrix}
G & B \\
C & D
\end{bmatrix}
\begin{bmatrix}
v \\
j
\end{bmatrix}
=
\begin{bmatrix}
i \\
e
\end{bmatrix}
$$

也可以简写成：

$$
A x=b
$$

其中：

$$
A=
\begin{bmatrix}
G & B \\
C & D
\end{bmatrix},
\qquad
x=
\begin{bmatrix}
v \\
j
\end{bmatrix},
\qquad
b=
\begin{bmatrix}
i \\
e
\end{bmatrix}
$$

各个符号的含义：

```text
v: 非地节点电压向量
j: 额外引入的支路电流向量
i: 注入节点方程的独立电流源/历史电流源项
e: 电压源、VCVS、CCVS、电感约束等支路方程右端
```

更具体地说：

- `G` 是节点导纳块，主要由电阻、电导型受控源、AC 电容/电感导纳、transient companion conductance 贡献。
- `B` 描述新增支路电流如何进入 KCL。独立电压源、电感短路、VCVS、CCVS 这类需要新增电流未知量的元件会贡献到这里。
- `C` 描述新增支路的电压约束方程，例如 \(v_p-v_m=V\)。
- `D` 描述新增支路电流之间的关系。理想独立电压源通常让 `D` 为 0；CCVS、保留支路电流的阻抗形式会在 `D` 中留下项。

比如只有独立电压源和线性电阻时，常见结构是：

$$
\begin{bmatrix}
G & B \\
B^T & 0
\end{bmatrix}
\begin{bmatrix}
v \\
j
\end{bmatrix}
=
\begin{bmatrix}
i \\
e
\end{bmatrix}
$$

这里 \(B^T\) 出现，是因为独立电压源的 KCL 连接关系和它自己的 KVL 约束刚好互为转置。加入受控源以后，矩阵通常不再对称。

一个最小例子：电阻 `R1 1 0 R` 和电压源 `V1 1 0 V`。未知量是：

$$
x=
\begin{bmatrix}
v_1\\
i_{V1}
\end{bmatrix}
$$

方程是：

$$
\begin{bmatrix}
1/R & 1\\
1 & 0
\end{bmatrix}
\begin{bmatrix}
v_1\\
i_{V1}
\end{bmatrix}
=
\begin{bmatrix}
0\\
V
\end{bmatrix}
$$

第一行是节点 1 的 KCL，第二行是电压源约束：

$$
v_1=V
$$

### 1.2 Stamp 的方向约定

所有二端元件都按下面方向定义：

$$
u = v_+ - v_-
$$

$$
i:\quad + \to -
$$

未知量 `x` 包括：

```text
1. 非地节点电压
2. 独立电压源电流
3. 受控电压源电流
4. 必要时的电感电流或 0V 电压源电流
```

实现 stamp 时，如果某个节点是地 `0/GND`，就跳过这个节点对应的矩阵行列。

为了写得紧凑，下面用：

```text
p = 正端节点
m = 负端节点
k = 新增支路电流未知量的索引
```

矩阵项写作：

$$
A_{row,col} \mathrel{+}= value
$$

右端项写作：

$$
b_{row} \mathrel{+}= value
$$

### 1.3 电流控制源的控制电流约定

CCCS（F 源）和 CCVS（H 源）需要一条支路的电流作为控制量。MNA 只能直接使用已经是未知量的支路电流——即独立电压源（V）、VCVS（E）、CCVS（H）、电感（L，DC 下按 0V 源处理）自身引入的支路电流变量。

因此写网表时遵循以下约定：

```text
如果控制支路本身已经有电流未知量（例如该支路是一个电压源 V1）：
    → 直接用该电压源的电流作为控制量。

如果控制支路没有电流未知量（例如该支路是一根导线或电阻）：
    → 在该支路串联一个 0V 电压源 Vmeas，用 I(Vmeas) 作为控制量。
```

SPICE 网表示例：

```spice
* 情况一：控制电流来自已有电压源
F1 out 0 Vsense 10       ; Vsense 是独立电压源，I(Vsense) 已是 MNA 变量

* 情况二：控制电流来自普通支路，需插入 0V 检测源
Vsense a b 0             ; 0V 电压源串在目标支路上，充当电流探头
H1 out 0 Vsense 100      ; 用 I(Vsense) 作为控制电流
```

在代码中，`F` 和 `H` 元件的 `controlName` 字段存放的就是这个电压源的名字（如 `"Vsense"`），stamp 时通过 `lookupBranchIndex` 找到对应的支路电流下标 `kx`。

## 2. SPICE 里到底用哪种动态 stamp

电容、电感没有唯一一套永远通用的 stamp，要看分析类型。

DC operating point：

```text
电容 C：开路
电感 L：短路，常用 0V 电压源表示，以便得到电感电流
```

AC small-signal：

```text
电容 C：Y = sC = jωC
电感 L：Y = 1/(sL) = 1/(jωL)
```

Transient：

```text
电容/电感先被时间离散化
再变成 companion model
最后按“电导 + 历史电流源”的 Norton 形式 stamp
```

vdoc 明确偏向在 MNA 中使用 Norton companion model，因为它直接落到节点方程里，不需要额外引入电压源电流未知量。传统 SPICE transient 常用 trapezoidal rule，也支持 backward Euler / Gear。第一版 lspice 建议：

```text
DC：先只做 R/I/V/受控源，C 开路，L 用 0V 源短路
TRAN：先实现 BE companion model，稳定、简单
AC：以后再加 s-domain stamp
```

也就是说，做纯线性 DC 分析时，不需要给电容电感做 transient stamp。

## 3. 电阻 R

电阻接在 `p`、`m` 之间：

$$
i = g(v_p-v_m),\qquad g=\frac{1}{R}
$$

Stamp：

$$
\begin{aligned}
A_{p,p} &\mathrel{+}= g \\
A_{p,m} &\mathrel{-}= g \\
A_{m,p} &\mathrel{-}= g \\
A_{m,m} &\mathrel{+}= g
\end{aligned}
$$

如果其中一个节点是地，只保留非地节点相关项。

例如电阻接在 `p` 和地：

$$
A_{p,p}\mathrel{+}=g
$$

矩阵模板：

$$
\begin{array}{c|cc|c}
 & v_p & v_m & RHS\\
\hline
v_p & +g & -g & \\
v_m & -g & +g & 
\end{array}
$$

接地方案（p 接电阻，m 接地）：

$$
\begin{array}{c|c|c}
 & v_p & RHS\\
\hline
v_p & +g & 
\end{array}
$$

## 4. 独立电流源 I

电流源方向从 `p` 流向 `m`：

$$
i_s = I
$$

因为它从 `p` 节点流出、流入 `m` 节点，所以 RHS stamp 是：

$$
\begin{aligned}
b_p &\mathrel{-}= I \\
b_m &\mathrel{+}= I
\end{aligned}
$$

这个符号和 vdoc Table 2.3 一致：

```text
v+ 行 RHS: -I
v- 行 RHS: +I
```

## 5. 独立电压源 V

电压源正端 `p`，负端 `m`，电流未知量 `i_V` 从 `p` 流向 `m`，其索引为 `k`。

元件方程：

$$
v_p-v_m=V
$$

KCL 中，电压源电流进入节点方程：

$$
\begin{aligned}
A_{p,k} &\mathrel{+}= 1 \\
A_{m,k} &\mathrel{-}= 1
\end{aligned}
$$

电压源自己的方程行：

$$
\begin{aligned}
A_{k,p} &\mathrel{+}= 1 \\
A_{k,m} &\mathrel{-}= 1 \\
b_k &\mathrel{+}= V
\end{aligned}
$$

完整 stamp：

$$
\begin{array}{c|ccc|c}
 & v_p & v_m & i_V & RHS\\
\hline
v_p &   &   & +1 &  \\
v_m &   &   & -1 &  \\
i_V & +1 & -1 &  & V
\end{array}
$$

## 6. VCCS：电压控制电流源

输出端为 `p,m`，控制端为 `cp,cm`，电流方向从 `p` 到 `m`：

$$
i = g_m(v_{cp}-v_{cm})
$$

Stamp：

$$
\begin{aligned}
A_{p,cp} &\mathrel{+}= g_m \\
A_{p,cm} &\mathrel{-}= g_m \\
A_{m,cp} &\mathrel{-}= g_m \\
A_{m,cm} &\mathrel{+}= g_m
\end{aligned}
$$

矩阵模板：

$$
\begin{array}{c|cccc|c}
 & v_p & v_m & v_{cp} & v_{cm} & RHS\\
\hline
v_p &  &  & +g_m & -g_m & \\
v_m &  &  & -g_m & +g_m & 
\end{array}
$$

VCCS 不新增未知量。

## 7. VCVS：电压控制电压源

输出端为 `p,m`，控制端为 `cp,cm`，新增输出支路电流未知量 `k`。

元件方程：

$$
v_p-v_m=\mu(v_{cp}-v_{cm})
$$

即：

$$
v_p-v_m-\mu v_{cp}+\mu v_{cm}=0
$$

KCL stamp：

$$
\begin{aligned}
A_{p,k} &\mathrel{+}= 1 \\
A_{m,k} &\mathrel{-}= 1
\end{aligned}
$$

方程行 stamp：

$$
\begin{aligned}
A_{k,p} &\mathrel{+}= 1 \\
A_{k,m} &\mathrel{-}= 1 \\
A_{k,cp} &\mathrel{-}= \mu \\
A_{k,cm} &\mathrel{+}= \mu
\end{aligned}
$$

RHS 为 0。

矩阵模板：

$$
\begin{array}{c|ccccc|c}
 & v_p & v_m & v_{cp} & v_{cm} & i_E & RHS\\
\hline
v_p &  &  &  &  & +1 & \\
v_m &  &  &  &  & -1 & \\
i_E & +1 & -1 & -\mu & +\mu &  & 0
\end{array}
$$

这里 `i_E` 是 VCVS 输出支路电流，也就是前面说的索引 `k`。

## 8. CCCS：电流控制电流源

输出端为 `p,m`，控制电流为某个已在 MNA 中存在的支路电流 `i_x`，其索引为 `kx`。

输出电流方向从 `p` 到 `m`：

$$
i = \beta i_x
$$

Stamp：

$$
\begin{aligned}
A_{p,kx} &\mathrel{+}= \beta \\
A_{m,kx} &\mathrel{-}= \beta
\end{aligned}
$$

矩阵模板：

$$
\begin{array}{c|ccc|c}
 & v_p & v_m & i_x & RHS\\
\hline
v_p &  &  & +\beta & \\
v_m &  &  & -\beta & 
\end{array}
$$

CCCS 本身不新增未知量，但它依赖控制电流已经是 MNA 变量。通常控制支路是电压源、电感电流，或者人为插入的 0V 检测电压源。

## 9. CCVS：电流控制电压源

输出端为 `p,m`，新增输出支路电流未知量 `k`。控制电流为 `i_x`，其索引为 `kx`。

元件方程：

$$
v_p-v_m=r_m i_x
$$

即：

$$
v_p-v_m-r_m i_x=0
$$

KCL stamp：

$$
\begin{aligned}
A_{p,k} &\mathrel{+}= 1 \\
A_{m,k} &\mathrel{-}= 1
\end{aligned}
$$

方程行 stamp：

$$
\begin{aligned}
A_{k,p} &\mathrel{+}= 1 \\
A_{k,m} &\mathrel{-}= 1 \\
A_{k,kx} &\mathrel{-}= r_m
\end{aligned}
$$

RHS 为 0。

矩阵模板：

$$
\begin{array}{c|cccc|c}
 & v_p & v_m & i_H & i_x & RHS\\
\hline
v_p &  &  & +1 &  & \\
v_m &  &  & -1 &  & \\
i_H & +1 & -1 &  & -r_m & 0
\end{array}
$$

这里 `i_H` 是 CCVS 输出支路电流，也就是前面说的索引 `k`。

## 10. 二端阻抗的通用支路电流 stamp

有时不想把元件转成导纳，而是保留支路电流未知量 `i`。若：

$$
v_p-v_m=Z i
$$

新增电流未知量 `k`，stamp 是：

$$
\begin{aligned}
A_{p,k} &\mathrel{+}= 1 \\
A_{m,k} &\mathrel{-}= 1 \\
A_{k,p} &\mathrel{+}= 1 \\
A_{k,m} &\mathrel{-}= 1 \\
A_{k,k} &\mathrel{-}= Z
\end{aligned}
$$

矩阵模板：

$$
\begin{array}{c|ccc|c}
 & v_p & v_m & i_Z & RHS\\
\hline
v_p &  &  & +1 & \\
v_m &  &  & -1 & \\
i_Z & +1 & -1 & -Z & 0
\end{array}
$$

这里 `i_Z` 是该阻抗支路的电流未知量。

这和 vdoc 的 group 2 resistor stamp 一致。对频域电感：

$$
Z=sL
$$

对频域电容：

$$
Z=\frac{1}{sC}
$$

但实际 MNA 更常把能写成导纳的元件直接 stamp 到节点矩阵里。

## 11. 电容 C

### 11.1 DC operating point

DC 稳态下：

$$
i_C=C\frac{du}{dt}=0
$$

所以电容开路：

```text
DC stamp：无矩阵贡献
```

矩阵模板就是空 stamp：

$$
\begin{array}{c|cc|c}
 & v_p & v_m & RHS\\
\hline
v_p &  &  & \\
v_m &  &  & 
\end{array}
$$

如果电容有初始条件 `IC=...`，那是 transient 初始状态，不等于普通 DC stamp。

### 11.2 AC small-signal / 频域

在频域：

$$
i=sCu
$$

所以：

$$
Y_C=sC=j\omega C
$$

按普通导纳 stamp：

$$
\begin{aligned}
A_{p,p} &\mathrel{+}= Y_C \\
A_{p,m} &\mathrel{-}= Y_C \\
A_{m,p} &\mathrel{-}= Y_C \\
A_{m,m} &\mathrel{+}= Y_C
\end{aligned}
$$

矩阵模板：

$$
\begin{array}{c|cc|c}
 & v_p & v_m & RHS\\
\hline
v_p & +Y_C & -Y_C & \\
v_m & -Y_C & +Y_C & 
\end{array}
$$

中文书 2.1 的表矩阵法就是这一类写法：电容支路导纳写成 `sC`，同时可以把初始电压项放到右端项里。

### 11.3 Transient companion model：统一 Norton 形式

Transient 中，把电容离散成：

$$
i_{n+1}=G_{\text{eq}}u_{n+1}+I_{\text{hist}}
$$

其中 `I_hist` 是从 `p` 流向 `m` 的历史电流源。

stamp 等价于一个电导 `G_eq` 并联一个电流源 `I_hist`：

$$
\begin{aligned}
A_{p,p} &\mathrel{+}= G_{\text{eq}} \\
A_{p,m} &\mathrel{-}= G_{\text{eq}} \\
A_{m,p} &\mathrel{-}= G_{\text{eq}} \\
A_{m,m} &\mathrel{+}= G_{\text{eq}} \\
b_p &\mathrel{-}= I_{\text{hist}} \\
b_m &\mathrel{+}= I_{\text{hist}}
\end{aligned}
$$

矩阵模板：

$$
\begin{array}{c|cc|c}
 & v_p & v_m & RHS\\
\hline
v_p & +G_{\text{eq}} & -G_{\text{eq}} & -I_{\text{hist}}\\
v_m & -G_{\text{eq}} & +G_{\text{eq}} & +I_{\text{hist}}
\end{array}
$$

Backward Euler：

$$
i_{n+1}=C\frac{u_{n+1}-u_n}{h}
$$

所以：

$$
G_{\text{eq}}=\frac{C}{h}
$$

$$
I_{\text{hist}}=-\frac{C}{h}u_n
$$

Trapezoidal Rule：

$$
u_{n+1}=u_n+\frac{h}{2C}(i_n+i_{n+1})
$$

化成 Norton 形式：

$$
i_{n+1}=\frac{2C}{h}u_{n+1}-\left(i_n+\frac{2C}{h}u_n\right)
$$

所以：

$$
G_{\text{eq}}=\frac{2C}{h}
$$

$$
I_{\text{hist}}=-i_n-\frac{2C}{h}u_n
$$

注意：不同教材/程序可能把 companion current source 画成相反方向，所以 `Ieq` 的符号可能看起来相反。实现时只要坚持本笔记的方向约定：

```text
I_hist 正方向：p -> m
b_p -= I_hist
b_m += I_hist
```

就不会乱。

## 12. 电感 L

### 12.1 DC operating point

DC 稳态下：

$$
v_L=L\frac{di}{dt}=0
$$

所以理想电感是短路。

在 MNA 里，建议把电感作为一个 0V 电压源 stamp：

$$
v_p-v_m=0
$$

也就是独立电压源 stamp 中令：

$$
V=0
$$

矩阵模板：

$$
\begin{array}{c|ccc|c}
 & v_p & v_m & i_L & RHS\\
\hline
v_p &   &   & +1 &  \\
v_m &   &   & -1 &  \\
i_L & +1 & -1 &  & 0
\end{array}
$$

这样可以同时得到电感 DC 电流，作为 transient 初值。

### 12.2 AC small-signal / 频域

在频域：

$$
v=sL i
$$

若写成导纳：

$$
i=\frac{1}{sL}v
$$

所以：

$$
Y_L=\frac{1}{sL}=\frac{1}{j\omega L}
$$

按普通导纳 stamp：

$$
\begin{aligned}
A_{p,p} &\mathrel{+}= Y_L \\
A_{p,m} &\mathrel{-}= Y_L \\
A_{m,p} &\mathrel{-}= Y_L \\
A_{m,m} &\mathrel{+}= Y_L
\end{aligned}
$$

导纳形式的矩阵模板：

$$
\begin{array}{c|cc|c}
 & v_p & v_m & RHS\\
\hline
v_p & +Y_L & -Y_L & \\
v_m & -Y_L & +Y_L & 
\end{array}
$$

也可以用支路电流形式：

$$
v_p-v_m=sL i_L
$$

即第 10 节的通用阻抗 stamp。

支路电流形式的矩阵模板：

$$
\begin{array}{c|ccc|c}
 & v_p & v_m & i_L & RHS\\
\hline
v_p &  &  & +1 & \\
v_m &  &  & -1 & \\
i_L & +1 & -1 & -sL & 0
\end{array}
$$

中文书 2.1 的表矩阵法就是这一类写法：电感支路阻抗写成 `sL`，初始电流项进入右端项。

### 12.3 Transient companion model：统一 Norton 形式

Transient 中，把电感也写成：

$$
i_{n+1}=G_{\text{eq}}u_{n+1}+I_{\text{hist}}
$$

然后使用和电容 companion model 完全同形的 Norton stamp。

Backward Euler：

$$
u_{n+1}=L\frac{i_{n+1}-i_n}{h}
$$

所以：

$$
i_{n+1}=\frac{h}{L}u_{n+1}+i_n
$$

因此：

$$
G_{\text{eq}}=\frac{h}{L}
$$

$$
I_{\text{hist}}=i_n
$$

Trapezoidal Rule：

$$
i_{n+1}=i_n+\frac{h}{2L}(u_n+u_{n+1})
$$

所以：

$$
G_{\text{eq}}=\frac{h}{2L}
$$

$$
I_{\text{hist}}=i_n+\frac{h}{2L}u_n
$$

同样，stamp 是：

$$
\begin{aligned}
A_{p,p} &\mathrel{+}= G_{\text{eq}} \\
A_{p,m} &\mathrel{-}= G_{\text{eq}} \\
A_{m,p} &\mathrel{-}= G_{\text{eq}} \\
A_{m,m} &\mathrel{+}= G_{\text{eq}} \\
b_p &\mathrel{-}= I_{\text{hist}} \\
b_m &\mathrel{+}= I_{\text{hist}}
\end{aligned}
$$

矩阵模板：

$$
\begin{array}{c|cc|c}
 & v_p & v_m & RHS\\
\hline
v_p & +G_{\text{eq}} & -G_{\text{eq}} & -I_{\text{hist}}\\
v_m & -G_{\text{eq}} & +G_{\text{eq}} & +I_{\text{hist}}
\end{array}
$$

## 13. 快速总表

| 元件 | DC OP | AC | TRAN 推荐 |
| --- | --- | --- | --- |
| R | \(g=1/R\) 导纳 stamp | 同 DC | 同 DC |
| I | RHS 电流源 stamp | 小信号通常按 AC 幅值 | 时间函数进入 RHS |
| V | 新增电流未知量 | 同 DC，RHS 为 AC 幅值 | 时间函数进入 RHS |
| VCCS | 矩阵跨节点 stamp | 同 DC | 同 DC |
| VCVS | 新增电流未知量 | 同 DC | 同 DC |
| CCCS | 依赖已有支路电流 | 同 DC | 同 DC |
| CCVS | 新增电流未知量 | 同 DC | 同 DC |
| C | 开路 | \(Y=sC\) | Norton companion |
| L | 短路，0V 源 | \(Y=1/(sL)\) 或 \(Z=sL\) | Norton companion |

一句话总结：

```text
DC/AC 的 stamp 是“元件本身的代数关系”；
Transient 的 stamp 是“离散化后的 companion model”。
SPICE 真正在 transient 里用的是 companion model，不是直接把 sC/sL 塞进 DC 矩阵。
```
