# DAE 直接离散化与 Transient 伴随模型学习笔记

参考：

- Farid N. Najm, *Circuit Simulation*, Chapter 5.7 Application to Circuit Simulation
- Richard L. Burden, *Numerical Analysis*, Chapter 11.1-11.4
- 本项目 [MNAstamp.md](/home/jasper/Documents/lspice/notes/basis/MNAstamp.md)

说明：这份笔记讲 transient 如何从 DAE 变成每个时间点的 MNA 代数方程。具体 C/L stamp 速查表已经在 `MNAstamp.md`，这里重点讲推导和流程。

## 1. 从 DAE 开始

一般动态 MNA 可以写成：

$$
F(x,x',t)=0
$$

在时间点 \(t_{n+1}\)：

$$
F(x(t_{n+1}),x'(t_{n+1}),t_{n+1})=0
$$

我们要找：

$$
x_{n+1}\approx x(t_{n+1})
$$

direct discretization 的核心是：

```text
用差分公式替换 x'(t_{n+1})
让方程变成只含 x_{n+1} 的代数方程
```

## 2. Backward Euler 直接离散化

Backward Euler 使用：

$$
x'(t_{n+1})\approx \frac{x_{n+1}-x_n}{h}
$$

代入 DAE：

$$
F\left(x_{n+1},\frac{x_{n+1}-x_n}{h},t_{n+1}\right)=0
$$

这就是一个关于 \(x_{n+1}\) 的代数方程。

如果原方程是线性的：

$$
Gx(t)+Dx'(t)=s(t)
$$

则：

$$
Gx_{n+1}+D\frac{x_{n+1}-x_n}{h}=s_{n+1}
$$

整理：

$$
\left(G+\frac{D}{h}\right)x_{n+1}
=s_{n+1}+\frac{D}{h}x_n
$$

这很像 DC MNA：

```text
新的矩阵 = G + D/h
新的 RHS = 当前源 + 历史项
```

## 3. Trapezoidal Rule 直接离散化

TR 对 ODE 的形式是：

$$
x_{n+1}=x_n+\frac{h}{2}(x'_{n+1}+x'_n)
$$

等价地：

$$
x'_{n+1}\approx \frac{2}{h}(x_{n+1}-x_n)-x'_n
$$

代入：

$$
F\left(x_{n+1},
\frac{2}{h}(x_{n+1}-x_n)-x'_n,
t_{n+1}\right)=0
$$

对电路元件来说，我们通常不直接保存全局 \(x'_n\)，而是保存每个动态元件的历史量：

```text
电容：u_n, i_n
电感：i_n, u_n
```

所以 TR companion model 比 BE 多用一个历史电流/电压。

## 4. 为什么要用 Companion Model

直接在全局矩阵里写：

$$
G+\frac{D}{h}
$$

理论上可以，但 SPICE 更喜欢元件级 companion model。

原因：

```text
1. 和已有 MNA stamp 框架一致。
2. 每个元件自己负责把动态关系变成代数 stamp。
3. 非线性器件可以在 Newton loop 中局部线性化。
4. 拓扑结构不变，只是元件数值和 RHS 历史项更新。
```

所以 transient 的概念模型是：

```text
原电路里的 C/L
  -> 在 t_{n+1} 替换成等效电阻/电导 + 历史源
  -> 得到一个 DC-like 电路
  -> MNA 求解
```

## 5. 线性电容的 BE Companion

先统一参考方向。二端元件从节点 \(p\) 指向节点 \(m\)，定义：

$$
u=v_p-v_m
$$

电流 \(i\) 的正方向也是从 \(p\) 流向 \(m\)。

电容：

$$
i=C\frac{du}{dt}
$$

BE：

$$
i_{n+1}=C\frac{u_{n+1}-u_n}{h}
$$

现在一步一步整理。

先把 \(C\) 分配进去：

$$
i_{n+1}
=
\frac{C}{h}(u_{n+1}-u_n)
$$

展开括号：

$$
i_{n+1}
=
\frac{C}{h}u_{n+1}
-
\frac{C}{h}u_n
$$

在当前时间步 \(t_{n+1}\)，未知量是 \(u_{n+1}\)。上一时间点的 \(u_n\) 已经知道，所以：

```text
(C/h) u_{n+1}：当前未知量项
-(C/h) u_n：历史已知项
```

因此可以写成 Norton 形式：

$$
i_{n+1}=G_{\text{eq}}u_{n+1}+I_{\text{hist}}
$$

其中：

$$
G_{\text{eq}}=\frac{C}{h}
$$

$$
I_{\text{hist}}=-\frac{C}{h}u_n
$$

所以 BE 电容的 companion model 是：

```text
一个电导 Geq = C/h
并联一个历史电流源 Ihist = -(C/h)un
```

注意 \(I_{\text{hist}}\) 可以是负数。它的正方向仍然按元件参考方向 \(p\to m\) 定义。

直觉：

```text
电容在本时间步看起来像一个电导 C/h，
外加一个由上一时刻电压决定的历史电流源。
```

## 6. 线性电容的 TR Companion

仍然从电容方程开始：

$$
i=C\frac{du}{dt}
$$

等价地：

$$
\frac{du}{dt}=\frac{i}{C}
$$

对 \(t_n\) 到 \(t_{n+1}\) 积分：

$$
u_{n+1}-u_n
=
\int_{t_n}^{t_{n+1}}\frac{i(t)}{C}\,dt
$$

TR 用梯形公式近似右边积分：

$$
\int_{t_n}^{t_{n+1}}\frac{i(t)}{C}\,dt
\approx
\frac{h}{2}
\left(
\frac{i_n}{C}+\frac{i_{n+1}}{C}
\right)
$$

所以：

$$
u_{n+1}=u_n+\frac{h}{2C}(i_n+i_{n+1})
$$

现在把它整理成 \(i_{n+1}=G_{\text{eq}}u_{n+1}+I_{\text{hist}}\)。

先把 \(u_n\) 移到左边：

$$
u_{n+1}-u_n
=
\frac{h}{2C}(i_n+i_{n+1})
$$

两边乘以 \(\frac{2C}{h}\)：

$$
\frac{2C}{h}(u_{n+1}-u_n)
=
i_n+i_{n+1}
$$

展开左边：

$$
\frac{2C}{h}u_{n+1}
-
\frac{2C}{h}u_n
=
i_n+i_{n+1}
$$

两边同时减去 \(i_n\)，解出 \(i_{n+1}\)：

$$
i_{n+1}
=
\frac{2C}{h}u_{n+1}
-
\frac{2C}{h}u_n
-
i_n
$$

把当前未知量项和历史已知项分开：

$$
i_{n+1}
=
\frac{2C}{h}u_{n+1}
+
\left(
-\frac{2C}{h}u_n-i_n
\right)
$$

因此：

$$
G_{\text{eq}}=\frac{2C}{h}
$$

$$
I_{\text{hist}}=-i_n-\frac{2C}{h}u_n
$$

TR 需要保存：

```text
上一时刻电容电压 u_n
上一时刻电容电流 i_n
```

## 7. 线性电感的 BE Companion

参考方向仍然取：

```text
u = vp - vm
i 从 p 流向 m
```

电感：

$$
u=L\frac{di}{dt}
$$

BE：

$$
u_{n+1}=L\frac{i_{n+1}-i_n}{h}
$$

现在整理成 Norton 形式，也就是解出 \(i_{n+1}\)。

先把 \(L\) 分配进去：

$$
u_{n+1}
=
\frac{L}{h}(i_{n+1}-i_n)
$$

两边乘以 \(\frac{h}{L}\)：

$$
\frac{h}{L}u_{n+1}
=
i_{n+1}-i_n
$$

把 \(-i_n\) 移到左边，或者直接两边加 \(i_n\)：

$$
i_{n+1}=\frac{h}{L}u_{n+1}+i_n
$$

所以：

$$
G_{\text{eq}}=\frac{h}{L}
$$

$$
I_{\text{hist}}=i_n
$$

所以 BE 电感的 Norton companion 是：

```text
一个电导 Geq = h/L
并联一个历史电流源 Ihist = i_n
```

这里看起来有点反直觉，因为电感原本是 \(u=L\,di/dt\)，但整理成 Norton stamp 时要把 \(i_{n+1}\) 解出来，所以等效导纳是 \(h/L\)。

电感在 DC operating point 中应作为短路处理，并得到初始电流 \(i_0\)。

## 8. 线性电感的 TR Companion

从电感方程开始：

$$
u=L\frac{di}{dt}
$$

等价地：

$$
\frac{di}{dt}=\frac{u}{L}
$$

对 \(t_n\) 到 \(t_{n+1}\) 积分：

$$
i_{n+1}-i_n
=
\int_{t_n}^{t_{n+1}}\frac{u(t)}{L}\,dt
$$

TR 用梯形公式近似积分：

$$
\int_{t_n}^{t_{n+1}}\frac{u(t)}{L}\,dt
\approx
\frac{h}{2}
\left(
\frac{u_n}{L}+\frac{u_{n+1}}{L}
\right)
$$

所以：

$$
i_{n+1}=i_n+\frac{h}{2L}(u_n+u_{n+1})
$$

现在展开：

$$
i_{n+1}
=
i_n
+
\frac{h}{2L}u_n
+
\frac{h}{2L}u_{n+1}
$$

把当前未知量项放前面：

$$
i_{n+1}
=
\frac{h}{2L}u_{n+1}
+
\left(
i_n+\frac{h}{2L}u_n
\right)
$$

因此：

$$
G_{\text{eq}}=\frac{h}{2L}
$$

$$
I_{\text{hist}}=i_n+\frac{h}{2L}u_n
$$

TR 需要保存：

```text
上一时刻电感电流 i_n
上一时刻电感电压 u_n
```

## 9. Norton Stamp 的统一形式

无论 C 还是 L，BE 还是 TR，只要写成：

$$
i=G_{\text{eq}}u+I_{\text{hist}}
$$

就可以使用同一个二端导纳 stamp。

若元件从节点 \(p\) 指向节点 \(m\)，\(u=v_p-v_m\)，\(i\) 正方向 \(p\to m\)，则：

$$
i
=
G_{\text{eq}}(v_p-v_m)+I_{\text{hist}}
$$

看节点 \(p\)。按“流出节点的元件电流”为正，流出 \(p\) 的电流就是：

$$
i
=
G_{\text{eq}}v_p-G_{\text{eq}}v_m+I_{\text{hist}}
$$

把未知量系数放到矩阵左边，把已知历史源移到右边：

$$
G_{\text{eq}}v_p-G_{\text{eq}}v_m
=
-I_{\text{hist}}
$$

所以节点 \(p\) 的 stamp 是：

$$
A_{p,p}\mathrel{+}=G_{\text{eq}},\quad
A_{p,m}\mathrel{-}=G_{\text{eq}},\quad
b_p\mathrel{-}=I_{\text{hist}}
$$

再看节点 \(m\)。电流 \(i\) 是从 \(p\to m\)，所以对节点 \(m\) 来说，流出 \(m\) 的电流是 \(-i\)：

$$
-i
=
-G_{\text{eq}}(v_p-v_m)-I_{\text{hist}}
=
-G_{\text{eq}}v_p+G_{\text{eq}}v_m-I_{\text{hist}}
$$

移项得到：

$$
-G_{\text{eq}}v_p+G_{\text{eq}}v_m
=
I_{\text{hist}}
$$

所以节点 \(m\) 的 stamp 是：

$$
A_{m,p}\mathrel{-}=G_{\text{eq}},\quad
A_{m,m}\mathrel{+}=G_{\text{eq}},\quad
b_m\mathrel{+}=I_{\text{hist}}
$$

把两个节点方程合起来，可以写成局部矩阵形式：

$$
\begin{bmatrix}
G_{\text{eq}} & -G_{\text{eq}}\\
-G_{\text{eq}} & G_{\text{eq}}
\end{bmatrix}
\begin{bmatrix}
v_p\\
v_m
\end{bmatrix}
=
\begin{bmatrix}
-I_{\text{hist}}\\
I_{\text{hist}}
\end{bmatrix}
$$

这就是一个普通二端导纳 stamp：

$$
G_{\text{eq}}
\begin{bmatrix}
1 & -1\\
-1 & 1
\end{bmatrix}
$$

再加一个历史电流源对 RHS 的贡献：

$$
I_{\text{hist}}
\begin{bmatrix}
-1\\
1
\end{bmatrix}
$$

所以写进全局 MNA 矩阵时，就是：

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

这就是 `MNAstamp.md` 中的约定。

## 10. 非线性动态元件

非线性电容：

$$
i=C(u)\frac{du}{dt}
$$

BE 直接离散：

$$
i_{n+1}=C(u_{n+1})\frac{u_{n+1}-u_n}{h}
$$

定义：

$$
g_C(u_{n+1})=
C(u_{n+1})\frac{u_{n+1}-u_n}{h}
$$

在 Newton 第 \(k\) 轮线性化：

$$
i
\approx
g_C(u^{(k)})+g_C'(u^{(k)})(u-u^{(k)})
$$

这里 \(u^{(k)}\) 是当前时间点 \(t_{n+1}\) 的第 \(k\) 次 Newton 猜测，不是上一时间点。

把线性化式子展开：

$$
i
\approx
g_C(u^{(k)})
+g_C'(u^{(k)})u
-g_C'(u^{(k)})u^{(k)}
$$

把含当前未知量 \(u\) 的项放前面：

$$
i
\approx
g_C'(u^{(k)})u
+
\left[
g_C(u^{(k)})-g_C'(u^{(k)})u^{(k)}
\right]
$$

于是仍然可以写成 Norton 形式：

$$
i=G^{(k)}u+I^{(k)}
$$

其中当前迭代的等效导纳是：

$$
G^{(k)}=g_C'(u^{(k)})
$$

当前迭代的等效历史/线性化源项是：

$$
I^{(k)}=g_C(u^{(k)})-g_C'(u^{(k)})u^{(k)}
$$

如果按这个简化模型 \(i=C(u)\frac{du}{dt}\)，则：

$$
g_C(u)=C(u)\frac{u-u_n}{h}
$$

对 \(u\) 求导：

$$
g_C'(u)
=
\frac{1}{h}
\left[
C'(u)(u-u_n)+C(u)
\right]
$$

所以在 Newton 第 \(k\) 轮：

$$
G^{(k)}
=
\frac{1}{h}
\left[
C'(u^{(k)})(u^{(k)}-u_n)+C(u^{(k)})
\right]
$$

而：

$$
I^{(k)}
=
C(u^{(k)})\frac{u^{(k)}-u_n}{h}
-
G^{(k)}u^{(k)}
$$

这里的 \(u_n\) 是上一时间点已经接受的历史值；\(u^{(k)}\) 是当前时间点 Newton 迭代中的猜测。每一轮 Newton 更新 \(u^{(k)}\)，就重新计算 \(G^{(k)}\) 和 \(I^{(k)}\)。

于是仍然能用 Norton stamp。

charge-based 写法和 capacitance-based 写法的区别，放在 `ChargeFlux模型与多端动态器件.md` 的 section 4 里专门讨论。这里先只记住：无论 \(g(u)\) 来自 \(C(u)\Delta u/h\) 还是来自 \([q(u)-q(u_n)]/h\)，Newton 线性化成 Norton stamp 的模板都是同一个。

非线性电感类似，只是通常先得到 \(u=g_L(i)\)，再转成 Norton 或保留支路电流形式。

## 11. Newton Loop 中发生什么

每个时间点 \(t_{n+1}\)：

```text
给定初值 x_{n+1}^{(0)}
while not converged:
    对每个元件按 x_{n+1}^{(k)} 生成线性化 stamp
    组装 J 和 RHS
    解线性方程，得到 x_{n+1}^{(k+1)}
    检查更新量/残差
```

和 DC Newton 的区别：

```text
DC：非线性 stamp 只依赖当前迭代点
TRAN：动态 stamp 还依赖历史状态和当前步长 h
```

例如电容 BE 的历史项依赖：

```text
u_n
h
```

TR 还依赖：

```text
i_n
```

## 12. 初始状态的来源

开始 transient 前需要：

```text
电容初始电压
电感初始电流
```

最常见流程：

```text
DC operating point:
    电容开路
    电感短路
```

然后：

```text
u_C0 = v_p - v_m
i_L0 = DC 解中的电感/0V源支路电流
```

如果使用 TR，还需要 \(i_C0\)、\(u_L0\) 这类历史量。

可以由元件方程计算：

```text
电容电流 i_C0：由 DC KCL 或 companion 初始化约定得到
电感电压 u_L0：DC 稳态下通常为 0
```

第一版实现可以保守处理：

```text
第一步用 BE 启动
之后再切到 TR
```

这样能避免 TR 一开始缺历史电流的问题。

## 13. Burden 第 11 章和 DAE 的关系

Burden 第 11 章讲的是 boundary-value problem，不是 DAE。

但里面的 finite-difference 思想很有用。

BVP 有：

$$
y''=p(x)y'+q(x)y+r(x)
$$

在网格点上用差分替代导数：

$$
y'(x_i)\approx \frac{w_{i+1}-w_{i-1}}{2h}
$$

$$
y''(x_i)\approx \frac{w_{i+1}-2w_i+w_{i-1}}{h^2}
$$

于是微分方程变成一个线性方程组：

$$
Aw=b
$$

和 transient DAE 的 direct discretization 对照：

```text
Burden 11:
    空间导数 -> 差分 -> 整体代数方程组

Najm 5:
    时间导数 -> BE/TR/BDF -> 每个时间点的 MNA 代数方程
```

共同思想：

```text
不要解析求解微分方程；
把导数局部替换成差分；
然后解代数方程。
```

## 14. Bare-Bones Transient Flow

一个最小 transient 流程：

```text
输入：t0, tstop, h_init

先做 DC operating point:
    disable dynamic elements
    Newton solve
    initialize capacitor voltages
    initialize inductor currents

恢复 dynamic elements
设置 n = 0

while t_n < tstop:
    h = choose_time_step()
    t_{n+1} = min(t_n + h, tstop)

    x_guess = x_n

    while Newton not converged:
        clear MNA matrix and RHS
        stamp linear resistive elements
        stamp independent sources at t_{n+1}
        stamp nonlinear resistive companion models
        stamp transient companion models using h and histories
        solve linear system
        update x_guess

    if Newton failed:
        reduce h and retry
    else:
        estimate LTE
        if LTE too large:
            reject, reduce h and retry
        else:
            accept x_{n+1}
            update capacitor/inductor histories
            choose next h
```

第一版可以先没有 LTE：

```text
固定步长
Newton failed -> h/2
成功 -> 接受
```

再逐步加入误差控制。
