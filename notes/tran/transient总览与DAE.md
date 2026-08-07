# Transient 总览与 DAE 学习笔记

参考：

- Farid N. Najm, *Circuit Simulation*, Chapter 5.1 Differential Network Equations
- Richard L. Burden, *Numerical Analysis*, Chapter 5.1 The Elementary Theory of Initial-Value Problems

说明：这份笔记只建立 transient analysis 的整体图景。具体积分公式、稳定性、伴随模型和电荷守恒分别放在后面的几份笔记里。

## 1. Transient Analysis 在解什么

DC analysis 关心的是某一个静态工作点：

$$
F(x)=0
$$

Transient analysis 关心的是电路随时间变化的轨迹：

$$
x(t_0), x(t_1), x(t_2), \dots
$$

这里 \(x(t)\) 仍然是 MNA 未知量向量，通常包括：

```text
1. 非地节点电压
2. 电压源支路电流
3. VCVS/CCVS 等 MNA 额外电流变量
4. 必要时的电感电流、内部动态节点或多端器件内部变量
```

Transient 的本质不是一次性解出完整函数 \(x(t)\)，而是：

```text
已知 t_n 的历史状态
  -> 选择下一个时间点 t_{n+1}
  -> 把动态元件离散化
  -> 得到 t_{n+1} 的代数 MNA 方程
  -> 解出 x_{n+1}
  -> 更新历史状态
  -> 继续往前走
```

所以 transient solver 外观看起来像：

```text
DC operating point
  -> time-step loop
       -> Newton loop
            -> stamp
            -> solve linear system
       -> accept/reject step
       -> update dynamic histories
```

这就是 SPICE `.tran` 的主骨架。

## 2. 为什么电路会出现微分方程

KCL 和 KVL 本身仍然是代数约束。

真正带来微分的是动态元件：

```text
电容 C：电流取决于电荷变化率
电感 L：电压取决于磁通变化率
```

线性电容：

$$
i_C(t)=C\frac{dv_C(t)}{dt}
$$

更一般地，电容电流来自电荷：

$$
i_C(t)=\frac{dq(t)}{dt}
$$

如果 \(q=q(v)\)，则：

$$
i_C(t)=\frac{dq}{dv}\frac{dv}{dt}=C(v)v'(t)
$$

线性电感：

$$
v_L(t)=L\frac{di_L(t)}{dt}
$$

更一般地，电感电压来自磁通：

$$
v_L(t)=\frac{d\phi(t)}{dt}
$$

如果 \(\phi=\phi(i)\)，则：

$$
v_L(t)=\frac{d\phi}{di}\frac{di}{dt}=L(i)i'(t)
$$

因此：

```text
电阻、独立源、受控源 -> 代数关系
电容、电感 -> 微分关系
两者和 KCL/KVL 合在一起 -> 微分-代数方程
```

## 3. Dynamic MNA 的几种形式

在线性动态电路中，MNA 可以写成：

$$
Gx(t)+Dx'(t)=s(t)
$$

其中：

```text
G：电阻、受控源、电压源约束等代数部分
D：电容、电感等动态元件贡献
s(t)：独立源，可能随时间变化
```

如果有非线性电阻类器件，比如二极管、MOS channel，DC 笔记里已经写过：

$$
Gx + H g(x)=s
$$

把线性动态元件也加进去：

$$
Gx(t)+Hg(x(t))+Dx'(t)=s(t)
$$

如果动态元件本身也是非线性的，比如 \(C(v)\)、\(L(i)\)，则可写成：

$$
Gx(t)+Hg(x(t))+D(x(t))x'(t)=s(t)
$$

最一般的抽象形式是：

$$
F(x,x',t)=0
$$

这就是 DAE 的形式。

## 4. ODE 和 DAE 的区别

ODE 是 ordinary differential equation，常见标准形式是：

$$
x'(t)=f(x,t)
$$

它直接告诉你：

```text
当前位置 x
当前时间 t
  -> 斜率 x'
```

然后数值算法就可以沿着斜率一步步往前走。

DAE 是 differential-algebraic equation，形式是：

$$
F(x,x',t)=0
$$

它不一定能整理成：

$$
x'=f(x,t)
$$

因为里面既有微分关系，也有代数约束。

电路里最常见的 DAE 形式是：

$$
Gx(t)+Dx'(t)=s(t)
$$

如果 \(D\) 可逆，可以改写成：

$$
x'(t)=D^{-1}(s(t)-Gx(t))
$$

这时它就是显式 ODE 形式。

但 MNA 里的 \(D\) 经常不可逆，因为：

```text
1. 很多节点没有电容。
2. 电压源约束行没有微分项。
3. 电阻网络只提供代数关系。
4. 受控源、电压源、电感支路变量会引入纯代数约束。
```

这句话容易被误解，所以要说精确一点：

```text
D 不可逆只说明：
    原始 MNA 方程不能直接通过 D^{-1} 解出完整 x'。

它不说明：
    这个电路在消去约束后一定不能等价写成 ODE。
```

MNA 的 \(x\) 往往不是最小状态变量。它里面混着：

```text
真正携带动态状态的变量：
    电容电压
    电感电流

由 KCL/KVL/理想源瞬时决定的代数变量：
    普通节点电压
    电压源支路电流
    受控源引入的辅助电流
```

所以更准确的问题不是：

```text
D 是否可逆？
```

而是：

```text
能不能从 Gx + Dx' = s(t) 中找出代数约束，
再消去非状态变量，
最后让剩下的状态导数被唯一决定？
```

### 4.1 从 \(Gx+Dx'=s\) 找代数约束

先说明维数。标准 MNA 线性系统通常是方阵：

$$
x\in \mathbb{R}^n,\quad G,D\in \mathbb{R}^{n\times n},\quad s(t)\in \mathbb{R}^n
$$

所以这里的 \(l\in\mathbb{R}^n\)，\(l^T\) 是一个 \(1\times n\) 行向量。

更一般地，如果写成矩形 DAE：

$$
G,D\in\mathbb{R}^{m\times n}
$$

那么 \(l\) 的维数应该是方程数 \(m\)，因为 \(l^T\) 是在“组合方程”，不是在“组合未知量”。标准 MNA 里 \(m=n\)，所以这两个数刚好一样。

把方程写成：

$$
Dx'=s(t)-Gx
$$

如果 \(D\) 不可逆，就看 \(D\) 的左零空间。

若存在非零向量 \(l\)，使：

$$
l^TD=0
$$

用 \(l^T\) 左乘原方程：

$$
l^TGx+l^TDx'=l^Ts(t)
$$

因为 \(l^TDx'=0\)，得到：

$$
l^TGx=l^Ts(t)
$$

这就是代数约束。

如果左零空间有多维，可以把所有这样的约束合起来写成：

$$
Cx=d(t)
$$

其中：

$$
C=LG,\quad d(t)=Ls(t),\quad LD=0
$$

如果左零空间维数是 \(k\)，则在标准 MNA 方阵情形下：

$$
L\in\mathbb{R}^{k\times n}
$$

这里 \(L\) 的每一行都是一个 \(l_i^T\)，也就是 \(D\) 的一个左零空间方向：

$$
l_i^TD=0
$$

直觉：

```text
D 的左零空间告诉我们：
哪些方程组合里导数项会消失。

导数项消失后，
剩下的就是当前变量必须满足的瞬时代数关系。
```

### 4.2 消去代数变量

接下来把变量分成：

$$
x=
\begin{bmatrix}
y\\
z
\end{bmatrix}
$$

其中：

```text
y：希望保留的状态变量
z：希望由约束消去的代数变量
```

代数约束：

$$
Cx=d(t)
$$

写成分块形式：

$$
C_y y+C_z z=d(t)
$$

到这里为止，只是形式上把 \(x\) 分成了两组变量，还没有保证 \(z\) 真的能被消去。

现在再回头看维数。设：

$$
x\in\mathbb{R}^n,\quad y\in\mathbb{R}^r,\quad z\in\mathbb{R}^p,\quad r+p=n
$$

同时假设 \(C\) 里已经只保留独立约束，且：

$$
C\in\mathbb{R}^{k\times n},\quad \operatorname{rank}(C)=k
$$

也就是有 \(k\) 条独立代数约束。于是分块矩阵的维数是：

$$
C_y\in\mathbb{R}^{k\times r},\quad C_z\in\mathbb{R}^{k\times p}
$$

现在才开始检查：这个分法能不能靠约束消去 \(z\)。

要谈 \(C_z^{-1}\)，\(C_z\) 必须先是方阵，所以必须有：

$$
p=k
$$

也就是：

```text
被消去变量的个数 = 独立代数约束的个数
```

这时：

$$
C_z\in\mathbb{R}^{k\times k}
$$

即使 \(C_z\) 是方阵，也还要：

$$
\det(C_z)\ne 0
$$

也就是选中的这些 \(z\) 变量在约束里独立出现。

只有这两关都过了，才可以由约束唯一解出：

$$
z=C_z^{-1}(d(t)-C_y y)
$$

这一步才是真正的“消去非状态变量”。

这个维数匹配非常关键：

```text
k 条独立代数约束
最多只能靠这些约束唯一消去 k 个变量。

如果想消去的变量少于 k 个：
    约束还剩下额外限制，状态变量 y 不能随便取。

如果想消去的变量多于 k 个：
    方程数量不够，z 不可能被唯一决定。
```

所以 \(C_z\) 可逆不是一个自动成立的事实，而是在说：

```text
1. 独立约束数 = 被消去变量数。
2. 这些被选中的变量在约束里独立出现。
```

如果 \(p\ne k\)，\(C_z\) 根本不是方阵，不能谈可逆。

如果 \(p=k\) 但 \(C_z\) 奇异，说明这组变量选得不好，或者约束本身在这个点附近退化。此时不能用这组 \(z\) 做局部消元。

这也解释了 MNA 里理想电压源电流的麻烦。电压源会引入一个额外未知量 \(i_V\)，但它自己的约束是：

$$
v_p-v_m=V_s(t)
$$

这条约束只含节点电压，不含 \(i_V\)。因此，不能靠这条电压源约束把 \(i_V\) 消掉。

如果把 \(i_V\) 放进 \(z\)，那么在这条约束对应的 \(C_z\) 列里，它的系数是 0：

```text
电压源约束行：v_p - v_m = V_s(t)
i_V 列：0
```

这说明：

```text
电压源约束决定的是一个电压组合，
不是电压源支路电流。
```

\(i_V\) 是否能被消去，要看其他代数方程，尤其是 KCL 和电阻/受控源关系，能不能一起唯一决定它。若不能，它就只能作为代数未知量留在 MNA/DAE 里，而不是状态变量。

在线性约束 \(Cx=d(t)\) 中，如果 \(C\) 满行秩 \(k\)，总能从 \(C\) 的列里挑出 \(k\) 列组成一个非奇异子矩阵；对应的变量就可以作为某一组可消去的 \(z\)。但这组 \(z\) 不一定刚好等于电路直觉上最想消去的那些变量。

对非线性约束 \(c(x,t)=0\)，对应条件是隐函数定理：

$$
\frac{\partial c}{\partial z}
$$

必须是 \(k\times k\) 非奇异矩阵，才能在局部写成：

$$
z=g(y,t)
$$

### 4.3 再看状态导数是否唯一

消去 \(z\) 后，因为：

$$
z=g(y,t)
$$

沿着合法轨迹还会有：

$$
z'=g_y(y,t)y'+g_t(y,t)
$$

把 \(z\) 和 \(z'\) 代回原方程：

$$
Gx+Dx'=s(t)
$$

如果最后能整理成：

$$
M(y,t)y'=q(y,t)
$$

并且：

$$
M(y,t)
$$

可逆，那么才得到：

$$
y'=M(y,t)^{-1}q(y,t)
$$

这时电路在这个局部区域内才等价于一个 ODE。

所以完整判断链条是：

```text
1. 从 D 的左零空间找代数约束 Cx=d(t)。
2. 尝试分块 x=(y,z)。
3. 看 C_z 是否可逆，能不能唯一消去 z。
4. 把 z=g(y,t) 和 z' 代回动态方程。
5. 看剩下的状态导数矩阵 M 是否可逆。
6. M 可逆，才得到 y'=f(y,t)。
```

### 4.4 另一种等价直觉：约束求导

代数约束是：

$$
Cx=d(t)
$$

合法轨迹不仅要满足它，还要满足它的导数：

$$
Cx'=d'(t)
$$

所以 \(x'\) 同时要满足：

$$
Dx'=s(t)-Gx
$$

和：

$$
Cx'=d'(t)
$$

合起来：

$$
\begin{bmatrix}
D\\
C
\end{bmatrix}
x'
=
\begin{bmatrix}
s(t)-Gx\\
d'(t)
\end{bmatrix}
$$

如果这个扩展系统能在合法状态上唯一决定 \(x'\)，说明虽然原始 \(D\) 不可逆，但约束导数补上了缺失的信息。

这也是 DAE 和 ODE 的关键差别：

```text
ODE：
    原方程直接给 x'=f(x,t)。

DAE：
    原方程里有代数约束；
    有些导数信息藏在约束的导数里；
    是否能化成 ODE，要看这些约束能不能被一致地消去。
```

## 5. 一个简单例子：RC 是 ODE

考虑一个电阻和电容构成的一阶 RC：

```text
Vin -> R -> node v -> C -> ground
```

节点 KCL：

$$
\frac{v(t)-v_{in}(t)}{R}+C\frac{dv(t)}{dt}=0
$$

整理：

$$
\frac{dv(t)}{dt}=\frac{1}{RC}(v_{in}(t)-v(t))
$$

这是 ODE，因为只有一个状态变量 \(v(t)\)，而且可以直接写出 \(v'\)。

### 5.1 同一个 RC，如果用冗余 MNA 变量写

现在故意把同一个物理节点拆成两个变量 \(v_1,v_2\)，中间用电阻约束它们：

```text
current source -> v1 -- R -- v2
                 |
                 C
                 |
               ground
```

方程可以写成：

$$
C v_1' + \frac{v_1-v_2}{R}=I(t)
$$

$$
\frac{v_2-v_1}{R}=0
$$

令：

$$
x=
\begin{bmatrix}
v_1\\
v_2
\end{bmatrix}
$$

则：

$$
D=
\begin{bmatrix}
C & 0\\
0 & 0
\end{bmatrix}
$$

所以 \(D\) 不可逆。

但这并不代表这个电路不能写成 ODE。第二行给出代数约束：

$$
v_2-v_1=0
$$

也就是：

$$
v_2=v_1
$$

如果选：

$$
y=v_1,\quad z=v_2
$$

约束写成：

$$
-y+z=0
$$

这里和 \(z\) 相关的矩阵就是：

$$
C_z=1
$$

它可逆，所以能消去：

$$
z=y
$$

代回第一行：

$$
C y' + \frac{y-y}{R}=I(t)
$$

得到：

$$
y'=\frac{I(t)}{C}
$$

这说明：

```text
完整 MNA 里的 D 是奇异的；
但消去代数变量后，剩下的状态方程仍然是 ODE。
```

所以 \(D\) 奇异只能说明：

```text
当前变量 x 不是最小状态变量。
```

不能直接说明：

```text
电路本身无法 ODE 化。
```

## 6. 一个更接近 MNA 的例子：电压源让方程变成 DAE

考虑电压源强制某节点电压：

```text
V1 node 0 PULSE(...)
C1 node 0 C
```

MNA 里会同时有：

```text
节点 KCL：C v'(t) + i_V(t) = 0
电压源约束：v(t) = V1(t)
```

未知量可以取：

$$
x(t)=
\begin{bmatrix}
v(t)\\
i_V(t)
\end{bmatrix}
$$

方程包含：

$$
C v'(t)+i_V(t)=0
$$

以及：

$$
v(t)-V_1(t)=0
$$

第二个方程没有导数项，是纯代数约束。所以整体是 DAE。

从电路角度看，这完全正常：

```text
电压源直接规定节点电压，
电容电流由这个被规定的电压变化率决定。
```

但从数学角度看，\(x'\) 不能被简单独立地解出来。

## 7. SPICE 为什么使用 Direct Discretization

如果强行把所有电路转成状态变量 ODE，需要选择状态变量、消除约束、处理拓扑特殊情况。这在通用电路仿真器里很麻烦，也不适合频繁变动的大规模网表。

SPICE 的办法是 direct discretization：

```text
不要先把 DAE 变成 ODE。
直接把 x'(t_{n+1}) 用差分公式替换掉。
```

例如 Backward Euler：

$$
x'(t_{n+1})\approx \frac{x_{n+1}-x_n}{h}
$$

把它代入：

$$
F(x,x',t)=0
$$

得到：

$$
F\left(x_{n+1},\frac{x_{n+1}-x_n}{h},t_{n+1}\right)=0
$$

这已经没有连续时间导数了，而是一个关于 \(x_{n+1}\) 的代数方程。

对电路来说，它会变成：

```text
动态元件被替换成 companion model
整个电路变成一个 DC-like 电路
再用 MNA + Newton/LU 求解
```

## 8. Transient 和 DC Solver 的关系

DC solver 解：

$$
F(x)=0
$$

Transient 每个时间点也解：

$$
F_{n+1}(x_{n+1})=0
$$

区别是 transient 的 \(F_{n+1}\) 里包含历史项：

```text
上一步电容电压
上一步电容电流
上一步电感电流
上一步电感电压
多步法需要更早的历史点
```

因此 transient solver 可以复用大量 DC solver 的基础设施：

```text
parser
MNA unknown indexing
linear stamp
nonlinear device linearization
Newton loop
LU solver
convergence check
```

新增的是：

```text
1. 时间源的求值：s(t)
2. 动态元件历史状态
3. BE/TR/BDF companion model
4. time-step loop
5. accept/reject 和 step-size control
6. 初始条件处理
```

## 9. 初始条件为什么重要

Transient 从 \(t_0\) 开始，需要知道动态元件状态。

电容需要：

$$
v_C(t_0)
$$

电感需要：

$$
i_L(t_0)
$$

最常见流程：

```text
先做 DC operating point
  电容开路 -> 得到电容两端初始电压
  电感短路 -> 得到电感初始电流
再开始 transient
```

如果用户指定 `.ic` 或 `uic`，则可以跳过或修改 operating point 初始化。但第一版实现可以先按：

```text
先 DC OP，再 transient
```

来做。

## 10. 要先抓住的一句话

Transient analysis 不是“给 ODE 套一个算法”这么简单。

在通用电路仿真里，它更准确地说是：

```text
动态 MNA 形成 DAE
  -> 用 BE/TR/BDF 直接离散化
  -> 动态元件变成带历史项的 companion model
  -> 每个时间点解一个 DC-like 非线性代数方程
  -> 用误差和收敛情况控制下一步时间步长
```

后面几份笔记分别回答：

```text
ODE 数值法从哪里来
多步法和变步长怎么做
为什么稳定性决定了电路中常用 BE/TR/BDF
DAE 如何直接离散成 MNA companion model
非线性动态器件为什么要用 charge/flux-based model
```
