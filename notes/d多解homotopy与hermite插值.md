# 多解 Homotopy 与 Hermite 插值

这份笔记只讨论多解 homotopy 路径如何在目标截面 $t=1$ 处取解，以及为什么要用 Hermite 插值。Hermite 部分依据 Burden《Numerical Analysis》的讲法整理。

## 1. 多解追踪真正要找什么

原始 DC 问题是：

$$
F(x)=0.
$$

当前 fixed-point homotopy 写成：

$$
H(x,t)=tF(x)+(1-t)A_h(x-x_0)=0.
$$

因此 $t=0$ 时是辅助问题，$t=1$ 时辅助项消失，才得到原始 DC 方程。pseudo-arclength continuation 追踪的是增广曲线：

$$
z(s)=
\begin{bmatrix}
x(s)\\
t(s)
\end{bmatrix},
\qquad
H(x(s),t(s))=0,
$$

其中 $s$ 是弧长。曲线可以在 $t=1$ 平面上穿过多次；每次穿过都可能对应一个不同的 DC 工作点。多解模式不能在第一次到达 $t=1$ 后停止，而要继续沿曲线走，并记录后续穿过该平面的点。

一次 arclength 步可能从 $t_0<1$ 直接走到 $t_1>1$。这两个端点都在 homotopy 曲线上，但都不在目标平面 $t=1$ 上。直接拿越过后的 $x_1$ 去解原始 DC 问题可以工作，却没有充分利用“这一段曲线在哪里穿过 $t=1$”的信息。Hermite 插值正是用来估计这个交点。

## 2. Burden 的 Hermite 插值：同时匹配位置和切线

普通 Lagrange 插值只要求 $P(s_i)=f(s_i)$；Hermite 插值还要求 $P'(s_i)=f'(s_i)$。所以它不仅经过数据点，而且在数据点处具有相同切线。这种同时贴合函数值和导数的性质称为 osculating。

给定 $n+1$ 个不同节点 $s_0,\ldots,s_n$，以及每个节点的函数值和一阶导数，共有 $2n+2$ 个条件。因此存在唯一的 Hermite 多项式 $H_{2n+1}$，其次数至多为 $2n+1$，满足：

$$
H_{2n+1}(s_i)=f(s_i),
\qquad
H'_{2n+1}(s_i)=f'(s_i),
\qquad i=0,\ldots,n.
$$

令 $L_{n,j}(s)$ 为第 $j$ 个 Lagrange 基函数，则 Burden 给出：

$$
H_{2n+1}(s)=
\sum_{j=0}^{n}f(s_j)H_{n,j}(s)+
\sum_{j=0}^{n}f'(s_j)\widehat H_{n,j}(s),
$$

$$
H_{n,j}(s)=
\left[1-2(s-s_j)L'_{n,j}(s_j)\right]L_{n,j}(s)^2,
$$

$$
\widehat H_{n,j}(s)=(s-s_j)L_{n,j}(s)^2.
$$

$L_{n,j}(s)^2$ 使其他节点的函数值和导数同时为零；$H_{n,j}$ 在自身节点提供“值为 1、导数为 0”的自由度，$\widehat H_{n,j}$ 提供“值为 0、导数为 1”的自由度。把它们相加，就正好满足所有约束。

### 2.1 按 Burden 的顺序验证这个定理

下面只证明这个公式确实插值了给定的函数值和一阶导数。Burden 在定理的证明中也是先做这件事；唯一性和误差公式放在后面的习题中处理。

先回忆 Lagrange 基函数的节点性质：

$$
L_{n,j}(s_i)=
\begin{cases}
0, & i\ne j,\\
1, & i=j.
\end{cases}
$$

### 第一步：函数值

当 $i\ne j$ 时，$L_{n,j}(s_i)=0$，所以：

$$
H_{n,j}(s_i)=0,
\qquad
\widehat H_{n,j}(s_i)=0.
$$

当 $i=j$ 时，$s-s_i=0$ 且 $L_{n,i}(s_i)=1$，所以：

$$
H_{n,i}(s_i)=
\left[1-2(s_i-s_i)L'_{n,i}(s_i)\right]\cdot1^2=1,
$$

$$
\widehat H_{n,i}(s_i)=(s_i-s_i)\cdot1^2=0.
$$

将这些结果代入总和，在节点 $s_i$ 只有 $f(s_i)H_{n,i}(s_i)$ 留下：

$$
H_{2n+1}(s_i)=f(s_i).
$$

### 第二步：一阶导数

先看函数值基函数。对：

$$
H_{n,j}(s)=
\left[1-2(s-s_j)L'_{n,j}(s_j)\right]L_{n,j}(s)^2
$$

求导：

$$
H'_{n,j}(s)=
-2L'_{n,j}(s_j)L_{n,j}(s)^2+
\left[1-2(s-s_j)L'_{n,j}(s_j)\right]
2L_{n,j}(s)L'_{n,j}(s).
$$

若 $i\ne j$，上式每一项都有 $L_{n,j}(s_i)$ 因子，故 $H'_{n,j}(s_i)=0$。若 $i=j$，代入 $L_{n,i}(s_i)=1$ 以及 $s_i-s_i=0$：

$$
H'_{n,i}(s_i)=
-2L'_{n,i}(s_i)+2L'_{n,i}(s_i)=0.
$$

所以：

$$
H'_{n,j}(s_i)=0
\qquad \text{对所有 }i,j\text{ 都成立}.
$$

再看导数基函数：

$$
\widehat H_{n,j}(s)=(s-s_j)L_{n,j}(s)^2.
$$

求导：

$$
\widehat H'_{n,j}(s)=
L_{n,j}(s)^2+2(s-s_j)L_{n,j}(s)L'_{n,j}(s).
$$

若 $i\ne j$，$L_{n,j}(s_i)=0$，故 $\widehat H'_{n,j}(s_i)=0$。若 $i=j$，第二项含 $s_i-s_i$，第一项为 $1^2$，因此：

$$
\widehat H'_{n,i}(s_i)=1.
$$

综上：

$$
\widehat H'_{n,j}(s_i)=
\begin{cases}
0, & i\ne j,\\
1, & i=j.
\end{cases}
$$

对总 Hermite 多项式求导并代入 $s_i$，只有 $f'(s_i)\widehat H'_{n,i}(s_i)$ 留下：

$$
H'_{2n+1}(s_i)=f'(s_i).
$$

这就证明了该构造同时经过每个点并匹配每个点的切线。

### 唯一性与误差项为什么成立

若有两个次数至多为 $2n+1$ 的多项式都满足这些值和导数条件，它们的差 $D(s)$ 在每个 $s_i$ 都有 $D(s_i)=0$ 且 $D'(s_i)=0$，所以每个 $s_i$ 都是 $D$ 的二重根。于是 $D$ 含有 $2n+2$ 个根（按重数计），但它的次数至多为 $2n+1$；只能有 $D\equiv0$。因此 Hermite 多项式唯一。

### 2.2 误差项的完整推导

现在固定一个要近似的点 $s$，并先假设它不等于任何插值节点；若 $s=s_i$，误差本来就是零，公式显然成立。记：

$$
\omega(t)=\prod_{j=0}^{n}(t-s_j)^2.
$$

我们想证明：

$$
f(s)-H_{2n+1}(s)=
\frac{f^{(2n+2)}(\xi)}{(2n+2)!}\omega(s).
$$

Burden 的做法不是直接处理误差，而是构造一个在所有节点和目标点都为零的辅助函数：

$$
g(t)=f(t)-H_{2n+1}(t)-
\frac{\omega(t)}{\omega(s)}
\left[f(s)-H_{2n+1}(s)\right].
$$

先看插值节点 $s_i$。因为 Hermite 多项式已经匹配函数值：

$$
f(s_i)-H_{2n+1}(s_i)=0,
$$

又因为 $\omega(s_i)=0$，所以：

$$
g(s_i)=0.
$$

再对 $g$ 求导：

$$
g'(t)=f'(t)-H'_{2n+1}(t)-
\frac{\omega'(t)}{\omega(s)}
\left[f(s)-H_{2n+1}(s)\right].
$$

在 $s_i$ 处，前两项因 Hermite 匹配导数而相消。并且 $\omega(t)$ 含有 $(t-s_i)^2$，所以 $\omega'(s_i)=0$。因此：

$$
g'(s_i)=0.
$$

这说明每个 $s_i$ 都是 $g$ 的二重根：既有 $g(s_i)=0$，也有 $g'(s_i)=0$。一共得到 $2n+2$ 个零点计数。

构造 $g$ 时特意除以 $\omega(s)$，就是为了让目标点也成为零点：

$$
g(s)=f(s)-H_{2n+1}(s)-
\frac{\omega(s)}{\omega(s)}
\left[f(s)-H_{2n+1}(s)\right]=0.
$$

所以 $g$ 总共有 $2n+3$ 个零点计数：$n+1$ 个二重插值节点，再加目标点 $s$。反复应用 Rolle 定理，存在某个 $\xi$ 位于这些点包围的区间内，使得：

$$
g^{(2n+2)}(\xi)=0.
$$

现在对辅助函数取 $2n+2$ 阶导数。Hermite 多项式次数至多为 $2n+1$，所以：

$$
H_{2n+1}^{(2n+2)}(t)=0.
$$

而 $\omega(t)$ 是首项系数为 1、次数为 $2n+2$ 的多项式，因此：

$$
\omega^{(2n+2)}(t)=(2n+2)!.
$$

代入 $g^{(2n+2)}(\xi)=0$：

$$
0=f^{(2n+2)}(\xi)-
\frac{(2n+2)!}{\omega(s)}
\left[f(s)-H_{2n+1}(s)\right].
$$

整理即得：

$$
f(s)-H_{2n+1}(s)=
\frac{f^{(2n+2)}(\xi)}{(2n+2)!}
\omega(s)
=
\frac{f^{(2n+2)}(\xi)}{(2n+2)!}
\prod_{j=0}^{n}(s-s_j)^2.
$$

误差式里的平方不是巧合：它来自每个节点同时匹配值和一阶导数，也就是误差在每个节点都有二重零。若只做普通 Lagrange 插值，每个节点只有一重零，误差中就只会出现 $\prod_j(s-s_j)$。

当只有一个节点时，Hermite 多项式就是该点的 Taylor 多项式；当完全不给导数时，问题退化为 Lagrange 插值。Hermite 介于两者之间：它使用相邻点的值，也使用曲线离开这些点时的方向。

## 3. 重复节点与差商：Burden 的程序构造法

直接计算上面的 Lagrange 基函数及其导数比较麻烦。Burden 把每个节点重复一次：

$$
z_{2i}=z_{2i+1}=s_i.
$$

普通一阶差商在重复节点上会出现 $0/0$：

$$
f[z_{2i},z_{2i+1}]
=
\frac{f(z_{2i+1})-f(z_{2i})}{z_{2i+1}-z_{2i}}.
$$

但两个点合并时，割线斜率的极限就是导数，所以定义：

$$
f[z_{2i},z_{2i+1}]=f'(s_i).
$$

其余高阶差商仍使用普通递推：

$$
f[z_i,\ldots,z_{i+j}]=
\frac{f[z_{i+1},\ldots,z_{i+j}]-f[z_i,\ldots,z_{i+j-1}]}{z_{i+j}-z_i}.
$$

最后取差商表的对角线，写成 Newton 形式：

$$
H_{2n+1}(s)=f[z_0]+
\sum_{k=1}^{2n+1}f[z_0,\ldots,z_k]
\prod_{r=0}^{k-1}(s-z_r).
$$

这说明 Hermite 并不是另一套与 Newton 差商无关的插值理论；它就是把“导数等于合并节点时的差商极限”放进 Newton 插值表。

若 $f\in C^{2n+2}$，误差为：

$$
f(s)-H_{2n+1}(s)=
\frac{f^{(2n+2)}(\xi)}{(2n+2)!}
\prod_{j=0}^{n}(s-s_j)^2.
$$

每个节点的因子都是平方，是因为函数值和一阶导数都已匹配。

## 4. 两端点时的三次 Hermite 插值

当前代码只需要一段路径的两个端点，因此是最常用的三次 Hermite 情形。给定：

$$
(s_0,y_0,y'_0),
\qquad
(s_1,y_1,y'_1),
$$

令：

$$
h=s_1-s_0,
\qquad
u=\frac{s-s_0}{h}\in[0,1].
$$

四个基函数是：

$$
h_{00}=2u^3-3u^2+1,
\qquad
h_{10}=u^3-2u^2+u,
$$

$$
h_{01}=-2u^3+3u^2,
\qquad
h_{11}=u^3-u^2.
$$

三次 Hermite 多项式为：

$$
\mathcal H(s)=
h_{00}(u)y_0+h_{10}(u)h y'_0+
h_{01}(u)y_1+h_{11}(u)h y'_1.
$$

### 4.1 四个三次基函数是怎样解出来的

这里有两个不同含义的 $h$：单独出现的 $h=s_1-s_0$ 是区间长度；下标形式 $h_{00},h_{10},h_{01},h_{11}$ 只是四个基函数的名字，两者没有相乘或包含关系。

归一化变量把任意区间搬到标准区间：

$$
s=s_0\Rightarrow u=0,
\qquad
s=s_1\Rightarrow u=1.
$$

一般三次式有四个系数，因此刚好能满足“左右端的函数值与一阶导数”这四个条件。先为这四种条件各造一个基函数：

| 基函数 | $u=0$ 的值 | $u=1$ 的值 | $u=0$ 的导数 | $u=1$ 的导数 |
|---|---:|---:|---:|---:|
| $h_{00}$ | 1 | 0 | 0 | 0 |
| $h_{10}$ | 0 | 0 | 1 | 0 |
| $h_{01}$ | 0 | 1 | 0 | 0 |
| $h_{11}$ | 0 | 0 | 0 | 1 |

表中导数先全部理解为对 $u$ 求导。这样 $h_{00}$ 只保留左端函数值，$h_{10}$ 只保留左端导数；右端两个基函数同理。

先求 $h_{00}$。令：

$$
p(u)=au^3+bu^2+cu+d,
\qquad
p'(u)=3au^2+2bu+c.
$$

它要满足：

$$
p(0)=1,
\quad p'(0)=0,
\quad p(1)=0,
\quad p'(1)=0.
$$

前两个条件给出 $d=1,c=0$；后两个条件给出：

$$
a+b=-1,
\qquad
3a+2b=0.
$$

解得 $a=2,b=-3$，故：

$$
h_{00}(u)=2u^3-3u^2+1.
$$

再求 $h_{10}$。它要满足：

$$
p(0)=0,
\quad p'(0)=1,
\quad p(1)=0,
\quad p'(1)=0.
$$

所以 $d=0,c=1$，并且：

$$
a+b=-1,
\qquad
3a+2b=-1.
$$

解得 $a=1,b=-2$，故：

$$
h_{10}(u)=u^3-2u^2+u.
$$

右端两项按同样方法解出。$h_{01}$ 的条件是 $p(0)=0,p'(0)=0,p(1)=1,p'(1)=0$，因此：

$$
h_{01}(u)=-2u^3+3u^2.
$$

$h_{11}$ 的条件是 $p(0)=0,p'(0)=0,p(1)=0,p'(1)=1$，因此：

$$
h_{11}(u)=u^3-u^2.
$$

把 $y_0,y'_0,y_1,y'_1$ 分别乘到这些基函数上再相加，每一项只激活它自己的端点条件，因此组合后会满足全部四个条件。

最后处理导数缩放。表中 $h_{10},h_{11}$ 的导数是对 $u$ 的导数，但已知 $y'_0,y'_1$ 是对 $s$ 的导数。由：

$$
u=\frac{s-s_0}{h},
\qquad
\frac{du}{ds}=\frac{1}{h},
$$

可得：

$$
\frac{d}{ds}h_{10}(u)=
\frac{1}{h}\frac{d}{du}h_{10}(u).
$$

因此左端导数项必须写成：

$$
h\,y'_0h_{10}(u).
$$

其对 $s$ 求导时，前面的 $h$ 会与 $du/ds=1/h$ 抵消，留下准确的 $y'_0$。右端的 $h\,y'_1h_{11}(u)$ 完全同理。这就是代码中 `span * derivative` 的数学来源。

它满足：

$$
\mathcal H(s_0)=y_0,
\quad
\mathcal H(s_1)=y_1,
\quad
\mathcal H'(s_0)=y'_0,
\quad
\mathcal H'(s_1)=y'_1.
$$

此时误差是：

$$
f(s)-\mathcal H(s)=
\frac{f^{(4)}(\xi)}{4!}(s-s_0)^2(s-s_1)^2.
$$

## 5. 用在多解 homotopy 的 crossing/endgame

对一段已接受的 pseudo-arclength 路径，已知：

$$
(z_0,s_0,q_0),
\qquad
(z_1,s_1,q_1),
\qquad
q=\frac{dz}{ds}.
$$

这里 $q_0,q_1$ 就是两端由 `computeHomotopyTangent` 求得的单位切向量。因为 $z=[x;t]$，对整个向量逐分量使用三次 Hermite 可得：

$$
\widehat z(s)=
h_{00}(u)z_0+h_{10}(u)h q_0+
h_{01}(u)z_1+h_{11}(u)h q_1.
$$

$\widehat z(s)$ 的最后一个分量是 $\widehat t(s)$。若：

$$
(t_0-1)(t_1-1)<0,
$$

说明本段跨过了目标平面。先解一元方程：

$$
\widehat t(s_\ast)=1,
\qquad s_\ast\in(s_0,s_1).
$$

代码中把 $s_\ast$ 写成归一化位置 $u_\ast$，并对连续的三次函数 $\widehat t(u)-1$ 二分求根。随后代回向量插值：

$$
\widehat z_\ast=\widehat z(s_\ast),
\qquad
x_\ast=\text{取 }\widehat z_\ast\text{ 的前 }n\text{ 个分量}.
$$

流程是：

```text
corrector 得到本段两个 homotopy 曲线端点
    ↓ 端点 t 值跨过 1
以两端 z、dz/ds 作三次 Hermite
    ↓ 解出插值曲线的 t=1 位置
插值得到 x*
    ↓
以 x* 为初值，对真实 DC 方程 F(x)=0 做最终 damped Newton
    ↓
去重后记录一个解；continuation 继续追踪后续穿越
```

插值得到的 $(x_\ast,1)$ 只是曲线局部三次近似上的点，不保证严格满足 $H(x_\ast,1)=0$，更不保证已满足 $F(x_\ast)=0$。它的作用是把最终 Newton 的初值从越界端点 $x_1$ 拉到目标截面附近；最终 Newton 才负责把它精确收敛为 DC 解。

SFU 的 `pchomotopy.m` 同样在 crossing 后对 $\lambda(s)$ 做 Hermite，并以 $\lambda=1$ 的根估计 endgame 步长。当前代码使用 pseudo-arclength predictor-corrector，而不是 SFU 的高阶 ODE 多步积分器，因此没有复用它的“重设下一 ODE 步”机制；这里直接插出 $x_\ast$ 并交给最终 Newton，是对同一 endgame 思想的对应实现。
