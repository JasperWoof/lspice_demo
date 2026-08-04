# Arclength 学习笔记：从作者思路到 Predictor-Corrector

这份笔记的目标不是把 arclength method 的概念罗列一遍，而是跟着两篇文章的思路，把算法为什么需要、公式为什么长这样、最后怎么落到程序里串成一条完整链条。

主要参考两篇文章：

```text
1. E. Ikeno and A. Ushida, The Arc-Length Method for the Computation of Characteristic Curves, 1976.
2. K. Yamamura and K. Adachi, A Modified Predictor-Corrector Method for Tracing Solution Curves, 2016.
```

先给一句总览：

```text
1976 arclength 论文：
    解释为什么要用弧长参数，以及怎样从 Jacobian 得到曲线切向量。

2016 predictor-corrector 论文：
    解释实际追踪曲线时，怎样预测下一点、怎样校正回曲线、怎样避免跳错分支。
```

所以它们最好一起看：

$$
\boxed{
\text{arclength 给出“沿哪个方向走”，predictor-corrector 给出“每一步怎么走稳”。}
}
$$

## 1. 作者一开始要解决什么问题

1976 年论文讨论的是 characteristic curve，也就是电路中的特性曲线。比如：

```text
非线性动态网络的频率响应曲线
非线性电阻网络的 driving-point characteristic curve
非线性电阻网络的 transfer characteristic curve
```

这些问题最后都可以写成一组非线性代数方程：

$$
\begin{cases}
G_1(x_1,x_2,\ldots,x_n,p)=0,\\
G_2(x_1,x_2,\ldots,x_n,p)=0,\\
\qquad\vdots\\
G_n(x_1,x_2,\ldots,x_n,p)=0.
\end{cases}
$$

简单写成：

$$
G(x,p)=0.
$$

这里有 \(n\) 个方程，但未知量有 \(n+1\) 个：

$$
x_1,x_2,\ldots,x_n,p.
$$

所以它通常不是一个孤立解，而是一条曲线。

为了少写符号，把所有未知量合在一起：

$$
z=
\begin{bmatrix}
x_1\\
\vdots\\
x_n\\
p
\end{bmatrix}
\in\mathbb R^{n+1}.
$$

于是方程写成：

$$
G(z)=0,\qquad G:\mathbb R^{n+1}\to\mathbb R^n.
$$

为免与电路原问题混淆，本文统一约定：原始 DC 残差记为
\(F(x)\)；一般的延拓方程记为 \(G(x,p)=0\)；用于本项目的
homotopy 方程则专门记为 \(H(x,t)=0\)。令 \(z=(x,t)\) 时，后者是
\(G(z)=H(x,t)\)。因此下文的 \(G\) 都不是原始电路残差 \(F\)。

这句话很关键：

```text
n 个方程约束 n+1 个变量，所以正则情况下，解集是一条一维曲线。
```

arclength 要解决的不是“求某一个点”，而是：

```text
已知曲线上的一个点，怎样连续地把整条曲线追踪出来？
```

## 2. 为什么普通参数扫描会失败

最自然的想法是把 \(p\) 当成外部参数。

也就是固定 \(p\)，然后求：

$$
G(x,p)=0.
$$

例如：

```text
p 是输入电压 E：
    固定 E，求电路工作点 x。

p 是频率 omega：
    固定 omega，求频率响应 x。

p 是 homotopy 参数 lambda：
    固定 lambda，求 H(x,lambda)=0。
```

如果曲线对 \(p\) 是单值的，这样没问题。

但非线性电路里经常出现折返曲线。这里我们关心的是：

```text
固定某个 p=p0 时，可能有多个 x 满足 G(x,p0)=0。
```


竖线 \(p=p_0\) 和曲线可能交到多个点，这表示“同一个 \(p\) 对应多个 \(x\)”。

也就是说，曲线本身没有断，但用 \(p\) 当横轴、把 \(x\) 看成 \(p\) 的单值函数就不好用了。

在折返点附近，沿曲线走时 \(p\) 可能暂时不变：

$$
\frac{dp}{dl}=0.
$$

这里 \(l\) 表示沿曲线走的距离。这个式子的直觉是：

```text
人还在曲线上往前走，但横坐标 p 此刻没有变化。
```

如果还强行固定 \(p\) 来求 \(x\)，就会遇到麻烦。因为固定 \(p\) 的 Newton 要用：

$$
\frac{\partial G}{\partial x}.
$$

在折返点，\(\partial G/\partial x\) 往往会奇异，于是普通参数扫描卡住。

注意这里不是曲线坏了，而是参数选坏了：

```text
曲线仍然连续；
用 p 描述曲线的方式坏了。
```

这就是 arclength method 出场的原因。

## 3. 作者的第一步：不要只让 p 变化，而是让所有变量一起沿曲线变化

1976 年论文的核心动作是：

```text
不要把 p 当唯一自变量。
把 x1,...,xn,p 全都看成弧长 l 的函数。
```

论文写成：

$$
x_1=x_1(l),\quad x_2=x_2(l),\quad \ldots,\quad x_n=x_n(l),
\quad x_{n+1}=p(l).
$$

为了符号统一，我们写成：

$$
z=z(l).
$$

其中：

```text
l 是从初始点开始沿曲线量出来的弧长。
z(l) 是曲线上距离初始点为 l 的那个点。
```

这里的 \(l\) 不是物理时间，也不是 homotopy 参数。它只是曲线上的“里程表”。

```text
transient 的 t：
    物理时间。

homotopy 的 t 或 lambda：
    从辅助问题走向目标问题的参数。

arclength 的 l 或 s：
    沿解曲线走了多远。
```

因为 \(l\) 是弧长，所以切向量长度必须为 1：

$$
\left(\frac{dx_1}{dl}\right)^2
+\left(\frac{dx_2}{dl}\right)^2
+\cdots
+\left(\frac{dx_n}{dl}\right)^2
+\left(\frac{dp}{dl}\right)^2
=1.
$$

写成向量就是：

$$
\left\|\frac{dz}{dl}\right\|=1.
$$

这一步的意思很简单：

```text
用 l 当参数时，每走 dl，变量 z 在空间里也正好走 dl。
```

## 4. 从隐函数定理看解曲线和切向量

在进入切向量方程之前，先把背后的数学定理说清楚。

把 \(G(z)=0\) 的解集看成一条曲线，并不是凭感觉来的，而是隐函数存在定理，也就是通常说的隐函数定理，在这里的直接结果。

如果在某个解点 \(z_0\) 有：

$$
G(z_0)=0,
\qquad
\operatorname{rank} G'(z_0)=n,
$$

那么 \(n\) 个方程在 \(z_0\) 附近提供了 \(n\) 个独立约束。因为变量 \(z\in\mathbb R^{n+1}\)，所以解集局部维数是：

$$
(n+1)-n=1.
$$

也就是说，隐函数定理保证：

```text
在正则解点附近，G(z)=0 的解集局部确实是一条光滑曲线。
```

从隐函数的角度看，这等价于说：在 \(z_0\) 附近，可以选一个局部参数 \(s\)，把所有解写成：

$$
z=\Phi(s).
$$

因为这些点都是解，所以：

$$
G(\Phi(s))=0.
$$

对 \(s\) 求导，就得到：

$$
G'(\Phi(s))\Phi'(s)=0.
$$

这里的 \(\Phi'(s)\) 就是解曲线的切向量。因此，切向量必然落在 \(G'(z)\) 的零空间里。

换句话说，下一节要推的

$$
G'(z)v=0
$$

就是隐函数定理给出的这条光滑解曲线的切线方程。它不是在说整个映射 \(G\) 的图像切线，而是在说方程 \(G(z)=0\) 的解曲线在当前解点处的切线。

## 5. 作者的第二步：沿着曲线求导，得到切向量方程

因为 \(z(l)\) 一直在解曲线上，所以对任意 \(l\)，都有：

$$
G(z(l))=0.
$$

这里的“曲线切向量”要先说清楚。

它不是说 \(G\) 这个映射图像本身的切线。这里讨论的是方程

$$
G(z)=0
$$

的解集。也就是说，所有满足 \(G(z)=0\) 的点在 \(z\)-空间里组成一条解曲线，\(v\) 是这条解曲线在当前解点 \(z\) 处的切线方向。

因此前提是当前点必须已经在解集上：

$$
G(z)=0.
$$

如果某个点不满足 \(G(z)=0\)，那么在那个点解 \(G'(z)v=0\)，得到的方向最多只能解释成过该点的等值集 \(G(z)=G(z_0)\) 的一阶不变方向，不是方程 \(G(z)=0\) 的解曲线切线。

现在对 \(l\) 求导。

先写展开形式：

$$
\frac{\partial G_i}{\partial x_1}\frac{dx_1}{dl}
+\frac{\partial G_i}{\partial x_2}\frac{dx_2}{dl}
+\cdots
+\frac{\partial G_i}{\partial x_n}\frac{dx_n}{dl}
+\frac{\partial G_i}{\partial p}\frac{dp}{dl}
=0,
$$

其中：

$$
i=1,2,\ldots,n.
$$

这就是论文中的式子 (4)。

把它写成矩阵形式：

$$
G'(z)\frac{dz}{dl}=0.
$$

令：

$$
v=\frac{dz}{dl}.
$$

那么：

$$
G'(z)v=0.
$$

这里要注意矩阵大小：

$$
G'(z)\in\mathbb R^{n\times(n+1)},\qquad
v\in\mathbb R^{n+1}.
$$

所以 \(G'(z)v=0\) 是 \(n\) 个方程，但 \(v\) 有 \(n+1\) 个分量。正则情况下，它的零空间是一维的。

因此切向量由两件事决定：

$$
G'(z)v=0,
\qquad
\|v\|=1.
$$

第一条说：

```text
v 必须沿着解曲线走，不能离开 G(z)=0。
```

第二条说：

```text
v 的长度规定为 1，因为 l 是弧长。
```

到这里，arclength 的数学核心已经出来了：

$$
\boxed{
\text{在每个点求 } G'(z)\text{ 的单位零空间向量，这就是曲线切向量。}
}
$$

## 6. 1976 论文里的 \(D_i\) 到底是什么

论文没有直接说“求零空间向量”，而是用行列式写出了切向量。

原因很简单：这篇文章是 1976 年的 letter，作者用了一种很显式的线性代数公式。

设：

$$
J(z)=G'(z)
=
\begin{bmatrix}
\frac{\partial G_1}{\partial z_1}
&\frac{\partial G_1}{\partial z_2}
&\cdots
&\frac{\partial G_1}{\partial z_{n+1}}\\
\vdots&\vdots&&\vdots\\
\frac{\partial G_n}{\partial z_1}
&\frac{\partial G_n}{\partial z_2}
&\cdots
&\frac{\partial G_n}{\partial z_{n+1}}
\end{bmatrix}.
$$

这是一个 \(n\times(n+1)\) 矩阵。

现在对每一列做一件事：

```text
删掉第 i 列，得到一个 n×n 矩阵；
取它的行列式；
再乘上一个正负号。
```

得到：

$$
D_i=(-1)^{i+1}\det J_{-i},
\qquad i=1,\ldots,n+1.
$$

这里 \(J_{-i}\) 表示从 \(J\) 里删掉第 \(i\) 列后得到的矩阵。

这些 \(D_i\) 合起来形成一个向量：

$$
D=
\begin{bmatrix}
D_1\\
D_2\\
\vdots\\
D_{n+1}
\end{bmatrix}.
$$

这个向量有一个关键性质：

$$
J(z)D=0.
$$

也就是说，\(D\) 正好是 \(J(z)\) 的零空间方向。

所以论文中的公式：

$$
\frac{dz_i}{dl}
=
\pm
\frac{D_i}
{\sqrt{D_1^2+D_2^2+\cdots+D_{n+1}^2}},
\qquad i=1,\ldots,n+1
$$

其实就是：

$$
v=\pm\frac{D}{\|D\|}.
$$

换句话说：

```text
论文里的 D_i 不是新的物理量；
它只是用余子式显式构造出来的切向量分量。
```

这也是为什么看起来符号很多，但思想不复杂。

## 7. 为什么 \(D_i\) 构成零空间向量

这部分可以从一个低维例子理解。

如果 \(n=2\)，那么：

$$
J=
\begin{bmatrix}
a&b&c\\
d&e&f
\end{bmatrix}.
$$

这是 \(2\times3\) 矩阵，零空间通常是一维。

删列行列式给出：

$$
D_1=
\det
\begin{bmatrix}
b&c\\
e&f
\end{bmatrix}
=bf-ce,
$$

$$
D_2=
-
\det
\begin{bmatrix}
a&c\\
d&f
\end{bmatrix}
=cd-af,
$$

$$
D_3=
\det
\begin{bmatrix}
a&b\\
d&e
\end{bmatrix}
=ae-bd.
$$

于是：

$$
D=
\begin{bmatrix}
bf-ce\\
cd-af\\
ae-bd
\end{bmatrix}.
$$

这其实就是三维里两行向量的叉乘方向。它同时垂直于：

$$
[a,b,c],
\qquad
[d,e,f].
$$

所以：

$$
JD=0.
$$

高维里的 \(D_i\) 公式就是这个思想的推广：

```text
n 个方程的梯度张成一个 n 维约束方向；
切向量要同时垂直于这 n 个约束方向；
余子式公式正好构造出这个共同垂直方向。
```

现代实现里一般不会真的每一步算 \(n+1\) 个行列式。通常会用线性方程、QR、SVD 或增广系统求切向量。但理解论文时，把 \(D_i\) 看成“显式零空间公式”就够了。

## 8. 正则条件：什么时候这个方法能走

论文假设：

$$
\operatorname{rank} G'(z)=n.
$$

这表示 \(G'(z)\) 这个 \(n\times(n+1)\) Jacobian 是满行秩。

这个条件的作用是：

```text
1. 零空间是一维，所以切向量方向明确。
2. 至少有一个 D_i 非零，所以 D 不会是零向量。
3. 解集局部确实像一条光滑曲线。
```

如果秩降了，比如：

```text
分岔点
尖点
多条曲线交叉点
真正奇异点
```

那么普通 arclength 也可能处理不了，需要更专门的 bifurcation tracking 或奇异点处理。

所以要区分两类困难：

```text
折返点：
    固定 p 的 Jacobian 可能奇异，但完整 G'(z) 仍然满行秩。
    arclength 通常能通过。

真正奇异点：
    完整 G'(z) 本身也降秩。
    普通 arclength 可能失败。
```

## 9. 为什么 arclength 可以通过折返点

这正是 1976 论文里最重要的观察。

把 \(z\) 的最后一个分量看成原来的参数：

$$
z_{n+1}=p.
$$

于是：

$$
\frac{dp}{dl}=\frac{dz_{n+1}}{dl}.
$$

根据论文的切向量公式：

$$
\frac{dp}{dl}
=
\pm
\frac{D_{n+1}}
{\sqrt{D_1^2+\cdots+D_{n+1}^2}}.
$$

而 \(D_{n+1}\) 是删掉最后一列后的行列式。删掉最后一列，也就是留下：

$$
\frac{\partial G}{\partial x}.
$$

因此：

$$
D_{n+1}
=
\pm
\det\frac{\partial G}{\partial x}.
$$

所以如果在某个点：

$$
\frac{dp}{dl}=0,
$$

那么：

$$
D_{n+1}=0,
$$

也就是：

$$
\det\frac{\partial G}{\partial x}=0.
$$

这说明固定 \(p\) 的 Newton Jacobian 奇异。

但 arclength 用的是完整 Jacobian：

$$
G'(z)
=
\begin{bmatrix}
\frac{\partial G}{\partial x}
&
\frac{\partial G}{\partial p}
\end{bmatrix}.
$$

只要完整的 \(G'(z)\) 仍然满行秩，就还有某个 \(D_i\neq0\)，切向量仍然存在。

这就是关键逻辑：

```text
固定 p 方法失败：
    因为 ∂G/∂x 奇异。

arclength 还能继续：
    因为它不只看 ∂G/∂x，而是看完整的 [∂G/∂x, ∂G/∂p]。
```

所以折返点并不是 arclength 的敌人。它的真正敌人是完整 Jacobian 降秩。

## 10. 到这里为止，1976 论文做了什么

1976 论文的算法可以概括为：

```text
已知曲线上的初始点 z0
    ↓
计算 G'(z0)
    ↓
用余子式 D_i 构造单位切向量 dz/dl
    ↓
把 dz/dl 当成常微分方程
    ↓
用 Runge-Kutta 之类的数值积分方法沿曲线走
    ↓
重复
```

也就是说，它把解曲线追踪问题变成了一个 ODE 积分问题：

$$
\frac{dz}{dl}=v(z).
$$

其中 \(v(z)\) 是由 \(G'(z)\) 的零空间决定的单位切向量。

这种思路很干净，但工程上有两个问题：

```text
1. 数值积分得到的新点可能不严格满足 G(z)=0。
2. 曲线弯曲、靠近其他分支、形成回环时，单靠切线前进可能不够稳。
```

所以现代 continuation 更常用 predictor-corrector。

## 11. Predictor-Corrector：为什么还需要校正

2016 年 predictor-corrector 论文考虑同样形式的问题：

$$
G(z)=0,\qquad G:\mathbb R^{n+1}\to\mathbb R^n.
$$

注意它把变量整体叫 \(x\)。为了和前文一致，本笔记仍用 \(z\) 表示曲线变量。

假设当前已经有曲线上的点：

$$
z_k.
$$

并且已经知道当前点的单位切向量：

$$
v_k.
$$

最自然的下一步是沿切线走一小步：

$$
y_k=z_k+\delta_k v_k.
$$

这里：

```text
z_k：当前真实曲线点。
v_k：当前切向量。
delta_k：步长。
y_k：预测点。
```

这一步叫 predictor。

但是 \(y_k\) 通常不在真实曲线上。因为真实曲线是弯的，而 predictor 走的是切线。

所以还要 corrector，把 \(y_k\) 拉回曲线。

## 12. Corrector 为什么要加一个超平面方程

如果只解：

$$
G(z)=0,
$$

未知量有 \(n+1\) 个，方程只有 \(n\) 个，还是一条曲线，不能确定唯一的新点。

因此 corrector 必须再加一个条件，把曲线和某个截面相交，得到一个点。

2016 论文选择的截面是：

```text
过预测点 y_k，并且垂直于当前切向量 v_k 的超平面。
```

数学上写成：

$$
H_k=\{z\in\mathbb R^{n+1}:v_k^T(z-y_k)=0\}.
$$

这句话的意思是：

```text
z-y_k 必须垂直于 v_k。
```

所以 \(z\) 被限制在一个横截面上。

于是 corrector 要解：

$$
\begin{cases}
G(z)=0,\\
v_k^T(z-y_k)=0.
\end{cases}
$$

现在方程数是 \(n+1\)，未知量也是 \(n+1\)，可以用 Newton 求解。

这就是 pseudo-arclength continuation 的核心校正方程。

## 13. Corrector 的 Newton 形式

定义增广方程：

$$
\mathcal C_k(z)=
\begin{bmatrix}
G(z)\\
v_k^T(z-y_k)
\end{bmatrix}
=0.
$$

它的 Jacobian 是：

$$
\mathcal C_k'(z)=
\begin{bmatrix}
G'(z)\\
v_k^T
\end{bmatrix}.
$$

Newton 迭代为：

$$
z^{(m+1)}
=
z^{(m)}
-
\begin{bmatrix}
G'(z^{(m)})\\
v_k^T
\end{bmatrix}^{-1}
\begin{bmatrix}
G(z^{(m)})\\
v_k^T(z^{(m)}-y_k)
\end{bmatrix}.
$$

程序里通常不显式求逆，而是解 Newton 修正量：

$$
\Delta z^{(m)}=z^{(m+1)}-z^{(m)}.
$$

于是上式等价于线性系统：

$$
\begin{bmatrix}
G'(z^{(m)})\\
v_k^T
\end{bmatrix}
\Delta z^{(m)}
=
-
\begin{bmatrix}
G(z^{(m)})\\
v_k^T(z^{(m)}-y_k)
\end{bmatrix}.
$$

也就是代码里的形式：

```text
rhs[0:n] = -G(z)
rhs[n]   = -v_k^T * (z - y_k)

solve [G'(z); v_k^T] * update = rhs

z = z + update
```

这里最后一行的负号只是增广 Newton 公式 \(\mathcal C_k'(z)\Delta z=-\mathcal C_k(z)\) 的负残差。超平面方程本身是：

$$
g(z)=v_k^T(z-y_k)=0,
$$

所以最后一行 RHS 是：

$$
-g(z)=-v_k^T(z-y_k).
$$

初始点通常取：

$$
z^{(0)}=y_k.
$$

因为 \(y_k\) 本来就在超平面上：

$$
v_k^T(y_k-y_k)=0.
$$

而且 2016 论文指出，如果从 \(y_k\) 开始，Newton 迭代中所有点都会保持在这个超平面上。直觉上说：

```text
corrector 不是沿曲线乱找；
它是在这个固定横截面里找曲线交点。
```

最后得到：

$$
z_{k+1}.
$$

然后重新计算新的切向量：

$$
v_{k+1}.
$$

算法继续往前走。

## 14. 为什么切向量有正负号问题

无论是 1976 论文的公式：

$$
v=\pm\frac{D}{\|D\|},
$$

还是现代线性代数求零空间，都会得到两个方向：

$$
v,\qquad -v.
$$

它们都是同一条曲线的切向量。

但追踪算法必须知道“往前”是哪边。

最简单的方向选择是：

$$
v_{k-1}^Tv_k>0.
$$

如果：

$$
v_{k-1}^Tv_k<0,
$$

就把：

$$
v_k\leftarrow -v_k.
$$

意思是：

```text
新的切向量要和上一段方向大致一致。
```

如果用于 homotopy，第一步通常希望：

$$
\frac{dt}{dl}>0,
$$

也就是从 \(t=0\) 朝 \(t=1\) 走。

### 14.1 程序里怎样求切向量

如果直接写：

$$
G'(z_k)v=0,\qquad \|v\|=1,
$$

它不是一个普通线性方程，因为归一化条件是非线性的。

2016 论文采用的办法是先用上一点的切向量 \(v_{k-1}\) 固定方向尺度：

$$
\begin{cases}
G'(z_k)v=0,\\
v_{k-1}^Tv=1.
\end{cases}
$$

写成矩阵：

$$
\begin{bmatrix}
G'(z_k)\\
v_{k-1}^T
\end{bmatrix}
v
=
\begin{bmatrix}
0\\
1
\end{bmatrix}.
$$

解出 \(v\) 以后，再归一化：

$$
v_k=\frac{v}{\|v\|}.
$$

这一步的意思是：

```text
第一行让 v 是切向量；
第二行让 v 和上一方向一致，并排除 v=0；
最后再把长度调成 1。
```

所以 1976 论文的余子式公式和 2016 论文的增广线性方程，本质上都在做同一件事：

```text
求 G'(z_k) 的一维零空间方向。
```

## 15. 2016 论文为什么还要做方向检查

普通 predictor-corrector 有一个风险：

```text
corrector 可能没有回到“下一点”，而是跳到了别的地方。
```

2016 论文列出的失败情况包括：

```text
1. 跳到另一条解曲线。
2. 跳到同一条曲线已经走过的部分。
3. 跳到同一条曲线以后才该走到的部分。
4. 跳进一个 loop，然后在里面循环。
```

如果步长足够小，这些问题会减少。但问题是：

```text
我们通常不知道步长到底要多小才安全。
```

所以 2016 论文提出了一个便宜的检查。

定义：

$$
D(z,u)=
\begin{bmatrix}
G'(z)\\
u^T
\end{bmatrix}.
$$

这里 \(D(z,u)\) 是一个 \((n+1)\times(n+1)\) 矩阵。注意它和前面 1976 论文里的余子式 \(D_i\) 不是同一个符号；这里只是 2016 论文给这个增广矩阵起的名字。

它的作用是判断曲线穿过超平面时的方向。

论文证明了一个关系：

$$
u^Tv=
\frac{\det D(z,u)}
{\det D(z,v)},
$$

其中 \(v\) 是曲线在 \(z\) 点的单位切向量。

这个关系可以直接从线性代数看出来。

为了简化记号，令：

$$
A=G'(z)\in\mathbb R^{n\times(n+1)}.
$$

正则条件下：

$$
\operatorname{rank}A=n,
$$

所以 \(A\) 的零空间是一维的。设单位切向量为 \(v\)，则：

$$
Av=0,\qquad \|v\|=1.
$$

这说明 \(A\) 的每一行都和 \(v\) 垂直。又因为 \(A\) 有 \(n\) 个线性无关的行，而 \(v^\perp\subset\mathbb R^{n+1}\) 的维数也是 \(n\)，所以：

$$
\operatorname{Row}(A)=v^\perp.
$$

现在把

$$
L(u)=\det
\begin{bmatrix}
A\\
u^T
\end{bmatrix}
$$

看成关于最后一行 \(u^T\) 的函数。行列式对任意一行都是线性的，所以 \(L(u)\) 对 \(u\) 是线性的。

如果 \(u\in v^\perp\)，那么 \(u\in\operatorname{Row}(A)\)，最后一行 \(u^T\) 就是前面 \(n\) 行的线性组合，因此：

$$
L(u)=0.
$$

任意向量 \(u\) 都可以分解成沿 \(v\) 的部分和垂直于 \(v\) 的部分：

$$
u=(u^Tv)v+w,\qquad w\perp v.
$$

因为 \(w\perp v\)，所以 \(w\in v^\perp=\operatorname{Row}(A)\)，于是：

$$
L(w)=0.
$$

再用 \(L\) 的线性性：

$$
L(u)
=L((u^Tv)v+w)
=(u^Tv)L(v)+L(w)
=(u^Tv)L(v).
$$

也就是：

$$
\det D(z,u)
=
(u^Tv)\det D(z,v).
$$

整理后得到：

$$
u^Tv=
\frac{\det D(z,u)}
{\det D(z,v)}.
$$

直观地说，前 \(n\) 行 \(G'(z)\) 已经张成了所有垂直于切向量 \(v\) 的方向。最后一行 \(u^T\) 真正能让行列式产生非零体积的，只有 \(u\) 沿 \(v\) 的分量。因此这个行列式的符号可以反映 \(u\) 和真实切向量 \(v\) 的相对方向。

这个式子的作用可以简单理解成：

```text
det D(z,u) 的符号，可以反映向量 u 和真实切向量 v 的相对方向。
```

在 corrector 中，超平面用的是上一点的方向 \(v_k\)。如果校正得到的新点 \(z_{k+1}\) 处，曲线是从反方向穿过这个超平面，那就很可能说明跳错了。



在这一步检查中取：

$$
z=z_{k+1},\qquad u=v_k.
$$

也就是：

$$
D(z_{k+1},v_k)
=
\begin{bmatrix}
G'(z_{k+1})\\
v_k^T
\end{bmatrix}.
$$

注意，公式

$$
u^Tv=
\frac{\det D(z,u)}
{\det D(z,v)}
$$

里的 \(v\) 是“在同一个点 \(z\) 处的真实切向量”。因此当 \(z=z_{k+1}\) 时，这个 \(v\) 对应的就是新点处的切向量：

$$
v=v_{k+1}.
$$

所以在 corrector 的方向检查里，\(\det D(z_{k+1},v_k)\) 实际上是在间接判断：

$$
v_k^Tv_{k+1}
$$

的符号。也就是说，它检查的是：

```text
新点 z_{k+1} 处的真实切向量 v_{k+1}
是否还和预测时用的方向 v_k 保持一致。
```

因此可以检查：

$$
\operatorname{sgn}\det D(z_{k+1},v_k).
$$

但这里必须说清楚：真正要判断的是

$$
v_k^Tv_{k+1}
=
\frac{\det D(z_{k+1},v_k)}
{\det D(z_{k+1},v_{k+1})}
$$

的符号。分子是 corrector 候选点 \(z_{k+1}\) 处，用旧方向 \(v_k\) 作为最后一行得到的行列式；分母是同一个点 \(z_{k+1}\) 处，用新点真实切向量 \(v_{k+1}\) 作为最后一行得到的行列式。

如果显式求 \(v_{k+1}\)，当然可以直接看这个比值。但 section 15 的目的正是不额外求 \(v_{k+1}\)，所以分母不直接计算。用的是下面这个事实：

```text
沿同一条正则曲线连续选取切向量 v(z) 时，
sign det D(z, v(z)) 不会改变。
```

原因是 \(D(z,v(z))=[G'(z);v(z)^T]\) 在正则点非奇异，所以 determinant 不会经过 0；连续函数不经过 0，就不会变号。

这个非奇异性也可以直接看出来。令 \(A=G'(z)\)。正则点有 \(\operatorname{rank}A=n\)，而 \(A\in\mathbb R^{n\times(n+1)}\)，所以 \(\ker A\) 是一维的，并由单位切向量 \(v\) 张成。若：

$$
\begin{bmatrix}
A\\
v^T
\end{bmatrix}w=0,
$$

则 \(Aw=0\)，所以 \(w=cv\)。同时 \(v^Tw=0\)，于是：

$$
v^T(cv)=c\|v\|^2=c=0.
$$

因此 \(w=0\)，矩阵只有零核，所以 \(D(z,v)\) 非奇异。

因此算法先在初始点建立参考符号：

$$
s_0=\operatorname{sgn}\det D(z_0,v_0).
$$

这个 \(s_0\) 代表后续所有

$$
\operatorname{sgn}\det D(z_{k+1},v_{k+1})
$$

的符号。每次 corrector 得到候选点后，只需要计算：

$$
s_{\mathrm{cand}}
=
\operatorname{sgn}\det D(z_{k+1},v_k).
$$

如果：

$$
s_{\mathrm{cand}}=s_0,
$$

则分子和分母同号，说明：

$$
v_k^Tv_{k+1}>0,
$$

新点处的真实切向量仍然和旧方向一致。

如果：

$$
s_{\mathrm{cand}}\ne s_0,
$$

则：

$$
v_k^Tv_{k+1}<0,
$$

说明曲线很可能从反方向穿过超平面，或者 corrector 跳到了不该接受的交点。此时丢弃这个点，减小步长，重新 predictor-corrector。

这个检查便宜的原因是：

```text
Newton corrector 本来就要分解矩阵 [G'(z); v_k^T]。
这个矩阵正是 D(z,v_k)。
所以可以顺手从 LU 分解的对角元符号估计 determinant 符号。
```

### 15.1 当前实现：用 KLU 的分解结果取得 determinant 符号

令 corrector 当前 Newton 步实际分解的增广矩阵为 \(A_{\mathrm{aug}}\)。
本项目用的是 KLU；它并不是每一轮重新做完整的行、列 pivot。它的实际流程是：

```text
symbolic 阶段（只看 CSC pattern，拓扑不变时复用）：
    BTF 分块 + AMD/COLAMD fill-reducing ordering
    得到预先确定的列置换 Q。

numeric 阶段（每次 A_aug 的数值变化时重新做）：
    对每个对角块做 Gilbert-Peierls left-looking sparse LU；
    每处理一列，只在该列候选元素中做 threshold partial pivoting；
    因而只产生数值相关的行 pivot，记录为 Pnum。
```

也就是说，KLU 没有 numeric \(Q_{\mathrm{pivot}}\)。列顺序已经由 symbolic 阶段的 \(Q\) 固定；numeric 阶段只为了找到数值上合适的主元而换行。

#### 15.1.1 determinant 与置换的符号

后面只用到一个 determinant 性质：

$$
\det(BA)=\det(B)\det(A).
$$

因此左乘行置换矩阵 \(P\) 时：

$$
\det(PA)=\det(P)\det(A).
$$

左乘会重排 \(A\) 的行；右乘列置换矩阵 \(Q\) 会重排 \(A\) 的列。交换任意两行或两列都会让 determinant 翻号，所以一个置换若等价于奇数次交换，其 determinant 为 \(-1\)；若等价于偶数次交换，则为 \(+1\)。

也就是说：

$$
\det(P),\det(Q)\in\{+1,-1\},
\qquad
\det(P)=(-1)^{\text{置换所需交换次数}}.
$$

程序不需要真的构造置换矩阵。置换向量可以分解为 cycle；长度为 \(m\) 的 cycle 等价于 \(m-1\) 次交换，因此从所有 cycle 的长度奇偶性就能直接得到 `Pnum` 或 `Q` 的 determinant 符号。

先暂时不管 KLU 的 BTF 和缩放。若把“symbolic 的行预排序”和“numeric 阶段的行 pivot”分开记，普通 LU 的关系就是：

$$
P_{\mathrm{pivot}}P_{\mathrm{sym}}A_{\mathrm{aug}}Q=LU.
$$

两边取 determinant：

$$
\det(P_{\mathrm{pivot}})
\det(P_{\mathrm{sym}})
\det(A_{\mathrm{aug}})
\det(Q)
=
\det(L)\det(U).
$$

移项后正是：

$$
\det(A_{\mathrm{aug}})
=
\frac{\det(L)\det(U)}
{\det(P_{\mathrm{pivot}})
 \det(P_{\mathrm{sym}})
 \det(Q)}.
$$

标准 LU 的 \(L\) 是单位下三角，故 \(\det(L)=1\)；\(U\) 是上三角，故 \(\det(U)=\prod_iU_{ii}\)。于是：

$$
\boxed{
\det(A_{\mathrm{aug}})
=
\frac{\prod_iU_{ii}}
{\det(P_{\mathrm{pivot}})
 \det(P_{\mathrm{sym}})
 \det(Q)}}.
$$

这才是“从 LU 结果怎样得到原矩阵 determinant”的完整来源。

### 15.2 KLU 接口中实际要取什么

上面的 \(P_{\mathrm{pivot}}\)、\(P_{\mathrm{sym}}\) 是为了说明 determinant 来源而拆开的数学记号；KLU 的接口并不分别给它们。对当前一次 `klu_factor`，实际要取的是：

- `numeric->Pnum`：最终行置换 \(P_{\mathrm{num}}=P_{\mathrm{pivot}}P_{\mathrm{sym}}\)；因此**不要**再取 `symbolic->P`。
- `symbolic->Q`：symbolic 阶段得到的列置换 \(Q\)。
- `numeric->Udiag`：所有对角块的 \(U_{ii}\)。
- `numeric->Rs`：行缩放矩阵 \(D_R\) 的对角元。

KLU 的 API 把 BTF 与各对角块的分解压缩写为：

$$
L_{\mathrm{blk}}U_{\mathrm{blk}}+B_{\mathrm{off}}
=
D_R^{-1}A_{\mathrm{aug}}(P_{\mathrm{num}},Q).
$$

这里 \(B_{\mathrm{off}}\) 是 BTF 的严格上块三角耦合项；它不参与各对角块的 LU 分解，也不影响 determinant。左下角零块来自 BTF 重排，不是 \(D_R^{-1}\) 缩放产生的。

现在只对这条 **KLU 接口关系**取 determinant：

$$
\det(L_{\mathrm{blk}}U_{\mathrm{blk}}+B_{\mathrm{off}})
=
\det(D_R^{-1})
\det(P_{\mathrm{num}})
\det(A_{\mathrm{aug}})
\det(Q).
$$

左边等于 \(\prod_iU_{ii}\)，所以实际用 KLU 结果还原原矩阵 determinant 的式子是：

$$
\boxed{
\det(A_{\mathrm{aug}})
=
\frac{\det(D_R)\prod_iU_{ii}}
{\det(P_{\mathrm{num}})\det(Q)}}.
$$

这正是前面理论式的 KLU 版本：`Pnum` 已经合并了 \(P_{\mathrm{pivot}}\) 与 \(P_{\mathrm{sym}}\)，所以分母不再单独出现那两个量。

本项目 `Rs` 的缩放因子为正，\(\det(D_R)>0\)，只判断符号时可忽略。实际代码只需：先取 `Pnum` 的置换符号，再乘 `Q` 的置换符号，再逐个乘 `Udiag` 的符号；任一 `Udiag[i] == 0` 就返回 0。严格移项时置换项在分母，但置换 determinant 只能是 \(\pm1\)，其倒数等于自身，所以最终的**符号**实现可以写成乘法。

程序里 `permutationSign` 用 cycle 分解计算置换奇偶性：长度为 \(m\) 的一个 cycle 等价于 \(m-1\) 次交换；总交换次数为偶数时符号为 \(+1\)，奇数时为 \(-1\)。若某个 \(U_{ii}=0\)，矩阵奇异，determinant 符号就是 \(0\)。

这部分不是 arclength 的基本理论，但它是工程上让算法更稳的技巧。

## 16. 为什么方向检查通过后，下一步还要重新求切向量



section 15 的方向检查本质上是在判断：

$$
v_k^Tv_{k+1}
$$

的符号。既然它已经判断了新点处的切向量 \(v_{k+1}\) 和旧方向 \(v_k\) 是否一致，那为什么下一轮还要在 section 14.1 里解：

$$
\begin{cases}
G'(z_{k+1})v=0,\\
v_k^Tv=1?
\end{cases}
$$

原因是两步的角色不同。

section 15 是验收：

```text
corrector 得到了一个候选点 z_{k+1}。
在接受它之前，先便宜地检查它有没有跳错。
```

如果检查失败，这个候选点会被丢弃，算法减小步长重新 predictor-corrector。所以验收步骤最好便宜。determinant 符号检查的价值就在这里：它能间接判断方向，但不需要显式求出 \(v_{k+1}\)。

section 14.1 是求解：

```text
z_{k+1} 已经被接受。
现在要真的构造下一步 predictor 要用的切向量。
```

它不仅要知道方向符号，还要得到一个可以继续使用的向量 \(v_{k+1}\)。

从数学上看，如果 section 15 已经确认：

$$
v_k^Tv_{k+1}>0,
$$

那么下一轮 section 14.1 的第二个条件不会和真实方向冲突。

因为 \(G'(z_{k+1})\) 的零空间是一维的，所以满足

$$
G'(z_{k+1})v=0
$$

的向量都可以写成：

$$
v=\alpha v_{k+1}.
$$

代入尺度条件：

$$
v_k^Tv=1
$$

得到：

$$
\alpha=\frac{1}{v_k^Tv_{k+1}}.
$$

如果方向检查已经保证 \(v_k^Tv_{k+1}>0\)，那么 \(\alpha>0\)。也就是说，section 14.1 解出来的 \(v\) 归一化以后，会和真实的 \(v_{k+1}\) 同向。

所以：

```text
section 15 通过后，section 14.1 的方向条件确实已经不会出问题。
但 section 15 通常只做便宜的符号验收，不真的产生下一步要用的切向量。
section 14.1 仍然负责把这个切向量实际求出来。
```

如果某个实现已经在验收阶段显式算出了 \(v_{k+1}\)，并且检查了 \(v_k^Tv_{k+1}>0\)，那么下一轮可以直接复用这个 \(v_{k+1}\)，不必重复求一次。论文里的 determinant 检查强调的是另一种工程取舍：不显式求 \(v_{k+1}\)，而是用 corrector Newton 已经分解过的矩阵顺手做一个低成本方向检查。

## 17. 完整算法链条

把两篇文章合起来，得到实际 continuation 的主流程：

```text
输入：
    曲线上的初始点 z0
    初始方向 v0
    初始步长 delta0

循环：
    1. 在当前点 zk 计算切向量 vk
       解 G'(zk)v=0，并归一化。

    2. 选择方向
       若 vk 和上一方向相反，就令 vk = -vk。

    3. Predictor
       yk = zk + delta_k vk。

    4. Corrector
       解增广系统：
           G(z)=0
           vk^T(z-yk)=0

    5. 方向检查
       判断新交点是不是沿正确方向穿过超平面。

    6. 步长控制
       如果 Newton 不收敛、方向检查失败、校正距离太大：
           减小 delta_k，重做。
       如果 Newton 很快收敛：
           可以适当增大下一步步长。

    7. 接受 zk+1，继续下一步。
```

这条链条对应的思想是：

$$
\boxed{
\text{切向量负责给方向，超平面负责选下一点，Newton 负责拉回曲线。}
}
$$

## 18. 和 Homotopy 的关系

Homotopy 构造的是：

$$
H(x,t)=0.
$$

这里 \(x\) 是原问题变量，\(t\) 是 homotopy 参数。

把它看成 arclength continuation 的形式：

$$
z=
\begin{bmatrix}
x\\
t
\end{bmatrix},
\qquad
G(z)=H(x,t).
$$

于是：

$$
H(x,t)=0
$$

就是 \((x,t)\) 空间里的一条解曲线。

arclength 不关心 \(t\) 是否单调，它只沿着曲线走。因此即使 homotopy 路径发生折返，也可以继续追踪。

关系可以写成：

```text
Homotopy：
    构造一条从简单问题到目标问题的曲线。

Arclength：
    不把 t 当固定参数，而是把 (x,t) 一起作为曲线变量。

Predictor：
    沿当前切线预测下一点。

Corrector：
    解 H(x,t)=0 加一个超平面约束，把预测点拉回曲线。
```

所以实际 homotopy solver 常常是：

$$
\boxed{
\text{构造 }H(x,t)
\rightarrow
\text{用 arclength 参数化}
\rightarrow
\text{用 predictor-corrector 追踪}
\rightarrow
\text{到达 }t=1
}
$$

## 19. 实现时真正要记住的三个方程

如果先不管余子式公式，现代实现里最重要的是这三个式子。

第一，切向量方程：

$$
G'(z_k)v_k=0,
\qquad
\|v_k\|=1.
$$

第二，预测点：

$$
y_k=z_k+\delta_k v_k.
$$

第三，校正方程：

$$
\begin{cases}
G(z)=0,\\
v_k^T(z-y_k)=0.
\end{cases}
$$

如果用于 homotopy，只要替换：

$$
G(z)=H(x,t),
\qquad
z=(x,t).
$$

## 20. 当前实现先停在 pseudo-corrector

这里要区分两件事：

```text
论文和当前代码已经实现的：
    predictor + pseudo-corrector

之后还要补充的：
    正式 ODE / path integration 写法
```

也就是说，目前代码不是直接把整条曲线当成 ODE 来积分，而是每一步先沿切线做 predictor，再用

$$
\begin{cases}
G(z)=0,\\
v_k^T(z-y_k)=0
\end{cases}
$$

这个 pseudo-arclength corrector 把点拉回曲线。

正式的 ODE/path integration 版本会在之后复习数值微分方程时再单独补。
