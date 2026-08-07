# ODE 初值问题与积分方法学习笔记

参考：

- Richard L. Burden, *Numerical Analysis*, Chapter 3.1, 4.1-4.4, 5.1-5.4, 5.9
- Farid N. Najm, *Circuit Simulation*, Chapter 5.2 ODE Solution Techniques

说明：这份笔记的主线不是把 Burden 的章节逐节摘下来，而是把后面 transient 会用到的内容理成一条线：

```text
Lagrange 插值
  -> 数值微分
  -> 数值积分
  -> ODE 初值问题
  -> 常见 ODE 步进方法
```

核心目标是理解：

```text
为什么 forward / backward / trapezoidal / midpoint / RK 这些公式会长成这样；
它们和拉格朗日插值、泰勒展开、误差项之间是什么关系；
为什么 SPICE transient 最后更偏向隐式离散化，而不是通用显式 ODE 方法。
```

## 1. Lagrange 插值和误差项

Burden Chapter 4 的数值微分和数值积分都依赖同一个动作：

```text
先用一个多项式近似 f(x)，
再对这个多项式求导或积分。
```

Lagrange 插值的价值就在这里：它给了一个很直接的多项式构造方式。

### 1.1 Lagrange 插值多项式

假设知道 \(n+1\) 个点：

$$
(x_0,f(x_0)),\quad (x_1,f(x_1)),\quad \dots,\quad (x_n,f(x_n))
$$

并且节点互不相同：

$$
x_i\ne x_j,\quad i\ne j
$$

目标是构造一个次数不超过 \(n\) 的多项式 \(P_n(x)\)，使得：

$$
P_n(x_i)=f(x_i),\quad i=0,1,\dots,n
$$

先定义 Lagrange 基函数：

$$
L_i(x)
=
\prod_{\substack{j=0\\j\ne i}}^n
\frac{x-x_j}{x_i-x_j}
$$

它的关键性质是：

$$
L_i(x_j)=
\begin{cases}
1, & j=i\\
0, & j\ne i
\end{cases}
$$

于是插值多项式为：

$$
P_n(x)=\sum_{i=0}^n f(x_i)L_i(x)
$$

把 \(x=x_j\) 代入：

$$
P_n(x_j)
=
\sum_{i=0}^n f(x_i)L_i(x_j)
=
f(x_j)
$$

直觉上：

```text
每个 Li(x) 是一个“只在 xi 处负责”的权重函数；
Pn(x) 是所有函数值 f(xi) 按这些权重加起来。
```

### 1.2 插值误差公式

如果 \(f\in C^{n+1}[a,b]\)，则：

$$
f(x)-P_n(x)
=
\frac{f^{(n+1)}(\xi(x))}{(n+1)!}
\prod_{i=0}^n (x-x_i)
$$

其中 \(\xi(x)\) 位于这些节点和 \(x\) 形成的区间内。

这个公式的直觉是：

```text
误差 f(x)-Pn(x) 在所有插值节点上都必须为 0；
所以误差一定带着 (x-x0)(x-x1)...(x-xn) 这个因子；
剩下的比例系数由 f 的 n+1 阶导数控制。
```

Burden Chapter 3.1 的证明大致如下。

如果 \(x\) 本身就是某个节点 \(x_k\)，那么误差为 0，公式两边都成立。

如果 \(x\) 不是任何一个节点，构造辅助函数：

$$
g(t)
=
f(t)-P_n(t)
-
\left[f(x)-P_n(x)\right]
\prod_{i=0}^n
\frac{t-x_i}{x-x_i}
$$

当 \(t=x_k\) 时：

$$
f(x_k)-P_n(x_k)=0
$$

并且乘积项里有 \(x_k-x_k=0\)，所以：

$$
g(x_k)=0,\quad k=0,1,\dots,n
$$

当 \(t=x\) 时：

$$
\prod_{i=0}^n
\frac{x-x_i}{x-x_i}=1
$$

所以：

$$
g(x)=f(x)-P_n(x)-[f(x)-P_n(x)]=0
$$

因此 \(g(t)\) 有：

$$
x_0,x_1,\dots,x_n,x
$$

这 \(n+2\) 个零点。

由 generalized Rolle theorem，若 \(g\in C^{n+1}\)，则存在某个 \(\xi\)，使得：

$$
g^{(n+1)}(\xi)=0
$$

对 \(g(t)\) 求 \(n+1\) 阶导数。

因为 \(P_n(t)\) 次数不超过 \(n\)，所以：

$$
P_n^{(n+1)}(t)=0
$$

而：

$$
\prod_{i=0}^n
\frac{t-x_i}{x-x_i}
$$

是关于 \(t\) 的 \(n+1\) 次多项式，最高次项系数是：

$$
\frac{1}{\prod_{i=0}^n(x-x_i)}
$$

所以它的 \(n+1\) 阶导数是：

$$
\frac{(n+1)!}{\prod_{i=0}^n(x-x_i)}
$$

于是：

$$
0=g^{(n+1)}(\xi)
=
f^{(n+1)}(\xi)
-
\left[f(x)-P_n(x)\right]
\frac{(n+1)!}{\prod_{i=0}^n(x-x_i)}
$$

移项得到：

$$
f(x)-P_n(x)
=
\frac{f^{(n+1)}(\xi)}{(n+1)!}
\prod_{i=0}^n(x-x_i)
$$

### 1.3 为什么它同时连着微分和积分

拉格朗日插值本身不是 solver，但它提供了一类容易操作的近似：

```text
多项式容易求导；
多项式容易积分；
误差项也能跟着求导或积分，形成误差分析。
```

所以后面很多公式可以统一看成：

```text
数值微分：
  f'(x) ≈ Pn'(x)

数值积分：
  ∫f(x)dx ≈ ∫Pn(x)dx
```

对 TCAD、device model、表格模型来说，插值本身也很重要，因为模型数据可能来自采样点或查表。对 circuit solver 工程师来说，模型的光滑性、可导性和插值方式会直接影响 Newton 收敛和 transient 步进。

## 2. 数值微分

数值微分的任务是用有限个点上的函数值近似导数。

导数定义是：

$$
f'(x_0)=\lim_{h\to 0}\frac{f(x_0+h)-f(x_0)}{h}
$$

数值计算不能真正取 \(h\to0\)，只能用有限步长 \(h\)。

### 2.1 两点公式：forward 和 backward

取两个点：

$$
x_0,\quad x_1=x_0+h
$$

一次 Lagrange 插值多项式为：

$$
P_{0,1}(x)
=
f(x_0)\frac{x-x_1}{x_0-x_1}
+
f(x_1)\frac{x-x_0}{x_1-x_0}
$$

因为 \(x_1=x_0+h\)，所以：

$$
P_{0,1}(x)
=
f(x_0)\frac{x-x_0-h}{-h}
+
f(x_0+h)\frac{x-x_0}{h}
$$

对 \(x\) 求导：

$$
P_{0,1}'(x)
=
-\frac{f(x_0)}{h}
+
\frac{f(x_0+h)}{h}
$$

因此：

$$
P_{0,1}'(x_0)
=
\frac{f(x_0+h)-f(x_0)}{h}
$$

再结合插值误差：

$$
f(x)
=
P_{0,1}(x)
+
\frac{(x-x_0)(x-x_1)}{2}f''(\xi(x))
$$

可得到 forward difference：

$$
f'(x_0)
=
\frac{f(x_0+h)-f(x_0)}{h}
-\frac{h}{2}f''(\xi)
$$

所以：

$$
f'(x_0)
=
\frac{f(x_0+h)-f(x_0)}{h}
+O(h)
$$

如果用过去点 \(x_0-h\)，则得到 backward difference：

$$
f'(x_0)
=
\frac{f(x_0)-f(x_0-h)}{h}
+O(h)
$$

在时间步进里，forward/backward 的含义尤其直观：

```text
forward:
  用当前点和未来点构造斜率

backward:
  用当前点和过去点构造斜率
```

对 transient 来说，后向形式更常见，因为到 \(t_{n+1}\) 时，未来点 \(t_{n+2}\) 还不可用；后向公式只涉及当前未知量和历史值，可以直接变成当前时间步的代数方程。

### 2.2 三点公式：更高阶差分

用更多点可以提高精度。

设：

$$
x_1=x_0+h,\quad x_2=x_0+2h
$$

用二次插值多项式近似 \(f\)，再求导，可得三点 forward endpoint formula：

$$
f'(x_0)
=
\frac{-3f(x_0)+4f(x_0+h)-f(x_0+2h)}{2h}
+
\frac{h^2}{3}f^{(3)}(\xi)
$$

所以误差是 \(O(h^2)\)。

把 \(h\) 换成 \(-h\)，得到三点 backward endpoint formula：

$$
f'(x_0)
=
\frac{3f(x_0)-4f(x_0-h)+f(x_0-2h)}{2h}
+
\frac{h^2}{3}f^{(3)}(\xi)
$$

如果把 \(x_0\) 看成当前时间点 \(t_{n+1}\)，那么：

$$
x'(t_{n+1})
\approx
\frac{3x_{n+1}-4x_n+x_{n-1}}{2h}
$$

这就是 BDF2 / Gear 2 的基本差分形式。

如果左右两边都有值，可以用 centered difference：

$$
f'(x_0)
=
\frac{f(x_0+h)-f(x_0-h)}{2h}
-
\frac{h^2}{6}f^{(3)}(\xi)
$$

centered difference 误差也是 \(O(h^2)\)，但它需要 \(x_0\) 左右两边的点。对时间推进问题来说，右边未来点通常不可用，所以它不如后向公式自然。

### 2.3 五点公式和高阶后向公式

Burden 还列出五点公式。五点中心公式为：

$$
f'(x_0)
=
\frac{
f(x_0-2h)-8f(x_0-h)+8f(x_0+h)-f(x_0+2h)
}{12h}
+
\frac{h^4}{30}f^{(5)}(\xi)
$$

五点后向端点公式为：

$$
f'(x_0)
=
\frac{
25f(x_0)-48f(x_0-h)+36f(x_0-2h)
-16f(x_0-3h)+3f(x_0-4h)
}{12h}
+
\frac{h^4}{5}f^{(5)}(\xi)
$$

这些公式说明：

```text
高阶差分不是神秘算法；
它仍然来自更高阶的插值多项式求导。

但阶数越高，需要的点越多；
对 transient 来说，就意味着更多历史点、更复杂的启动、更复杂的变步长和稳定性问题。
```

### 2.4 数值微分的舍入误差

Burden 特别强调：数值微分对舍入误差很敏感。

以三点中心公式为例：

$$
f'(x_0)
=
\frac{f(x_0+h)-f(x_0-h)}{2h}
-
\frac{h^2}{6}f^{(3)}(\xi)
$$

如果函数值本身有舍入误差，最后总误差会出现类似：

$$
\frac{\epsilon}{h}+\frac{h^2}{6}M
$$

这里：

```text
epsilon：函数值舍入误差上界
M：|f'''(x)| 的上界
```

于是出现矛盾：

```text
h 变小：
  截断误差变小
  舍入误差 epsilon/h 变大
```

所以步长不是越小越好。

这个现象会在 ODE 和 transient 里继续出现：

```text
步长太大 -> 截断误差大
步长太小 -> 舍入误差、模型噪声、Newton 收敛成本可能变糟
```

### 2.5 Richardson extrapolation：误差阶为什么重要

Richardson extrapolation 的主算法本身不是 transient 主线，但它解释了一个很重要的思想：

```text
如果知道误差随 h 怎么缩放，
就可以用不同步长的结果估计或抵消误差。
```

假设某个近似 \(N_1(h)\) 满足：

$$
M=N_1(h)+K_1h+K_2h^2+K_3h^3+\cdots
$$

把 \(h\) 换成 \(h/2\)：

$$
M=N_1\left(\frac h2\right)
+K_1\frac h2
+K_2\frac{h^2}{4}
+K_3\frac{h^3}{8}
+\cdots
$$

用第二式的两倍减去第一式：

$$
N_2(h)=2N_1\left(\frac h2\right)-N_1(h)
$$

就可以消掉一阶误差项 \(K_1h\)，得到更高阶近似。

如果误差只含偶次幂：

$$
M=N_1(h)+K_1h^2+K_2h^4+K_3h^6+\cdots
$$

则有递推：

$$
N_j(h)
=
N_{j-1}\left(\frac h2\right)
+
\frac{
N_{j-1}\left(\frac h2\right)-N_{j-1}(h)
}{
4^{j-1}-1
}
$$

对后面理解 LTE 和变步长，这个思想比具体公式更重要。

## 3. 数值积分

数值积分的目标是近似：

$$
\int_a^b f(x)\,dx
$$

基本思想仍然来自 Lagrange：

```text
先用 Pn(x) 插值 f(x)，
再积分 Pn(x)。
```

设：

$$
P_n(x)=\sum_{i=0}^n f(x_i)L_i(x)
$$

则：

$$
\int_a^b f(x)\,dx
\approx
\int_a^b P_n(x)\,dx
=
\sum_{i=0}^n f(x_i)\int_a^b L_i(x)\,dx
$$

令：

$$
a_i=\int_a^b L_i(x)\,dx
$$

得到通用求积形式：

$$
\int_a^b f(x)\,dx
\approx
\sum_{i=0}^n a_i f(x_i)
$$

所以求积公式本质上是：

```text
在若干节点上取函数值，
再用一组权重加权求和。
```

### 3.1 矩形公式：一个点的零次插值

如果只取一个点 \(x_0\)，零次 Lagrange 插值就是常数：

$$
P_0(x)=f(x_0)
$$

于是：

$$
\int_a^b f(x)\,dx
\approx
(b-a)f(x_0)
$$

若 \(x_0=a\)，得到 left rectangle rule。

若 \(x_0=b\)，得到 right rectangle rule。

若 \(x_0=m=(a+b)/2\)，得到 midpoint rule：

$$
\int_a^b f(x)\,dx
\approx
(b-a)f(m)
$$

这点对 ODE 很关键：

```text
Forward Euler 来自左端点矩形公式；
Backward Euler 来自右端点矩形公式；
Midpoint 方法来自中点矩形公式。
```

### 3.2 Trapezoidal rule：一次插值积分

取两个端点：

$$
x_0=a,\quad x_1=b,\quad h=b-a
$$

一次插值多项式为：

$$
P_1(x)
=
f(x_0)\frac{x-x_1}{x_0-x_1}
+
f(x_1)\frac{x-x_0}{x_1-x_0}
$$

把误差项也写进去：

$$
f(x)
=
P_1(x)
+
\frac{(x-x_0)(x-x_1)}{2}f''(\xi(x))
$$

两边积分：

$$
\int_{x_0}^{x_1}f(x)\,dx
=
\int_{x_0}^{x_1}P_1(x)\,dx
+
\frac12
\int_{x_0}^{x_1}
(x-x_0)(x-x_1)f''(\xi(x))\,dx
$$

第一项为：

$$
\int_{x_0}^{x_1}P_1(x)\,dx
=
\frac h2[f(x_0)+f(x_1)]
$$

误差项中：

$$
(x-x_0)(x-x_1)\le 0
$$

由积分中值定理，可把 \(f''(\xi(x))\) 合并成某个点上的 \(f''(\xi)\)：

$$
\frac12
\int_{x_0}^{x_1}
(x-x_0)(x-x_1)f''(\xi(x))\,dx
=
\frac{f''(\xi)}2
\int_{x_0}^{x_1}(x-x_0)(x-x_1)\,dx
$$

令 \(u=x-x_0\)，则 \(x-x_1=u-h\)：

$$
\int_0^h u(u-h)\,du
=
\frac{h^3}{3}-\frac{h^3}{2}
=
-\frac{h^3}{6}
$$

所以：

$$
\int_{x_0}^{x_1} f(x)\,dx
=
\frac h2[f(x_0)+f(x_1)]
-
\frac{h^3}{12}f''(\xi)
$$

梯形法对一次多项式精确，误差由 \(f''\) 控制。

### 3.3 Simpson rule：二次插值积分

取三个等距点：

$$
x_0=a,\quad x_1=a+h,\quad x_2=b,\quad h=\frac{b-a}{2}
$$

用二次 Lagrange 插值多项式近似 \(f\)，再积分，得到：

$$
\int_{x_0}^{x_2} f(x)\,dx
=
\frac h3[f(x_0)+4f(x_1)+f(x_2)]
-
\frac{h^5}{90}f^{(4)}(\xi)
$$

虽然 Simpson 来自二次插值，但它对三次及以下多项式也是精确的。Burden 把这种性质叫 degree of precision。

```text
Trapezoidal rule 的 degree of precision 是 1；
Simpson rule 的 degree of precision 是 3。
```

### 3.4 Newton-Cotes 和 composite 思想

Trapezoidal、Simpson、midpoint 都可以统一到 Newton-Cotes 公式里。

Closed Newton-Cotes 使用端点：

$$
x_0=a,\quad x_n=b,\quad x_i=x_0+ih
$$

通式：

$$
\int_a^b f(x)\,dx
\approx
\sum_{i=0}^n a_i f(x_i)
$$

其中：

$$
a_i=\int_{x_0}^{x_n}L_i(x)\,dx
$$

常见 closed Newton-Cotes：

```text
n = 1：Trapezoidal rule
n = 2：Simpson rule
n = 3：Simpson three-eighths rule
```

Open Newton-Cotes 不使用端点。midpoint rule 是最重要的 open Newton-Cotes 例子。

Burden 还强调 composite numerical integration：不要在很大区间上盲目用高阶插值，而是把区间切成很多小段，在每个小段上用低阶公式。

例如 composite trapezoidal：

$$
h=\frac{b-a}{n},\quad x_j=a+jh
$$

$$
\int_a^b f(x)\,dx
=
\frac h2
\left[
f(a)+2\sum_{j=1}^{n-1}f(x_j)+f(b)
\right]
-
\frac{b-a}{12}h^2f''(\mu)
$$

composite Simpson：

$$
\int_a^b f(x)\,dx
=
\frac h3
\left[
f(a)
+2\sum_{j=1}^{n/2-1}f(x_{2j})
+4\sum_{j=1}^{n/2}f(x_{2j-1})
+f(b)
\right]
-
\frac{b-a}{180}h^4f^{(4)}(\mu)
$$

ODE 时间推进本质上也有 composite 的味道：

```text
[a,b] 被切成 t0,t1,...,tN；
每一步只近似 [tn,t_{n+1}] 上的变化量；
最后拼成整段时间轨迹。
```

但 ODE 比普通积分多一层困难：

```text
普通求积：f(x) 是已知函数。
ODE：被积函数 f(t,y(t)) 依赖未知解 y(t)。
```

这就是为什么 ODE 方法不是简单套求积公式，而会变成递推公式；隐式方法甚至要在每一步解方程。

## 4. ODE 初值问题

一阶 ODE 初值问题写成：

$$
y'(t)=f(t,y),\quad a\le t\le b
$$

并给定：

$$
y(a)=\alpha
$$

目标是求 \(y(t)\)。

数值方法通常只在离散时间点上给出近似：

$$
t_i=a+ih,\quad i=0,1,\dots,N
$$

其中：

$$
h=\frac{b-a}{N}
$$

记：

$$
w_i\approx y(t_i)
$$

ODE 数值解的基本任务是：

```text
已知 w_i
  -> 用某个公式得到 w_{i+1}
```

### 4.1 初值问题为什么要先讲存在唯一性

数值方法默认原问题本身是有意义的。

如果一个初值问题：

```text
没有解
或者有多个解
或者初值稍微扰动就导致解剧烈变化
```

那么数值解很难可靠。

Burden 先引入 Lipschitz 条件。如果存在常数 \(L>0\)，使得：

$$
|f(t,y_1)-f(t,y_2)|\le L|y_1-y_2|
$$

则称 \(f\) 对 \(y\) 满足 Lipschitz 条件。

直觉是：

```text
y 改一点，f 不会突然改得无限大。
```

常见充分条件是：

$$
\left|\frac{\partial f}{\partial y}\right|\le L
$$

更准确地说，Burden 要求定义域 \(D\subset\mathbb R^2\) 是 convex 的。convex 的意思是：

```text
D 里任意两点连成的线段仍然全部落在 D 里。
```

如果 \(D\) 是 convex，并且：

$$
\left|\frac{\partial f}{\partial y}(t,y)\right|\le L
\quad \text{for all }(t,y)\in D
$$

那么 \(f\) 对 \(y\) 满足 Lipschitz 条件。

证明时固定同一个 \(t\)，把 \(f(t,y)\) 看成 \(y\) 的一元函数。对 \(y_1,y_2\) 使用一元中值定理：

$$
f(t,y_2)-f(t,y_1)
=
\frac{\partial f}{\partial y}(t,\xi)(y_2-y_1)
$$

其中 \(\xi\) 在 \(y_1\) 和 \(y_2\) 之间。

要让这一步合法，需要中间点 \((t,\xi)\) 仍然在 \(D\) 里。convex 条件保证从 \((t,y_1)\) 到 \((t,y_2)\) 的竖直线段不会离开定义域。

于是：

$$
|f(t,y_2)-f(t,y_1)|
\le
L|y_2-y_1|
$$

如果 \(f\) 连续，并且对 \(y\) 满足 Lipschitz 条件，则初值问题有唯一解。

对电路模型的意义是：

```text
器件模型不连续、不可导、工作区交界太尖锐，
都可能让 Newton 和 transient 变得困难。
```

### 4.2 Well-posed：扰动后解是否稳定

well-posed 可以理解为：

```text
输入数据小扰动
  -> 解也只发生小扰动
```

原问题：

$$
\frac{dy}{dt}=f(t,y),\quad a\le t\le b,\quad y(a)=\alpha
$$

扰动后的问题：

$$
\frac{dz}{dt}=f(t,z)+\delta(t),\quad z(a)=\alpha+\delta_0
$$

这里的扰动包括两类：

```text
初值扰动：delta0
每一刻斜率/方程右端扰动：delta(t)
```

Burden 的定义是：

如果原问题有唯一解，并且存在常数：

$$
\epsilon_0>0,\quad k>0
$$

使得对任意：

$$
0<\epsilon<\epsilon_0
$$

只要 \(\delta(t)\) 连续，且：

$$
|\delta(t)|<\epsilon
\quad \text{for all }t\in[a,b],
\qquad
|\delta_0|<\epsilon
$$

扰动问题也有唯一解 \(z(t)\)，并且：

$$
|z(t)-y(t)|<k\epsilon
\quad \text{for all }t\in[a,b]
$$

那么原问题就是 well-posed。

量词顺序可以读成：

```text
先找到固定的 epsilon0 和 k；
然后对所有足够小的 epsilon；
只要初值扰动和方程右端扰动都小于 epsilon；
扰动后的整条解轨迹就和原解相差不超过 k epsilon。
```

为什么数值分析要花时间讲这个？

因为实际计算一定有扰动：

```text
浮点舍入误差
截断误差
初始条件误差
模型近似误差
Newton 残差
```

如果问题本身不 well-posed，数值算法很难拯救它。

### 4.3 系统形式和高阶方程

很多实际问题不是单个标量 ODE，而是系统：

$$
u'(t)=F(t,u)
$$

其中：

$$
u=
\begin{bmatrix}
u_1\\
u_2\\
\vdots\\
u_m
\end{bmatrix}
$$

数值推进时，所有分量必须同步推进：

```text
不能先更新 u1，再用新的 u1 去更新 u2。
```

对电路也是这样：节点电压、电源电流、电感电流等未知量必须作为一个整体求解。

Burden Chapter 5.9 还说明，高阶 ODE 可以转成一阶系统。

例如：

$$
y''=f(t,y,y')
$$

定义：

$$
u_1=y,\quad u_2=y'
$$

则：

$$
u_1'=u_2
$$

$$
u_2'=f(t,u_1,u_2)
$$

于是变成一阶系统：

$$
u'=F(t,u)
$$

这和电路状态变量思想有关：RLC 电路中常自然选择电容电压、电感电流作为状态变量。但通用 MNA 拓扑复杂，SPICE 更倾向于直接在 MNA DAE 上离散化。

## 5. 常见 ODE 解法

ODE 有两个等价入口：

微分形式：

$$
y'=f(t,y)
$$

积分形式：

$$
y(t_{n+1})
=
y(t_n)
+
\int_{t_n}^{t_{n+1}}f(t,y(t))\,dt
$$

这两个形式通过 Newton-Leibniz 公式连接：

$$
y(t_{n+1})-y(t_n)
=
\int_{t_n}^{t_{n+1}}y'(t)\,dt
$$

因此：

```text
从数值微分角度：
  用差分公式替换 y'

从数值积分角度：
  用求积公式近似这一小段积分
```

这就是 forward、backward、Euler、trapezoidal、RK 的共同背景。

### 5.1 Forward Euler

对真解做 Taylor 展开：

$$
y(t_{i+1})
=
y(t_i)
+hy'(t_i)
+\frac{h^2}{2}y''(\xi_i)
$$

因为：

$$
y'(t_i)=f(t_i,y(t_i))
$$

所以：

$$
y(t_{i+1})
=
y(t_i)
+h f(t_i,y(t_i))
+\frac{h^2}{2}y''(\xi_i)
$$

删掉余项，得到 Forward Euler：

$$
w_0=\alpha
$$

$$
w_{i+1}=w_i+h f(t_i,w_i)
$$

从数值微分角度，它相当于：

$$
\frac{y_{i+1}-y_i}{h}=f(t_i,y_i)
$$

从数值积分角度，它相当于左端点矩形公式：

$$
\int_{t_i}^{t_{i+1}}f(t,y(t))\,dt
\approx
h f(t_i,y_i)
$$

几何直觉：

```text
用起点斜率走完整个步长。
```

优点是简单，每步只需一次 \(f\) 评估；缺点是精度低、稳定性差，对 stiff 问题很糟糕。

### 5.2 Euler 误差：local、global、round-off

Burden 对 local truncation error 的定义是除以 \(h\) 之后的量。

真解满足：

$$
y(t_{i+1})
=
y(t_i)
+h f(t_i,y(t_i))
+\frac{h^2}{2}y''(\xi_i)
$$

未除以 \(h\) 的单步残差是：

$$
\frac{h^2}{2}y''(\xi_i)=O(h^2)
$$

Burden 定义的 LTE 是：

$$
\tau_{i+1}(h)
=
\frac{y(t_{i+1})-y(t_i)}{h}
-f(t_i,y(t_i))
$$

代入 Taylor 展开：

$$
\tau_{i+1}(h)=\frac h2 y''(\xi_i)=O(h)
$$

所以：

```text
未除以 h 的单步残差：O(h^2)
Burden 定义的 LTE：O(h)
global error：O(h)
```

若 \(f\) 对 \(y\) 满足 Lipschitz 条件，常数为 \(L\)，且：

$$
|y''(t)|\le M
$$

则 Euler 全局误差界为：

$$
|y(t_i)-w_i|
\le
\frac{hM}{2L}\left(e^{L(t_i-a)}-1\right)
$$

实际计算还有舍入误差。若：

$$
u_{i+1}=u_i+h f(t_i,u_i)+\delta_{i+1}
$$

且 \(|\delta_i|<\delta\)，误差界里会出现：

$$
\frac{hM}{2}+\frac{\delta}{h}
$$

所以和数值微分一样：

```text
h 太大 -> 截断误差大
h 太小 -> 舍入误差项 delta/h 变大
```

### 5.3 Backward Euler

Backward Euler 从微分角度看，是把导数写成后向差分，并在当前时间点 \(t_{i+1}\) 取方程右端：

$$
\frac{y_{i+1}-y_i}{h}
=
f(t_{i+1},y_{i+1})
$$

于是：

$$
w_{i+1}
=
w_i+h f(t_{i+1},w_{i+1})
$$

从积分角度看，它是右端点矩形公式：

$$
\int_{t_i}^{t_{i+1}}f(t,y(t))\,dt
\approx
h f(t_{i+1},y_{i+1})
$$

注意它是隐式方法，因为 \(w_{i+1}\) 同时出现在左右两边。每一步通常要解非线性方程：

$$
F(w_{i+1})=
w_{i+1}-w_i-h f(t_{i+1},w_{i+1})=0
$$

这正是它和 SPICE transient 更接近的地方：

```text
当前时间点的动态关系被改写成当前未知量的代数方程；
然后用 Newton/MNA 解这一时间步。
```

### 5.4 为什么 Euler 微分侧要两个点，积分侧只要一个点

这里容易混淆：

```text
微分角度：
  Euler 看起来用了两个状态点 yi 和 yi+1。

积分角度：
  Euler 又像只用一个端点斜率。
```

关键是 Newton-Leibniz：

$$
y(t_{i+1})-y(t_i)
=
\int_{t_i}^{t_{i+1}}y'(t)\,dt
$$

微分侧的：

$$
\frac{y_{i+1}-y_i}{h}
$$

是区间平均变化率，必须由两个状态点给出。

积分侧的：

$$
h f(t_i,y_i)
$$

或：

$$
h f(t_{i+1},y_{i+1})
$$

是用一个端点斜率去近似整段面积。

所以它们不是矛盾，而是同一件事的两个视角：

```text
状态变化量 = 斜率在时间上的积分。
```

### 5.5 Trapezoidal rule

梯形公式给出：

$$
\int_{t_i}^{t_{i+1}}f(t,y(t))\,dt
\approx
\frac h2
\left[
f(t_i,y_i)+f(t_{i+1},y_{i+1})
\right]
$$

于是 ODE 梯形法为：

$$
w_{i+1}
=
w_i
+
\frac h2
\left[
f(t_i,w_i)+f(t_{i+1},w_{i+1})
\right]
$$

它也是隐式方法，因为右端含 \(w_{i+1}\)。

从拉格朗日角度看，它来自对 \(f(t,y(t))\) 在区间两端做一次插值，再积分。也就是：

```text
一次 Lagrange 插值
  -> 积分
  -> 梯形公式
```

### 5.6 Midpoint 方法

如果用中点矩形公式：

$$
\int_{t_i}^{t_{i+1}}f(t,y(t))\,dt
\approx
h f\left(t_i+\frac h2,y\left(t_i+\frac h2\right)\right)
$$

还需要近似中点状态。

显式 midpoint 方法用起点斜率预测半步：

$$
y\left(t_i+\frac h2\right)
\approx
w_i+\frac h2 f(t_i,w_i)
$$

于是：

$$
w_{i+1}
=
w_i
+h f\left(
t_i+\frac h2,\,
w_i+\frac h2 f(t_i,w_i)
\right)
$$

这可以看成：

```text
积分侧：
  用中点斜率近似整段面积。

RK 侧：
  用起点斜率先预测中点状态，再计算中点斜率。
```

### 5.7 Higher-order Taylor method：RK 的引子

Euler 只保留 Taylor 的一阶项。

如果真解足够光滑：

$$
y(t_{i+1})
=
y(t_i)
+hy'(t_i)
+\frac{h^2}{2}y''(t_i)
+\cdots
+\frac{h^n}{n!}y^{(n)}(t_i)
+O(h^{n+1})
$$

又因为：

$$
y'=f(t,y)
$$

所以：

$$
y''=\frac{d}{dt}f(t,y(t))
=
f_t+f_y f
$$

Burden 把 \(n\) 阶 Taylor method 写成：

$$
w_{i+1}=w_i+hT^{(n)}(t_i,w_i)
$$

其中：

$$
T^{(n)}
=
f+\frac h2 f'
+\cdots
+\frac{h^{n-1}}{n!}f^{(n-1)}
$$

这里的 \(f'\)、\(f''\) 是沿着解轨道的 total derivative，不是普通单变量导数。

例如二阶 Taylor 方法：

$$
w_{i+1}
=
w_i
+h f(t_i,w_i)
+\frac{h^2}{2}
\left[
f_t(t_i,w_i)+f_y(t_i,w_i)f(t_i,w_i)
\right]
$$

这个方法理论上清楚，但工程上不方便：

```text
要算 f 的高阶 total derivatives；
复杂器件模型下推导和维护成本很高；
对大规模电路 DAE 更不自然。
```

所以它在这份笔记里主要作为 RK 的前奏：RK 想保留 Taylor 的高阶效果，但避免显式计算这些高阶导数。

### 5.8 Runge-Kutta：用斜率采样匹配 Taylor

Runge-Kutta 的核心想法是：

```text
在一个时间步内部多取几个 f(t,y) 的样本；
用这些斜率的加权平均近似积分里的平均斜率；
再用 Taylor 展开校准这些权重和采样位置，使它达到目标阶数。
```

ODE 的积分形式是：

$$
y_{i+1}
=
y_i
+
\int_{t_i}^{t_{i+1}}f(t,y(t))\,dt
$$

所以 RK 可以直觉地看成：

$$
y_{i+1}
\approx
y_i+h(\text{若干斜率的加权平均})
$$

但是它和普通 Newton-Cotes 不完全一样。普通求积采样的是已知函数 \(g(t)\)；ODE 里被积函数是：

$$
f(t,y(t))
$$

而 \(y(t)\) 本身未知，所以 RK 的内部点要用前面的斜率先预测状态。

二阶 Taylor 的有效斜率是：

$$
T^{(2)}(t,y)
=
f(t,y)
+\frac h2 f_t(t,y)
+\frac h2 f_y(t,y)f(t,y)
$$

RK 不直接算 \(f_t\) 和 \(f_y\)，而是取附近点的斜率。

Midpoint RK：

$$
k_1=f(t_i,w_i)
$$

$$
k_2=
f\left(t_i+\frac h2,\,
w_i+\frac h2 k_1
\right)
$$

$$
w_{i+1}=w_i+h k_2
$$

把 \(k_2\) 对 \((t,y)\) 展开：

$$
k_2
=
f
+\frac h2 f_t
+\frac h2 f_y f
+O(h^2)
$$

因此：

$$
w_{i+1}
=
w_i
+h f
+\frac{h^2}{2}(f_t+f_yf)
+O(h^3)
$$

它就匹配了二阶 Taylor 展开。

### 5.9 一般二阶 RK 的参数从哪里来

Burden 写的一般二阶 RK 是：

$$
w_{i+1}
=
w_i+h\left[
a_1f(t_i,w_i)
+a_2f(t_i+\alpha_2,w_i+\delta_2 f(t_i,w_i))
\right]
$$

这里：

```text
a1, a2：
  两个斜率的权重。

alpha2：
  第二个斜率在时间方向上移动多少。

delta2：
  第二个斜率在状态方向上沿 k1 移动多少。
```

设所有 \(f,f_t,f_y\) 都在 \((t_i,w_i)\) 处取值。第二个斜率展开为：

$$
f(t_i+\alpha_2,w_i+\delta_2 f)
=
f+\alpha_2 f_t+\delta_2 f_y f+O(h^2)
$$

代回 RK：

$$
w_{i+1}
=
w_i
+h(a_1+a_2)f
+h a_2\alpha_2 f_t
+h a_2\delta_2 f_yf
+O(h^3)
$$

真实解的二阶 Taylor 是：

$$
y(t_i+h)
=
y_i
+h f
+\frac{h^2}{2}f_t
+\frac{h^2}{2}f_yf
+O(h^3)
$$

逐项匹配系数，得到：

$$
a_1+a_2=1
$$

$$
a_2\alpha_2=\frac h2
$$

$$
a_2\delta_2=\frac h2
$$

所以 \(a_1,a_2\) 不是物理定律给出来的，而是“多个斜率加权平均”这个假设里的权重；这些权重不能任意选，必须让展开后的 \(f\)、\(f_t\)、\(f_yf\) 三类项和 Taylor 展开一致。

常见选择一：midpoint method。

取：

$$
a_1=0,\quad a_2=1,\quad \alpha_2=\frac h2,\quad \delta_2=\frac h2
$$

得到：

$$
w_{i+1}
=
w_i
+h f\left(t_i+\frac h2,\,
w_i+\frac h2 f(t_i,w_i)\right)
$$

也就是前面从中点矩形公式得到的显式 midpoint 方法。

常见选择二：modified Euler / improved Euler。

$$
a_1=a_2=\frac12,\quad \alpha_2=h,\quad \delta_2=h
$$

得到：

$$
w_{i+1}
=
w_i+\frac h2
\left[
f(t_i,w_i)
+
f(t_{i+1},w_i+h f(t_i,w_i))
\right]
$$

直觉是：

```text
先用 Euler 预测终点；
再平均起点斜率和预测终点斜率。
```

常见选择三：另一种 Heun-type 二阶形式。

取：

$$
a_1=\frac14,\quad a_2=\frac34,\quad
\alpha_2=\frac{2h}{3},\quad \delta_2=\frac{2h}{3}
$$

得到：

$$
w_{i+1}
=
w_i+\frac h4
\left[
f(t_i,w_i)
+3f\left(t_i+\frac{2h}{3},
w_i+\frac{2h}{3}f(t_i,w_i)\right)
\right]
$$

这些二阶 RK 形式的差别不是主线。主线是：

```text
先假设一步结果是多个斜率的加权平均；
再把内部斜率做 Taylor 展开；
最后用系数匹配决定参数条件。
```

### 5.10 RK4

经典四阶 Runge-Kutta 为：

$$
k_1=h f(t_i,w_i)
$$

$$
k_2=h f\left(t_i+\frac h2,w_i+\frac{k_1}{2}\right)
$$

$$
k_3=h f\left(t_i+\frac h2,w_i+\frac{k_2}{2}\right)
$$

$$
k_4=h f(t_i+h,w_i+k_3)
$$

$$
w_{i+1}=w_i+\frac16(k_1+2k_2+2k_3+k_4)
$$

直觉：

```text
k1：起点斜率
k2：用 k1 预测到中点后的斜率
k3：用 k2 再预测到中点后的斜率
k4：用 k3 预测到终点后的斜率
```

这些斜率的加权组合可以匹配四阶 Taylor 展开。Burden 定义下 RK4 的 LTE 是：

$$
O(h^4)
$$

未除以 \(h\) 的单步残差是：

$$
O(h^5)
$$

计算量上：

```text
Euler：每步 1 次 f 评估
二阶 RK：每步 2 次 f 评估
RK4：每步 4 次 f 评估
```

所以比较方法时不能只看同一个 \(h\) 下谁准，还要看相同函数评估次数下谁更划算。

### 5.11 和 SPICE transient 的关系

Runge-Kutta 很适合一般非刚性 ODE，但不是经典 SPICE transient 的主路线。

原因是：

```text
1. 电路方程通常是 DAE，不一定能直接写成 x'=f(t,x)。
2. 电路常常 stiff，显式 RK 稳定区域有限。
3. 每次 f 评估都可能意味着复杂器件模型求值。
4. 隐式电路约束更自然地对应 MNA 方程。
5. BE/TR/BDF 可以直接把动态器件变成 companion model。
```

对电容：

$$
i=C\frac{dv}{dt}
$$

用 Backward Euler：

$$
\frac{dv}{dt}
\approx
\frac{v_{n+1}-v_n}{h}
$$

则：

$$
i_{n+1}
=
\frac{C}{h}v_{n+1}
-
\frac{C}{h}v_n
$$

这就是：

```text
当前未知量的导纳项
+ 由历史值决定的已知源项
```

也就是 companion model 的数学来源。

所以这份笔记要带走的主线是：

```text
Lagrange 插值给出多项式；
多项式求导得到差分公式；
多项式积分得到求积公式；
ODE 可以从差分或积分两边离散化；
FE/BE/TR/midpoint 都能从这个框架里自然推出；
RK 则用多个内部斜率采样去匹配 Taylor 展开；
SPICE transient 最终更偏向 BE/TR/BDF 这类隐式 DAE 直接离散化。
```
