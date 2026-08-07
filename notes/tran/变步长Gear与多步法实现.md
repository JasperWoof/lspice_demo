# 变步长 Gear 与多步法实现

参考：

- 《电子电路的计算机辅助分析与设计方法（第二版）》
- [线性多步法.md](/home/jasper/Documents/lspice/notes/tran/线性多步法.md)
- Richard L. Burden, *Numerical Analysis*
- Farid N. Najm, *Circuit Simulation*

说明：原书第 5.5 节主要给出了固定步长 Gear 1--6 阶公式，并指出自动选择阶数、步长以及处理过去时刻的数值是另外的问题。本笔记把这些实现问题单独展开。

## 1. 为什么变步长会破坏固定步长多步法

设已经接受了 \(t_n\) 这一时刻，已有历史点：

$$
t_{n-1}=t_n-h_n
$$

现在决定下一步使用新步长 \(H\)：

$$
t_{n+1}=t_n+H.
$$

对于 BE 这种 one-step 方法，只需要 \(x_n\)，所以 \(H\) 怎么改变都没有历史点错位的问题。

但固定步长 BDF2 的公式：

$$
x_{n+1}-\frac43x_n+\frac13x_{n-1}
=\frac23h f_{n+1}
$$

隐含了三个等距节点：

$$
t_n-h,\qquad t_n,\qquad t_n+h.
$$

如果下一步改成 \(H\)，它实际上需要：

$$
t_n-H,\qquad t_n,\qquad t_n+H.
$$

而已有历史点在 \(t_n-h_n\)，通常不等于 \(t_n-H\)。因此不能只把公式里的 \(h\) 换成 \(H\)，却继续把原来的 \(x_{n-1}\) 当作等距历史点使用。

### 一个具体例子

假设：

$$
t_n=2,\qquad h_n=1,\qquad H=0.5.
$$

已有历史点为：

$$
t_{n-1}=1.
$$

新 BDF2 需要的历史位置却是：

$$
t_n-H=1.5.
$$

所以原来的 \(x_{n-1}=x(1)\) 不能直接代替 \(x(1.5)\)。这就是多步法变步长比 one-step 麻烦的根源。

## 2. 方法一：插值或外推历史点

方法一的思想是：先用已有历史数据构造 \(P(t)\)，估计新网格需要的历史值：

$$
\widetilde{x}_{n-1}=P(t_n-H).
$$

然后继续使用固定步长 BDF2：

$$
x_{n+1}-\frac43x_n+\frac13\widetilde{x}_{n-1}
=\frac23H f(t_{n+1},x_{n+1}).
$$

### 2.1 线性插值例子

继续使用：

$$
t_n=2,\qquad t_{n-1}=1,\qquad H=0.5.
$$

目标点 \(t_n-H=1.5\) 正好位于 \(1\) 和 \(2\) 之间。用线性插值：

$$
\widetilde{x}_{n-1}
=x(1.5)
\approx
x_{n-1}
+\frac{1.5-1}{2-1}(x_n-x_{n-1})
$$

所以：

$$
\widetilde{x}_{n-1}
\approx
\frac12x_{n-1}+\frac12x_n.
$$

代入 BDF2：

$$
x_{n+1}
-\frac43x_n
+\frac13\left(\frac12x_{n-1}+\frac12x_n\right)
=\frac23H f_{n+1}.
$$

这一步的公式形式仍然是固定步长 BDF2，但历史值已经带来了额外插值误差。

### 2.2 插值还是外推

如果目标点 \(t_n-H\) 落在已有历史区间内，这是插值；如果新步长变大，目标点可能落到最早历史点之前，这时其实是外推。

外推比插值更危险，因为它可能迅速放大历史数据误差。因此实际程序通常会限制步长增长比例，或者在改变步长后暂时用 BE/TR 重新启动历史。

方法一的特点是：

- 优点：实现简单，固定步长公式和现有代码基本不变；
- 缺点：需要额外插值/外推，误差分析不再只由 BDF 公式决定；
- 适合：第一版 solver、低阶方法、步长变化不剧烈的情况。

## 3. 方法二：直接使用变系数 BDF

方法二不制造 \(\widetilde{x}_{n-1}\)，而是保留真实节点：

$$
t_{n+1},\qquad t_n,\qquad t_{n-1}.
$$

令上一段已接受的步长为 \(H_2\)，当前候选步长为 \(H_1\)：

$$
H_2=t_n-t_{n-1},\qquad
H_1=t_{n+1}-t_n,\qquad
r=\frac{H_1}{H_2}.
$$

对 \(x(t)\) 在三个实际节点上做二次插值，并在 \(t_{n+1}\) 处求导。得到：

$$
\frac1{H_1}\left[
\frac{1+2r}{1+r}x_{n+1}
-(1+r)x_n
+\frac{r^2}{1+r}x_{n-1}
\right]
=f(t_{n+1},x_{n+1}).
$$

等价地：

$$
\frac{1+2r}{1+r}x_{n+1}
-(1+r)x_n
+\frac{r^2}{1+r}x_{n-1}
=H_1f(t_{n+1},x_{n+1}).
$$

所以如果上一 step 的步长是 \(H_2\)，并不需要它等于某个固定的
\(h\)；只需把真实的 \(H_2=t_n-t_{n-1}\) 代入
\(r=H_1/H_2\)。这个闭式公式只是二阶、三个实际节点情形的简写。

### 3.1 这个公式从哪里来

把坐标原点放在 \(t_{n+1}\)，令：

$$
z=\frac{t-t_{n+1}}{H_1}.
$$

三个节点变成：

$$
z_{n+1}=0,\qquad
z_n=-1,\qquad
z_{n-1}=-1-\frac1r.
$$

用三个节点构造二次 Lagrange 插值多项式 \(P(z)\)，再利用：

$$
\frac{dx}{dt}=\frac1{H_1}\frac{dP}{dz}.
$$

为简写，令

$$
B=1+\frac1r=\frac{r+1}{r}.
$$

三个节点就是 \(0,-1,-B\)。对应的 Lagrange 基函数为：

$$
L_0(z)
=\frac{(z+1)(z+B)}{(0+1)(0+B)}
=\frac{r}{r+1}(z+1)(z+B),
$$

$$
L_1(z)
=\frac{z(z+B)}{(-1-0)(-1+B)}
=-rz(z+B),
$$

$$
L_2(z)
=\frac{z(z+1)}{(-B-0)(-B+1)}
=\frac{r^2}{r+1}z(z+1).
$$

这里 \(L_0,L_1,L_2\) 分别对应
\(x_{n+1},x_n,x_{n-1}\)。

逐个求导：

$$
L_0'(z)
=\frac{r}{r+1}\left[(z+B)+(z+1)\right],
$$

所以

$$
L_0'(0)
=\frac{r}{r+1}\left(\frac{r+1}{r}+1\right)
=\frac{1+2r}{1+r}.
$$

同理：

$$
L_1'(z)=-r\left[(z+B)+z\right],
$$

因此

$$
L_1'(0)=-rB=-(1+r),
$$

以及：

$$
L_2'(z)=\frac{r^2}{r+1}(2z+1),
$$

所以

$$
L_2'(0)=\frac{r^2}{r+1}.
$$

因此

$$
\left.\frac{dP}{dz}\right|_{z=0}
=
\frac{1+2r}{1+r}x_{n+1}
-(1+r)x_n
+\frac{r^2}{1+r}x_{n-1}.
$$

再乘以 \(1/H_1\)，三个状态值在物理时间导数中的系数就是：

$$
\frac{1+2r}{H_1(1+r)},\qquad
-\frac{1+r}{H_1},\qquad
\frac{r^2}{H_1(1+r)}.
$$

这就是上面的变系数 BDF2。

更一般地，若要处理任意阶数和任意历史步长，应直接使用实际节点
\(t_{n+1},t_n,\dots,t_{n-k+1}\) 构造 Lagrange 插值，再在
\(t_{n+1}\) 处求导。section 4 的变系数 BDF 正是这个原始构造；
section 3 只是它在 \(k=2\) 时化简出的闭式公式。

### 3.2 数值例子

若上一段和下一段步长为：

$$
H_2=1,\qquad H_1=0.5,
$$

则：

$$
r=\frac{H_1}{H_2}=0.5.
$$

三个系数变为：

$$
\frac{1+2r}{1+r}=\frac43,\qquad
-(1+r)=-\frac32,\qquad
\frac{r^2}{1+r}=\frac16.
$$

所以公式是：

$$
\frac43x_{n+1}
-\frac32x_n
+\frac16x_{n-1}
=0.5f(t_{n+1},x_{n+1}).
$$

注意这里直接使用真实的 \(x_{n-1}=x(t_n-H_2)\)，没有假造
\(x(t_n-H_1)\)。

当 \(r=1\) 时：

$$
\frac32x_{n+1}-2x_n+\frac12x_{n-1}
=H_1f_{n+1},
$$

两边乘以 \(\frac23\)，就恢复普通 BDF2：

$$
x_{n+1}-\frac43x_n+\frac13x_{n-1}
=\frac23H_1f_{n+1}.
$$

方法二的特点是：

- 优点：保留真实历史点，公式与实际网格一致；
- 缺点：每次步长变化都要更新系数，LTE 和阶数控制也要同步更新；
- 适合：成熟的 ODE/DAE solver。

## 4. 任意阶变系数 BDF 的生成算法

前面已经说明 BDF 就是对状态量做 Lagrange 插值后求导。变步长时
只需把固定的等距节点换成真实的历史时间节点。

对 \(k\) 阶方法，使用：

$$
t_{n+1},t_n,\dots,t_{n-k+1}.
$$

令当前候选步长为

$$
H_1=t_{n+1}-t_n,
$$

并用归一化坐标：

$$
z_j=\frac{t_{n+1-j}-t_{n+1}}{H_1},
\qquad j=0,\dots,k.
$$

于是：

$$
z_0=0,\qquad z_1=-1,
$$

其余 \(z_j\) 由真实历史步长决定。

构造 Lagrange 基函数：

$$
L_j(z)
=
\prod_{\substack{m=0\\m\ne j}}^{k}
\frac{z-z_m}{z_j-z_m}.
$$

在新点 \(z=0\) 处求导：

$$
\dot{x}_{n+1}
\approx
\frac1{H_1}
\sum_{j=0}^{k}L_j'(0)x_{n+1-j}.
$$

令它满足 ODE：

$$
\frac1{H_1}
\sum_{j=0}^{k}L_j'(0)x_{n+1-j}
=
f(t_{n+1},x_{n+1}),
$$

即可得到任意阶、任意历史步长的变系数 BDF。

程序上只需：

1. 保存最近 \(k+1\) 个时间点和状态值；
2. 计算归一化节点 \(z_j\)；
3. 计算 \(L_j'(0)\)；
4. 形成当前步的 BDF 系数；
5. 用这些系数构造 Newton 残差。

因此 section 4 是实现层面的推广，实际就是“BDF 来自 Lagrange 插值”这一理论结论。

## 5. Order 和 Local Truncation Error

先明确误差控制的对象。把精确解代入数值公式，若得到的残差首项为

$$
C_{p+1}h^{p+1}y^{(p+1)}(t_n),
$$

则称该方法为 \(p\) 阶方法。这里使用的是未归一化的 local
truncation error；如果残差再除以 \(h\)，量级会写成 \(O(h^p)\)。

例如 Forward Euler：

$$
y(t_{n+1})-y(t_n)-hy'(t_n)
=
\frac{h^2}{2}y''(t_n)+O(h^3),
$$

所以 Forward Euler 是一阶方法。

### 5.1 四个方法的 Taylor 展开

下面 \(y_n^{(m)}\) 表示精确解在 \(t_n\) 处的 \(m\) 阶导数。

#### Forward Euler

$$
\begin{aligned}
\mathcal{R}_{\mathrm{FE}}
&=y(t_{n+1})-y(t_n)-hy'(t_n)\\
&=\frac{h^2}{2}y_n''
+\frac{h^3}{6}y_n'''
+O(h^4).
\end{aligned}
$$

因此 FE 是一阶方法。

#### Backward Euler

$$
\begin{aligned}
y(t_{n+1})
&=y_n+hy_n'
+\frac{h^2}{2}y_n''
+\frac{h^3}{6}y_n'''
+O(h^4),\\
y'(t_{n+1})
&=y_n'+hy_n''
+\frac{h^2}{2}y_n'''
+O(h^3).
\end{aligned}
$$

所以：

$$
\begin{aligned}
\mathcal{R}_{\mathrm{BE}}
&=y(t_{n+1})-y(t_n)-hy'(t_{n+1})\\
&=-\frac{h^2}{2}y_n''
-\frac{h^3}{3}y_n'''
+O(h^4).
\end{aligned}
$$

因此 BE 是一阶方法。

#### Trapezoidal Rule

$$
\begin{aligned}
y(t_{n+1})-y(t_n)
&=hy_n'
+\frac{h^2}{2}y_n''
+\frac{h^3}{6}y_n'''
+\frac{h^4}{24}y_n''''
+O(h^5),\\
\frac h2\left[y'(t_{n+1})+y'(t_n)\right]
&=hy_n'
+\frac{h^2}{2}y_n''
+\frac{h^3}{4}y_n'''
+\frac{h^4}{12}y_n''''
+O(h^5).
\end{aligned}
$$

相减：

$$
\mathcal{R}_{\mathrm{TR}}
=-\frac{h^3}{12}y_n'''
-\frac{h^4}{24}y_n''''
+O(h^5).
$$

因此 TR 是二阶方法。

#### BDF2

$$
\mathcal{R}_{\mathrm{BDF2}}
=
y(t_{n+1})-\frac43y(t_n)+\frac13y(t_{n-1})
-\frac23hy'(t_{n+1}).
$$

需要：

$$
\begin{aligned}
y(t_{n+1})
&=y_n+hy_n'
+\frac{h^2}{2}y_n''
+\frac{h^3}{6}y_n'''
+\frac{h^4}{24}y_n''''
+O(h^5),\\
y(t_{n-1})
&=y_n-hy_n'
+\frac{h^2}{2}y_n''
-\frac{h^3}{6}y_n'''
+\frac{h^4}{24}y_n''''
+O(h^5),\\
y'(t_{n+1})
&=y_n'+hy_n''
+\frac{h^2}{2}y_n'''
+\frac{h^3}{6}y_n''''
+O(h^4).
\end{aligned}
$$

先合并状态量：

$$
\begin{aligned}
y(t_{n+1})-\frac43y(t_n)+\frac13y(t_{n-1})
&=\frac23hy_n'
+\frac23h^2y_n''
+\frac19h^3y_n'''
+\frac1{18}h^4y_n''''
+O(h^5).
\end{aligned}
$$

而：

$$
\frac23hy'(t_{n+1})
=\frac23hy_n'
+\frac23h^2y_n''
+\frac13h^3y_n'''
+\frac19h^4y_n''''
+O(h^5).
$$

所以：

$$
\mathcal{R}_{\mathrm{BDF2}}
=
-\frac29h^3y_n'''
-\frac1{18}h^4y_n''''
+O(h^5).
$$

因此 BDF2 是二阶方法。

~~~text
FE：一阶，LTE ~ O(h^2)
BE：一阶，LTE ~ O(h^2)
TR：二阶，LTE ~ O(h^3)
BDF2：二阶，LTE ~ O(h^3)
~~~

## 6. LTE 的估计方法

真实解未知，所以不能直接计算：

$$
y(t_{n+1})-x_{n+1}.
$$

实际程序通常使用两类信息估计 LTE：

1. predictor 和 corrector 的差值；
2. 用历史状态估计 LTE 主项中的高阶导数。

如果某个 \(p\) 阶方法的主导 LTE 为：

$$
PLTE
\approx
C_{p+1}h^{p+1}x^{(p+1)}(t_n),
$$

那么误差估计的关键就变成估计

$$
x^{(p+1)}(t_n).
$$

等步长和变步长的导数估计方法不同，下面分开讨论。

### 6.1 Predictor-corrector 差值

若有预测值和校正值：

$$
x_{n+1}^{(p)},\qquad
x_{n+1}^{(c)},
$$

可以使用：

$$
\Delta x_{n+1}
=
x_{n+1}^{(c)}-x_{n+1}^{(p)}
$$

作为误差指标。

如果 predictor 只是 Newton 初值，必须保存 Newton 开始前的预测值，
不能把最后两次 Newton 迭代的差称为 predictor-corrector 差。

### 6.2 基于主导 LTE 项的导数估计

另一条路线是直接使用理论上的主导 LTE：

$$
PLTE
\approx
C_{p+1}h^{p+1}x^{(p+1)}(t_n).
$$

固定步长时 \(C_{p+1}\) 是常数。变步长时，节点几何关系也会
进入误差项，因此应写成：

$$
PLTE
\approx
C_{p+1}(r_n,r_{n-1},\dots)
H_1^{p+1}x^{(p+1)}(t_n),
$$

其中 \(H_1=t_{n+1}-t_n\)，而 \(r_n,r_{n-1},\dots\) 是相邻步长比。

以变步长 BDF2 为例，令

$$
H_2=t_n-t_{n-1},
\qquad
r=\frac{H_1}{H_2}.
$$

其未归一化的导数残差为：

$$
\mathcal{R}
=
\frac{1+2r}{1+r}x_{n+1}
-(1+r)x_n
+\frac{r^2}{1+r}x_{n-1}
-H_1x'(t_{n+1}).
$$

将精确解代入并展开，主导项为：

$$
\mathcal{R}
=
-\frac{H_1^2(H_1+H_2)}6
x'''(t_{n+1})
+O(H^4).
$$

如果把公式除以当前点系数
\(\frac{1+2r}{1+r}\)，写成 Gear 更新形式，则主导系数变为：

$$
\mathcal{R}_{\mathrm{Gear}}
=
-\frac{H_1^2(H_1+H_2)(1+r)}
{6(1+2r)}
x'''(t_{n+1})
+O(H^4).
$$

当 \(r=1\) 时，\(H_1=H_2=h\)，上式恢复：

$$
\mathcal{R}_{\mathrm{Gear}}
=-\frac29h^3x'''(t_{n+1})+O(h^4).
$$

所以变步长时不仅 \(H_1^{p+1}\) 会变化，前面的误差系数也会
随步长比变化。

先用历史数据估计高阶导数：

$$
\widehat{x^{(p+1)}(t_n)},
$$

再计算：

$$
\widehat{PLTE}
=
C_{p+1}(r_n,r_{n-1},\dots)H_1^{p+1}
\widehat{x^{(p+1)}(t_n)}.
$$

等步长时使用后向有限差分：

$$
\widehat{x^{(m)}(t_n)}
\approx
\frac{\nabla^m x_n}{h^m}.
$$

变步长时不能使用固定的 \(\nabla^m\) 系数，应使用实际时间节点上的
divided difference 或 Lagrange 导数权重。

因此，后面的 section 7 专门推导等步长的高阶后向差分，section 8 专门推导变步长 divided difference。它们和 predictor-corrector 差值是两种不同的 LTE 估计方法。

## 7. 等步长下的多次后向微分

这一节只讨论等步长：

$$
t_n-t_{n-1}
=t_{n-1}-t_{n-2}
=\cdots=h.
$$

定义 \(m\) 阶后向差分：

$$
\nabla^m x_n
=
\sum_{j=0}^{m}
(-1)^j\binom{m}{j}x_{n-j}.
$$

### 7.1 直接用 Taylor 展开证明

在 \(t_n\) 处展开历史值：

$$
x_{n-j}
=
\sum_{\ell=0}^{m}
\frac{(-jh)^\ell}{\ell!}x^{(\ell)}(t_n)
+O(h^{m+1}).
$$

代入 \(\nabla^m x_n\)：

$$
\nabla^m x_n
=
\sum_{\ell=0}^{m}
\frac{(-h)^\ell}{\ell!}
x^{(\ell)}(t_n)
\sum_{j=0}^{m}
(-1)^j\binom{m}{j}j^\ell
+O(h^{m+1}).
$$

二项式差分恒等式给出：

$$
\sum_{j=0}^{m}
(-1)^j\binom{m}{j}j^\ell=0,
\qquad \ell<m,
$$

而

$$
\sum_{j=0}^{m}
(-1)^j\binom{m}{j}j^m
=(-1)^m m!.
$$

因此：

$$
\nabla^m x_n
=
h^m x^{(m)}(t_n)+O(h^{m+1}).
$$

所以：

$$
\boxed{
x^{(m)}(t_n)
\approx
\frac{\nabla^m x_n}{h^m}
}.
$$

前三阶为：

$$
\nabla x_n=x_n-x_{n-1},
$$

$$
\nabla^2x_n=x_n-2x_{n-1}+x_{n-2},
$$

$$
\nabla^3x_n
=x_n-3x_{n-1}+3x_{n-2}-x_{n-3}.
$$

### 7.2 与 divided difference 的关系

等步长时：

$$
[t_n,t_{n-1},\dots,t_{n-m}]x
=
\frac{\nabla^m x_n}{m!h^m}.
$$

又因为 \(m\) 阶插值多项式满足：

$$
P_m^{(m)}(t)
=
m![t_n,t_{n-1},\dots,t_{n-m}]x,
$$

所以同样得到：

$$
P_m^{(m)}(t)
=
\frac{\nabla^m x_n}{h^m}.
$$

## 8. 变步长下的多次后向微分

给定 \(m+1\) 个实际时间节点：

$$
t_0,t_1,\dots,t_m,
$$

递归定义 divided difference：

$$
[t_i]x=x_i,
$$

$$
[t_i,\dots,t_{i+m}]x
=
\frac{
[t_{i+1},\dots,t_{i+m}]x
-
[t_i,\dots,t_{i+m-1}]x
}{
t_{i+m}-t_i
}.
$$

于是：

$$
m![t_0,t_1,\dots,t_m]x
=
x^{(m)}(\xi)
$$

其中 \(\xi\) 位于节点区间内，因此可用：

$$
\boxed{
x^{(m)}
\approx
m![t_0,t_1,\dots,t_m]x
}.
$$

如果需要估计指定点 \(t_\ast\) 处的 \(r\) 阶导数，则使用：

$$
P_m(t)=\sum_{j=0}^{m}L_j(t)x_j,
$$

$$
\boxed{
\widehat{x^{(r)}(t_\ast)}
=
\sum_{j=0}^{m}L_j^{(r)}(t_\ast)x_j
},
\qquad r\le m.
$$

这里不能再使用等步长的固定组合 \(\nabla^m x_n\)。

### 8.1 二阶 divided difference

$$
D_1^{(n)}
=
\frac{x_n-x_{n-1}}{t_n-t_{n-1}},
\qquad
D_1^{(n-1)}
=
\frac{x_{n-1}-x_{n-2}}{t_{n-1}-t_{n-2}},
$$

$$
D_2^{(n)}
=
\frac{D_1^{(n)}-D_1^{(n-1)}}{t_n-t_{n-2}},
\qquad
x''\approx2D_2^{(n)}.
$$

### 8.2 非等步长例子

取：

$$
t_{n-2}=-1.5,\qquad
t_{n-1}=-0.5,\qquad
t_n=0,
$$

以及 \(x(t)=t^2\)，则：

$$
x_{n-2}=2.25,\qquad
x_{n-1}=0.25,\qquad
x_n=0.
$$

因此：

$$
D_1^{(n)}=-0.5,\qquad
D_1^{(n-1)}=-2,\qquad
D_2^{(n)}=1,
$$

从而：

$$
2D_2^{(n)}=2=x''(t_n).
$$

## 9. PLTE、步长控制与接受/拒绝

候选步长 \(H\) 的控制流程是：

1. 选择候选步长 \(H\)；
2. 用变系数 Gear/BDF 求解 \(x_{n+1}\)；
3. 用 predictor-corrector 差值或 divided difference 估计误差；
4. 超过容许误差则拒绝本步并减小 \(H\)；
5. 误差合格则接受本步并更新历史。

若：

$$
err(H)\propto H^{p+1},
$$

这个比例关系是在步长比变化不剧烈时的局部近似；步长比大幅变化时，误差系数 \(C_{p+1}(r_n,r_{n-1},\dots)\) 也会同时变化。

则：

$$
H_{\mathrm{new}}
=
sH\left(\frac{tol}{err}\right)^{1/(p+1)},
\qquad s<1.
$$

## 10. 启动、拒绝和阶数切换

Gear \(k\) 阶公式需要足够的历史点，不能一开始就直接使用高阶公式。

一个简单启动流程是：

1. 用 Gear 1 / BE 从 \(t_0\) 算到 \(t_1\)；
2. 历史点足够后尝试 Gear 2；
3. 再积累历史点，才尝试 Gear 3、Gear 4；
4. 若高阶方法误差过大或 Newton 难以收敛，降低阶数；
5. 若历史数据光滑且误差明显低于容许值，才考虑升阶。

拒绝一步时，不能把试算得到的 \(x_{n+1}\) 写入正式历史。应该：

1. 丢弃本次试算；
2. 重新选择更小的 \(H\)；
3. 保留最近一个已接受点和旧历史；
4. 用新步长重新生成变系数公式。

## 11. 面向 SPICE 的一次变步长 Gear 步骤

对线性 DAE：

$$
Gx(t)+D\dot{x}(t)=s(t),
$$

若当前使用变系数 BDF：

$$
\dot{x}_{n+1}
\approx
\frac1H\sum_{j=0}^{k}d_jx_{n+1-j},
$$

其中 \(d_j\) 由真实时间节点生成，则：

$$
\left(G+\frac{d_0}{H}D\right)x_{n+1}
=s_{n+1}
-\frac{D}{H}
\sum_{j=1}^{k}d_jx_{n+1-j}.
$$

非线性电路中，\(G\) 和器件 Jacobian 依赖当前 Newton 工作点，但历史右端项在本步内按已接受历史固定。

一次完整流程可以概括为：

1. 从历史时间点计算候选步长 \(H\)；
2. 生成 \(t_{n+1}=t_n+H\)；
3. 根据 \(t_{n+1},t_n,\dots\) 生成变系数 BDF；
4. 用历史外推得到 Newton 初值；
5. 组装 MNA 残差和 Jacobian；
6. Newton 收敛后得到候选 \(x_{n+1}\)；
7. 用 predictor-corrector 差值或 divided difference 估计误差；
8. 接受或拒绝本步；
9. 只有接受后才更新历史队列；
10. 根据误差决定下一步步长和阶数。

原书第 5.5 节明确指出，Gear 方法还需要自动选择阶数、步长以及计算过去时刻的值；这些正是本节和后续实现需要补上的部分。
