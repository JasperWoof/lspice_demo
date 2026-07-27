# 重排 A 的有界性证明尝试

这份笔记只证明一个构造：

```text
在 fundamental MC 坐标下，
把方程从 [F_gE; F_gg; F_E] 重排成 [F_E; F_gg; F_gE]，
然后使用普通 fixed-point homotopy：

    H(y,t)=t \widetilde F(y)+(1-t)(y-y^0)

也就是辅助矩阵 A=I。
```

目标是模仿
**A Fixed-Point Homotopy Method for Solving Modified Nodal Equations**
的证明思路，证明：

$$
H(y,t)=0,\quad 0\le t<1
\quad\Longrightarrow\quad
y \text{ 有界}.
$$

## 1. MC 坐标和重排后的方程

在 fundamental MC 坐标中，未知量写成：

$$
y=
\begin{bmatrix}
u_E\\
u_g\\
i
\end{bmatrix}.
$$

其中：

```text
u_E：独立电压源树支路电压
u_g：其余 g 支路相关电压
i：独立电压源支路电流
```

原来的 MC 方程可以按块写成：

$$
F_{gE}(u,i)
=
D_{gE}g(D_g^Tu)+i+J_E,
$$

$$
F_{gg}(u)
=
D_{gg}g(D_g^Tu)+J_g,
$$

$$
F_E(u_E)
=
u_E-E.
$$

这里：

```text
F_gE：
    电压源树支路对应的 cut-set KCL 行，里面直接含有 +i。

F_gg：
    其余 g 支路 cut-set KCL 行，主要靠 passivity 控制 u_g。

F_E：
    独立电压源约束行。
```

Matlab/SFU 风格的重排，就是把 \(F_{gE}\) 和 \(F_E\) 对调：

$$
\widetilde F(y)
=
\begin{bmatrix}
F_E\\
F_{gg}\\
F_{gE}
\end{bmatrix}.
$$

于是 fixed-point homotopy 取：

$$
H(y,t)
=
t\widetilde F(y)
+(1-t)(y-y^0),
\qquad
0\le t<1.
$$

展开成三个块：

$$
H_E
=
t(u_E-E)
+(1-t)(u_E-u_E^0),
$$

$$
H_g
=
t\left[D_{gg}g(D_g^Tu)+J_g\right]
+(1-t)(u_g-u_g^0),
$$

$$
H_i
=
t\left[D_{gE}g(D_g^Tu)+i+J_E\right]
+(1-t)(i-i^0).
$$

证明的目标就是：

```text
H_E=0, H_g=0, H_i=0
    -> u_E 有界
    -> u_g 有界
    -> i 有界
```

## 2. 假设

沿用 FP homotopy 论文里的基本条件：

```text
1. g Lipschitz 连续。
2. g 满足 uniform passivity。
3. MC 坐标是 fundamental MC 坐标，使得 D_g^T u 至少包含 u_g 这一块。
4. E, J_E, J_g, y^0 都是有限常量。
```

uniform passivity 的作用是给 \(u_g\) 提供正的二次控制。粗略地说，
在 \(u_E\) 已经有界时，可以得到类似论文 Lemma 6 的估计：

$$
u_g^T D_{gg}g(D_g^Tu)
\ge
\gamma\|u_g\|^2
-C_a\|u_g\|
-C_b,
$$

其中 \(\gamma>0\)，\(C_a,C_b\) 是有限常数。

这一步和原论文中的思路一致：

```text
passivity 给出正二次项；
u_E、参考点、源项和 Lipschitz 上界只贡献线性/常数扰动。
```

## 3. 证明 \(u_E\) 有界

由：

$$
H_E=0
$$

得到：

$$
t(u_E-E)+(1-t)(u_E-u_E^0)=0.
$$

整理：

$$
u_E=tE+(1-t)u_E^0.
$$

因为 \(0\le t<1\)，所以：

$$
\|u_E\|
\le
\|E\|+\|u_E^0\|.
$$

因此 \(u_E\) 有界。

这一步是重排构造的关键：电压源约束行被放到 \(u_E\) 对应的
homotopy 块里，所以普通 FP 的 \(A=I\) 就能直接控制 \(u_E\)。

## 4. 证明 \(u_g\) 有界

现在考虑：

$$
H_g=0.
$$

也就是：

$$
t\left[D_{gg}g(D_g^Tu)+J_g\right]
+(1-t)(u_g-u_g^0)=0.
$$

用 \(u_g^T\) 左乘：

$$
u_g^T H_g
=
t u_g^T D_{gg}g(D_g^Tu)
+t u_g^T J_g
+(1-t)u_g^T(u_g-u_g^0).
$$

由 passivity 估计：

$$
u_g^T D_{gg}g(D_g^Tu)
\ge
\gamma\|u_g\|^2
-C_a\|u_g\|
-C_b.
$$

源项满足：

$$
u_g^T J_g
\ge
-\|u_g\|\|J_g\|.
$$

辅助项满足：

$$
u_g^T(u_g-u_g^0)
=
\|u_g\|^2-u_g^T u_g^0
\ge
\|u_g\|^2-\|u_g\|\|u_g^0\|.
$$

合并得到：

$$
u_g^T H_g
\ge
\left[t\gamma+(1-t)\right]\|u_g\|^2
-C_1\|u_g\|
-C_2,
$$

其中 \(C_1,C_2\) 是有限常数。

由于：

$$
t\gamma+(1-t)
\ge
\min(\gamma,1)>0,
\qquad 0\le t<1,
$$

所以当 \(\|u_g\|\) 足够大时，右边会变成正数：

$$
u_g^T H_g>0.
$$

但如果 \(H_g=0\)，左边必须是：

$$
u_g^T H_g=0.
$$

矛盾。

因此 \(\|u_g\|\) 不可能无界，\(u_g\) 有界。

这一步同时覆盖两种情况：

```text
t 接近 0：
    辅助项 (1-t)||u_g||² 控制 u_g。

t 接近 1：
    passivity 项 tγ||u_g||² 控制 u_g。
```

## 5. 证明 \(i\) 有界

最后考虑：

$$
H_i=0.
$$

也就是：

$$
t\left[D_{gE}g(D_g^Tu)+i+J_E\right]
+(1-t)(i-i^0)=0.
$$

展开：

$$
i
+tD_{gE}g(D_g^Tu)
+tJ_E
-(1-t)i^0
=0.
$$

所以：

$$
i
=
(1-t)i^0
-tD_{gE}g(D_g^Tu)
-tJ_E.
$$

前面已经证明 \(u_E\) 和 \(u_g\) 有界，所以：

$$
u=
\begin{bmatrix}
u_E\\
u_g
\end{bmatrix}
$$

有界。

因为 \(g\) Lipschitz 连续，所以 \(g(D_g^Tu)\) 也有界。

于是右边所有项都有界，因此 \(i\) 有界。

## 6. 结论

综上，如果：

$$
H(y,t)=0,\qquad 0\le t<1,
$$

那么：

```text
H_E=0  -> u_E 有界
H_g=0  -> u_g 有界
H_i=0  -> i 有界
```

因此：

$$
y=
\begin{bmatrix}
u_E\\
u_g\\
i
\end{bmatrix}
$$

有界。

也就是说，在 fundamental MC 坐标下，把方程从：

$$
\begin{bmatrix}
F_{gE}\\
F_{gg}\\
F_E
\end{bmatrix}
$$

重排成：

$$
\begin{bmatrix}
F_E\\
F_{gg}\\
F_{gE}
\end{bmatrix}
$$

并取 \(A=I\) 的 fixed-point homotopy，可以用和 FP homotopy
论文类似的思路证明解曲线在 \(0\le t<1\) 上有界。

这个证明中，重排的作用非常明确：

```text
电压源约束 F_E 被放到 u_E 的 homotopy 块里，
所以 H_E=0 直接控制 u_E；

含电压源电流 i 的 KCL 行 F_gE 被放到 i 的 homotopy 块里，
所以 H_i=0 在 u 有界后直接控制 i。
```

这就是重排版 \(A=I\) 能闭合有界性证明的核心。

