# Homotopy 学习笔记：按 Yamamura 1999 论文推导

这份笔记的目标不是把 homotopy 相关概念都罗列一遍，而是跟着论文
**A Fixed-Point Homotopy Method for Solving Modified Nodal Equations**
的思路，把作者为什么这样构造算法、为什么这样能保证收敛理出一条完整链条。

论文要解决的问题可以压缩成一句话：

$$
\text{标准 FP homotopy 在 SPICE 的 MN 方程上不保证收敛；把 }A
\text{ 的电压源电流块改成负号后，可以证明全局收敛。}
$$

这里的关键不是“homotopy 是什么”，而是：

```text
SPICE 方程为什么是这种结构
    ↓
标准 FP homotopy 为什么不够
    ↓
修改后的 A 为什么正好适配 MN 方程
    ↓
全局收敛证明到底证明了什么
    ↓
算法上怎样跟踪这条曲线
```

## 1. 作者从什么实际困难出发

SPICE 类电路仿真器做 DC operating point 时，最终要求解非线性方程：

$$
f(x)=0.
$$

普通 Newton-Raphson 在当前点线性化：

$$
Df(x^{(k)})\Delta x=-f(x^{(k)}),
\qquad
x^{(k+1)}=x^{(k)}+\Delta x.
$$

Newton 的问题是局部性强：初值不好、强非线性、Jacobian 病态、多工作点和正反馈都会导致发散或收敛到不希望的工作点。

Homotopy 的想法是把原问题嵌入到一族问题中：

$$
h(x,t)=0,\qquad t\in[0,1],
$$

其中 \(t=0\) 是容易问题，\(t=1\) 是原问题。算法从已知的 \((x^0,0)\) 出发，沿解曲线走到 \(t=1\)。

但是论文不是泛泛讲 homotopy。它关心的是 SPICE 实际使用的 **modified nodal equation，MN 方程**。标准 fixed-point homotopy 是 HOMPACK 的默认形式，但作者指出它对 MN 方程不保证全局收敛，实际中也会失败。

## 2. 先把电路写成 MN 方程

论文假设电路由广义 VCCS 和独立源组成。很多 DC 半导体器件模型都可以放进广义 VCCS：

```text
支路电压 vb
    ↓ g(·)
支路电流 ib
```

例如二极管、电阻、BJT 的 Ebers-Moll 支路关系都可以被 \(g\) 描述。

令：

$$
x=
\begin{bmatrix}
v\\
i
\end{bmatrix},
\qquad
v\in\mathbb R^N,\quad i\in\mathbb R^M.
$$

其中 \(v\) 是节点电压，\(i\) 是独立电压源支路电流。MN 方程写成：

$$
f(x)=H_1g(H_1^Tx)+H_2x+\sigma=0.
$$

论文中的矩阵是：

$$
H_1=
\begin{bmatrix}
D_g\\
0
\end{bmatrix},
\qquad
H_2=
\begin{bmatrix}
0&D_E\\
D_E^T&0
\end{bmatrix},
\qquad
\sigma=
\begin{bmatrix}
J\\
-E
\end{bmatrix}.
$$

代入后得到两组方程：

$$
f_g(x)=D_gg(D_g^Tv)+D_Ei+J=0,
$$

$$
f_E(v)=D_E^Tv-E=0.
$$

这两行分别是：

```text
f_g = 0：节点 KCL。VCCS 支路电流、独立电压源支路电流、独立电流源一起平衡。
f_E = 0：独立电压源约束。电压源两端节点电压差必须等于 E。
```

这个形式很重要，因为 \(i\) 不是普通“物理状态变量”，而是为了处理独立电压源引入的支路电流未知量。后面 \(A\) 的符号修改正是发生在这个 \(i\) 块上。

## 3. 作者为什么还要引入 MC 方程

论文第 II 节先讲 MN equation，又讲 modified cut-set equation，容易让人误以为作者换了一个问题。实际上 MC 不是新问题，而是同一个电路方程的另一套坐标。

```text
MN 方程是 SPICE 真正在解的方程。
MC 方程和 MN 方程等价。
fundamental MC 方程形式更简单，方便证明全局收敛。
```

这一节最容易乱，因为论文会复用 \(D_g,D_E,J\)。为了学习时不绕晕，先人为区分两套符号：

```text
MN 坐标中的量：
    v, D_g^N, D_E^N, J^N

MC 坐标中的量：
    u, D_g^C, D_E^C, J^C
```

其中上标 \(N\) 表示 nodal，也就是 MN 方程里的矩阵；上标 \(C\) 表示 cut-set，也就是变量变换后的 MC 方程里的矩阵。论文后面为了简洁，会把 \(D_g^C,D_E^C,J^C\) 又重新写成 \(D_g,D_E,J\)。这正是阅读时容易混乱的地方。

### 3.1 两类电压变量

MN 方程里的 \(v\) 是节点对地电压：

```text
v_k = 第 k 个非参考节点相对地的电压
```

MC 方程里的 \(u\) 是树支路电压：

```text
u_k = 第 k 条树支路两端的电压差
```

所以 \(u\) 不是对地电压。若某条树支路连接节点 \(a\) 和节点 \(b\)，方向取 \(a\to b\)，则：

$$
u_k=v_a-v_b.
$$

只有当 \(b\) 正好是地时，\(u_k\) 才等于某个节点对地电压。一般情况下，它只是两节点之间的电压差。

若树的约化关联矩阵是 \(T\)，则：

$$
u=T^Tv.
$$

因为 \(T\) 非奇异，可以在 \(v\) 和 \(u\) 之间互相转换：

$$
v=(T^{-1})^Tu.
$$

这说明 MC 只是换变量，不改变电路本身。

### 3.2 从 MN KCL 变成 MC KCL

MN 方程的 KCL 行是：

$$
D_g^N g\left((D_g^N)^Tv\right)+D_E^N i+J^N=0.
$$

这里：

```text
(D_g^N)^T v：
    从节点电压 v 算所有 g 类型支路的支路电压。

g((D_g^N)^T v)：
    用器件函数算所有 g 类型支路电流。

D_g^N g((D_g^N)^T v)：
    把这些 g 支路电流放回节点 KCL。

D_E^N i：
    把独立电压源支路电流放回节点 KCL。
```

把 \(v=(T^{-1})^Tu\) 代入：

$$
(D_g^N)^Tv
=(D_g^N)^T(T^{-1})^Tu
=\left(T^{-1}D_g^N\right)^Tu.
$$

再把 KCL 行左乘 \(T^{-1}\)：

$$
T^{-1}D_g^N
g\left(\left(T^{-1}D_g^N\right)^Tu\right)
+T^{-1}D_E^N i
+T^{-1}J^N
=0.
$$

现在定义 MC 坐标下的矩阵：

$$
D_g^C=T^{-1}D_g^N,
\qquad
D_E^C=T^{-1}D_E^N,
\qquad
J^C=T^{-1}J^N.
$$

于是上式变成：

$$
D_g^C g\left((D_g^C)^Tu\right)+D_E^C i+J^C=0.
$$

这就是 MC 方程中的 KCL。它不是节点 KCL，而是 fundamental cut-set KCL：

```text
每一行对应一条树支路的 fundamental cut-set。
这一行说：穿过这个 cut-set 的支路电流代数和为 0。
```

所以换成 \(u\) 以后，约束没有丢：

```text
(D_g^C)^T u：
    用树支路电压表达所有 g 支路电压，相当于把 KVL 关系内嵌进来。

D_g^C g((D_g^C)^T u)+D_E^C i+J^C=0：
    对 fundamental cut-set 写 KCL。
```

### 3.3 选 fundamental tree 后的特殊分块

作者进一步选一棵特殊的树：这棵树包含所有独立电压源支路。这个选择是合法的，因为论文假设电路中不存在只由独立电压源组成的回路。

选完树之后，作者重排树支路顺序：

```text
前 M 条树支路：独立电压源支路
后 N-M 条树支路：其他 g 类型树支路
```

于是：

$$
u=
\begin{bmatrix}
u_E\\
u_g
\end{bmatrix}
$$

其中：

```text
u_E：独立电压源支路的两端电压差。
u_g：其他树支路的两端电压差。
```

因为 \(u_E\) 已经直接就是电压源两端电压，所以电压源约束是：

$$
u_E-E=0.
$$

这不是说电压源一端接地。若某个电压源接在节点 \(a\) 和节点 \(b\) 之间，那么对应分量就是：

$$
u_E=v_a-v_b=E.
$$

只有当 \(b\) 是地时，才退化成 \(v_a=E\)。

在这套 fundamental MC 坐标里，电压源矩阵变成一个选择矩阵：

$$
D_E^C=
\begin{bmatrix}
1_M\\
0
\end{bmatrix}.
$$

因为：

$$
(D_E^C)^Tu
=
\begin{bmatrix}
1_M&0
\end{bmatrix}
\begin{bmatrix}
u_E\\
u_g
\end{bmatrix}
=u_E.
$$

所以：

$$
(D_E^C)^Tu-E=0
\quad\Longleftrightarrow\quad
u_E-E=0.
$$

这就是 \(D_E^C=[1_M;0]\) 的含义：从 \(u\) 里取出前 \(M\) 个电压源支路电压。它不是对地假设。

同理，把 MC 坐标下的 \(D_g^C\) 按树支路行分成两块：

$$
D_g^C=
\begin{bmatrix}
D_{gE}\\
D_{gg}
\end{bmatrix}.
$$

如果再按 \(g\) 类型支路的列分块，可以写成：

$$
D_g^C
=
\begin{bmatrix}
0&D_{glE}\\
1_{N-M}&D_{glg}
\end{bmatrix}.
$$

这个式子可以直接从 \(D_g^C=T^{-1}D_g^N\) 乘出来。

因为 fundamental tree 的列按下面顺序排：

```text
前 M 列：独立电压源树支路
后 N-M 列：树里的 g 支路
```

所以树矩阵可以写成：

$$
T=
\begin{bmatrix}
D_E^N&D_{gT}^N
\end{bmatrix},
$$

其中 \(D_{gT}^N\) 表示“被选进树里的 \(g\) 支路”在 MN 坐标下的关联矩阵。

把 \(T^{-1}\) 按行分块：

$$
T^{-1}=
\begin{bmatrix}
T_E\\
T_g
\end{bmatrix},
$$

其中 \(T_E\) 对应 \(u_E\) 那 \(M\) 行，\(T_g\) 对应 \(u_g\) 那 \(N-M\) 行。

由：

$$
T^{-1}T=I_N
$$

得到：

$$
\begin{bmatrix}
T_E\\
T_g
\end{bmatrix}
\begin{bmatrix}
D_E^N&D_{gT}^N
\end{bmatrix}
=
\begin{bmatrix}
1_M&0\\
0&1_{N-M}
\end{bmatrix}.
$$

也就是：

$$
T_E D_E^N=1_M,
\qquad
T_E D_{gT}^N=0,
$$

$$
T_g D_E^N=0,
\qquad
T_g D_{gT}^N=1_{N-M}.
$$

再把所有 \(g\) 类型支路按列分成：

$$
D_g^N=
\begin{bmatrix}
D_{gT}^N&D_{gL}^N
\end{bmatrix},
$$

其中：

```text
D_{gT}^N：树里的 g 支路。
D_{gL}^N：非树的 g 支路，也叫 link / chord。
```

代入 \(D_g^C=T^{-1}D_g^N\)：

$$
D_g^C
=
\begin{bmatrix}
T_E\\
T_g
\end{bmatrix}
\begin{bmatrix}
D_{gT}^N&D_{gL}^N
\end{bmatrix}
=
\begin{bmatrix}
T_E D_{gT}^N&T_E D_{gL}^N\\
T_g D_{gT}^N&T_g D_{gL}^N
\end{bmatrix}.
$$

利用刚才由 \(T^{-1}T=I_N\) 得到的关系：

$$
T_E D_{gT}^N=0,
\qquad
T_g D_{gT}^N=1_{N-M},
$$

于是：

$$
D_g^C
=
\begin{bmatrix}
0&T_E D_{gL}^N\\
1_{N-M}&T_g D_{gL}^N
\end{bmatrix}.
$$

最后定义：

$$
D_{glE}=T_E D_{gL}^N,
\qquad
D_{glg}=T_g D_{gL}^N,
$$

就得到论文里的：

$$
D_g^C
=
\begin{bmatrix}
0&D_{glE}\\
1_{N-M}&D_{glg}
\end{bmatrix}.
$$

上面的推导说明这个块矩阵是合法的；还有一个更直观的看法是：转置后乘 \(u\)。

因为：

$$
(D_g^C)^Tu
$$

表示“所有 \(g\) 类型支路的支路电压”。由：

$$
D_g^C
=
\begin{bmatrix}
0&D_{glE}\\
1_{N-M}&D_{glg}
\end{bmatrix}
$$

可得：

$$
(D_g^C)^T
=
\begin{bmatrix}
0&1_{N-M}\\
D_{glE}^T&D_{glg}^T
\end{bmatrix}.
$$

乘上：

$$
u=
\begin{bmatrix}
u_E\\
u_g
\end{bmatrix},
$$

得到：

$$
(D_g^C)^Tu
=
\begin{bmatrix}
u_g\\
D_{glE}^Tu_E+D_{glg}^Tu_g
\end{bmatrix}.
$$

这就能直接看出每个块的意义：

```text
上半部分 u_g：
    对应树里的 g 支路。
    这些支路本来就是树支路，所以它们的支路电压就是 u_g。
    因此和 u_E 的系数是 0，和 u_g 的系数是 I_{N-M}。

下半部分 D_glE^T u_E + D_glg^T u_g：
    对应非树的 g 支路。
    非树支路电压不是某一个 u 分量，而是由树上的路径电压组合出来。
    这个组合可能经过电压源树支路 u_E，也可能经过 g 树支路 u_g。
```

所以代数推导和直觉解释对应得上：

```text
0 和 I_{N-M}：
    来自树里的 g 支路就是 u_g 本身。

D_glE 和 D_glg：
    描述树外 g 支路的电压如何由树内支路电压组合出来。
```

所以这张块矩阵可以这样读：

```text
                 树里的 g 支路       非树 g 支路
              ┌───────────────┬───────────────┐
u_E 对应行     │       0       │     D_glE     │
              ├───────────────┼───────────────┤
u_g 对应行     │   1_{N-M}     │     D_glg     │
              └───────────────┴───────────────┘
```

左下角是 \(1_{N-M}\)，意思是：

```text
被选进树里的 g 支路，它们的支路电压就是 u_g。
```

右边的 \(D_{glE},D_{glg}\) 描述的是非树 \(g\) 支路的支路电压如何由树支路电压组合出来。

### 3.4 两种支路电流不要混

在 MC 方程里有两种电流：

$$
i_b^{(g)}=g(u_b^{(g)})
$$

是 \(g\) 类型支路电流；而论文里的 \(i\) 是独立电压源支路电流。更准确地说，它是 \(i_E\)，只是论文简写成 \(i\)。

因为 \(u\) 只包含树支路电压，而 \(g\) 类型支路包括树支路和非树支路，所以要先算所有 \(g\) 支路的支路电压：

$$
u_b^{(g)}=(D_g^C)^Tu.
$$

然后才用器件函数算电流：

$$
i_b^{(g)}=g(u_b^{(g)})=g\left((D_g^C)^Tu\right).
$$

这里也要区分 \(u_g\) 和 \(u_b^{(g)}\)：

```text
u_g：
    树里面那些 g 支路的树支路电压，是 u 的一部分。

u_b^{(g)}：
    所有 g 类型支路的支路电压，包括树支路和非树支路。
```

### 3.5 fundamental MC 方程如何得到

把上面的分块先统一列出来：

$$
D_g^C=
\begin{bmatrix}
0&D_{glE}\\
1_{N-M}&D_{glg}
\end{bmatrix},
\qquad
D_E^C=
\begin{bmatrix}
1_M\\
0
\end{bmatrix},
\qquad
J^C=
\begin{bmatrix}
J_E\\
J_g
\end{bmatrix}.
$$

同时：

$$
u=
\begin{bmatrix}
u_E\\
u_g
\end{bmatrix}.
$$

MC KCL 的整体形式是：

$$
D_g^C g\left((D_g^C)^Tu\right)+D_E^C i+J^C=0.
$$

把所有分块矩阵代进去，就是：

$$
\begin{bmatrix}
0&D_{glE}\\
1_{N-M}&D_{glg}
\end{bmatrix}
g\left(
\begin{bmatrix}
0&1_{N-M}\\
D_{glE}^T&D_{glg}^T
\end{bmatrix}
\begin{bmatrix}
u_E\\
u_g
\end{bmatrix}
\right)
+
\begin{bmatrix}
1_M\\
0
\end{bmatrix}
i
+
\begin{bmatrix}
J_E\\
J_g
\end{bmatrix}
=0.
$$

也可以先把 \(g\) 的输入写出来：

$$
(D_g^C)^Tu
=
\begin{bmatrix}
u_g\\
D_{glE}^Tu_E+D_{glg}^Tu_g
\end{bmatrix}.
$$

因此大式子等价于：

$$
\begin{bmatrix}
0&D_{glE}\\
1_{N-M}&D_{glg}
\end{bmatrix}
g\left(
\begin{bmatrix}
u_g\\
D_{glE}^Tu_E+D_{glg}^Tu_g
\end{bmatrix}
\right)
+
\begin{bmatrix}
i\\
0
\end{bmatrix}
+
\begin{bmatrix}
J_E\\
J_g
\end{bmatrix}
=0.
$$

这个式子就是 fundamental MC 的 KCL 总式。若把第一、第二块行拆开，就是：

$$
D_g^C g\left((D_g^C)^Tu\right)+D_E^C i+J^C
=
\begin{bmatrix}
D_{gE}g\left((D_g^C)^Tu\right)+i+J_E\\
D_{gg}g\left((D_g^C)^Tu\right)+J_g
\end{bmatrix}
=0.
$$

因此 fundamental MC 方程可以写成：

$$
f_{gE}(x)=D_{gE}g\left((D_g^C)^Tu\right)+i+J_E=0,
$$

$$
f_{gg}(u)=D_{gg}g\left((D_g^C)^Tu\right)+J_g=0,
$$

$$
f_E(u_E)=u_E-E=0.
$$

其中第一行里的 \(i\) 是独立电压源支路电流，和 \(g((D_g^C)^Tu)\) 不是同一个东西。

第一行表示与电压源树支路相关的 cut-set KCL：

```text
g 支路电流贡献 + 电压源支路电流 + 电流源贡献 = 0
```

第二行没有 \(i\)，因为它对应的是其他 g 树支路的 cut-set KCL：

```text
g 支路电流贡献 + 电流源贡献 = 0
```

这一步的意义是把变量拆成三类：

```text
u_E：独立电压源支路电压，已经被电压源方程固定为 E。
i：独立电压源支路电流，是 MNA/MC 为电压源引入的额外未知量。
u_g：其他树支路电压。
```

证明时作者会分别估计 \(u_E\)、\(i\)、\(u_g\) 不会跑到无穷远。这样比直接在原始 \(v,i\) 坐标里证明更容易。

从下一节开始，为了和论文公式保持一致，笔记也会省略上标，把 MC 坐标里的 \(D_g^C,D_E^C,J^C\) 写回 \(D_g,D_E,J\)。读到后面时只要记住：**第 III/IV 节证明里出现的 fundamental MC 方程，使用的是 MC 坐标里的矩阵，不是最初 MN 坐标里的矩阵。**

## 4. 作者先回顾一般 FP homotopy

对原方程：

$$
f(x)=0,
$$

先构造一个容易求的辅助方程：

$$
f^0(x)=0,
$$

并且它有已知解 \(x^0\)。然后定义：

$$
h(x,t)=tf(x)+(1-t)f^0(x).
$$

当 \(t=0\) 时：

$$
h(x,0)=f^0(x)=0,
$$

当 \(t=1\) 时：

$$
h(x,1)=f(x)=0.
$$

Fixed-point homotopy 选择：

$$
f^0(x)=A(x-x^0),
$$

其中 \(A\) 非奇异。因此：

$$
h(x,t)=tf(x)+(1-t)A(x-x^0).
$$

在 \(t=0\)：

$$
A(x-x^0)=0.
$$

因为 \(A\) 非奇异，唯一解就是 \(x^0\)。

## 5. 全局收敛需要证明什么

对 \(n\) 个方程、\(n+1\) 个未知量 \((x,t)\)，解集在正则条件下是一条或多条一维曲线。算法希望从 \((x^0,0)\) 出发，沿曲线走到 \(t=1\)。

论文引用的全局收敛条件是：

```text
1. x0 是辅助方程 f0(x)=0 的唯一解。
2. 从 (x0,0) 出发的解曲线不会回到同一个点。
3. 存在 r>0，使得当 ||x|| >= r 且 t∈[0,1) 时，h(x,t) != 0。
```

第 3 条是最关键的。它说解曲线在 \(t<1\) 的区域内不会撞到一个足够大的球面边界，也就是不会在还没到 \(t=1\) 前逃到无穷远。

对 FP homotopy，前两条自动成立。所以论文真正要证明的是：

$$
\exists r>0,\quad
\|x\|\ge r,\quad t\in[0,1)
\Longrightarrow
h(x,t)\ne0.
$$

换句话说，作者的全局收敛证明不是证明每一步 Newton 校正都无条件成功，而是证明要跟踪的那条 homotopy 曲线不会丢到无穷远，因而必须到达 \(t=1\) 超平面。

## 6. 标准 FP homotopy 在 MN 方程上的写法

若使用一般教材或 HOMPACK 默认的标准选择：

$$
A_{\mathrm{std}}=
\begin{bmatrix}
1_N&0\\
0&1_M
\end{bmatrix},
$$

则辅助方程是：

$$
v-v^0=0,\qquad i-i^0=0.
$$

这个选择看起来最自然，但论文指出它对 MN 方程经常失败，也没有全局收敛证明。

作者提出的修改极小：

$$
A_{\mathrm{mod}}=
\begin{bmatrix}
1_N&0\\
0&-1_M
\end{bmatrix}.
$$

也就是说：

```text
节点电压 v 块：仍然用正号。
电压源支路电流 i 块：改成负号。
```

于是 MN 方程上的 homotopy 变成：

$$
h_g(x,t)
=t\left[D_gg(D_g^Tv)+D_Ei+J\right]
+(1-t)(v-v^0),
$$

$$
h_E(x,t)
=t(D_E^Tv-E)
-(1-t)(i-i^0).
$$

注意第二行的负号。它来自 \(A_{\mathrm{mod}}\) 的 \(-1_M\) 块。

当 \(t=0\)：

$$
h_g=v-v^0=0,
\qquad
h_E=-(i-i^0)=0.
$$

仍然唯一得到 \(x=x^0\)。当 \(t=1\)，两行恢复原始 MN 方程。

所以修改 \(A\) 不会改变起点和终点，只改变中间 homotopy 曲线的几何性质。

## 7. 为什么负号有用：从证明结构看

### 7.1 证明前先看 cut-set KCL

第 3 节已经把 MN 方程变成了 fundamental MC 方程。这里再把它和后面的证明接起来：MC 方程的行不是原来的节点 KCL，而是由树支路定义的 cut-set KCL。

先说 cut-set。给一组节点 \(S\)，把 \(S\) 看成一个“大节点”，\(S\) 外面看成另一个区域。跨过 \(S\) 和外部边界的所有支路组成一个 cut-set。对 \(S\) 里所有节点 KCL 相加，内部支路一正一负抵消，只剩边界支路，所以得到：

$$
\sum_{b\in \delta(S)} \pm i_b=0.
$$

这就是 cut-set KCL。选哪一边做 \(S\) 都可以，只是整体差一个负号。

更直观地说，就是：

```text
把 S 里面所有节点临时看成一个“大节点”。
S 内部的支路都变成这个大节点的内部支路，KCL 相加时会抵消。
只有从 S 跨到 S 外部的支路还留在边界上。
所以 cut-set KCL 就是这个“大节点”的 KCL。
```

对一棵树来说，删掉第 \(k\) 条树支路，树会断成两块。取其中一块作为 \(S_k\)，它的边界支路就是第 \(k\) 条树支路对应的 fundamental cut-set。于是：

```text
节点 KCL：
    对单个节点写 KCL。

fundamental cut-set KCL：
    对删掉某条树支路后得到的一整块节点写 KCL。
```

现在从矩阵角度看为什么左乘 \(T^{-1}\) 会得到 cut-set KCL。

把完整的支路约化关联矩阵按列分成：

$$
D^N=
\begin{bmatrix}
D_E^N&D_{gT}^N&D_{gL}^N
\end{bmatrix}.
$$

这里：

```text
D_E^N：独立电压源树支路的关联矩阵。
D_{gT}^N：树里的 g 支路关联矩阵。
D_{gL}^N：非树 g 支路，也就是 link / chord 的关联矩阵。
```

树矩阵是前两块：

$$
T=
\begin{bmatrix}
D_E^N&D_{gT}^N
\end{bmatrix}.
$$

把 \(T^{-1}\) 左乘到完整 KCL 上，相当于定义 fundamental cut-set matrix：

$$
K=T^{-1}D^N.
$$

注意，这里左乘的是 \(T^{-1}\)，\(K\) 是左乘后得到的 cut-set 矩阵。

代入分块：

$$
K
=T^{-1}
\begin{bmatrix}
D_E^N&D_{gT}^N&D_{gL}^N
\end{bmatrix}
=
\begin{bmatrix}
T^{-1}D_E^N&T^{-1}D_{gT}^N&T^{-1}D_{gL}^N
\end{bmatrix}.
$$

由于：

$$
T^{-1}
\begin{bmatrix}
D_E^N&D_{gT}^N
\end{bmatrix}
=I_N
=
\begin{bmatrix}
1_M&0\\
0&1_{N-M}
\end{bmatrix},
$$

并且：

$$
T^{-1}D_{gL}^N
=
\begin{bmatrix}
D_{glE}\\
D_{glg}
\end{bmatrix},
$$

所以：

$$
K=
\begin{bmatrix}
1_M&0&D_{glE}\\
0&1_{N-M}&D_{glg}
\end{bmatrix}.
$$

这个 \(K\) 的每一行就是一条 fundamental cut-set KCL。若支路电流按同样顺序排：

$$
i_b=
\begin{bmatrix}
i_E\\
i_{gT}\\
i_{gL}
\end{bmatrix},
$$

并把独立电流源项也按 cut-set 行分块：

$$
J^C=
\begin{bmatrix}
J_E\\
J_g
\end{bmatrix},
$$

则完整的 cut-set KCL 是：

$$
K i_b+J^C=0.
$$

也就是：

$$
\begin{bmatrix}
1_M&0&D_{glE}\\
0&1_{N-M}&D_{glg}
\end{bmatrix}
\begin{bmatrix}
i_E\\
i_{gT}\\
i_{gL}
\end{bmatrix}
+
\begin{bmatrix}
J_E\\
J_g
\end{bmatrix}
=0.
$$

拆开得到：

$$
i_E+D_{glE}i_{gL}+J_E=0,
$$

$$
i_{gT}+D_{glg}i_{gL}+J_g=0.
$$

这两行的意义是：

```text
第一组：
    电压源树支路对应的 cut-set KCL。
    它包含自己的电压源树支路电流 i_E，
    还包含穿过该 cut-set 的非树 g 支路电流。

第二组：
    g 树支路对应的 cut-set KCL。
    它包含自己的 g 树支路电流 i_{gT}，
    还包含穿过该 cut-set 的非树 g 支路电流。
```

现在只看所有 \(g\) 支路电流：

$$
i_b^{(g)}
=
\begin{bmatrix}
i_{gT}\\
i_{gL}
\end{bmatrix}.
$$

从 \(K\) 中抽出 \(g\) 支路对应的列，就得到：

$$
D_g^C
=
\begin{bmatrix}
0&D_{glE}\\
1_{N-M}&D_{glg}
\end{bmatrix}.
$$

按 cut-set 行分块：

$$
D_g^C=
\begin{bmatrix}
D_{gE}\\
D_{gg}
\end{bmatrix},
$$

因此：

$$
D_{gE}=
\begin{bmatrix}
0&D_{glE}
\end{bmatrix},
\qquad
D_{gg}=
\begin{bmatrix}
1_{N-M}&D_{glg}
\end{bmatrix}.
$$

所以：

$$
D_{gE}i_b^{(g)}
=D_{glE}i_{gL},
$$

表示电压源树支路 cut-set KCL 中的 \(g\) 支路电流贡献；而：

$$
D_{gg}i_b^{(g)}
=i_{gT}+D_{glg}i_{gL},
$$

表示 \(g\) 树支路 cut-set KCL 中的 \(g\) 支路电流贡献。

这就是后面三行方程的来源：

$$
D_{gE}i_b^{(g)}+i_E+J_E=0,
$$

$$
D_{gg}i_b^{(g)}+J_g=0,
$$

$$
u_E-E=0.
$$

证明里把 \(i_b^{(g)}\) 写成器件函数：

$$
i_b^{(g)}=g\left((D_g^C)^Tu\right).
$$

所以才得到论文中的 \(f_{gE},f_{gg},f_E\) 三类方程。后面的有界性证明，就是围绕这三类方程展开的。

因此 \(D_{gE}\) 和 \(D_{gg}\) 推出来的两组方程，和前面完整的：

$$
K i_b+J^C=0
$$

不是两套东西。它们只是把 \(K\) 里的 \(g\) 支路列抽出来，再按电压源树支路 cut-set 与 \(g\) 树支路 cut-set 分成上下两块。换句话说：

```text
D_{gE}g((D_g^C)^Tu)+i_E+J_E=0
    本质上是电压源树支路对应的 cut-set KCL。

D_{gg}g((D_g^C)^Tu)+J_g=0
    本质上是 g 树支路对应的 cut-set KCL。
```

所以这两行不是额外假设，也不是新的物理定律，只是 \(K i_b+J^C=0\) 在 fundamental MC 分块下的写法。

换句话说，这里不需要再单独证明 \(D_{gE}\)、\(D_{gg}\) 对应的方程“物理上成立”。第 3 节已经说明：

$$
\text{MC 方程}
=
\text{MN 节点 KCL 左乘 }T^{-1}\text{ 后的等价方程}.
$$

既然左乘 \(T^{-1}\) 得到的是 fundamental cut-set KCL，那么 \(D_{gE}\)、\(D_{gg}\) 只是这个 cut-set KCL 系统按树支路类型分出的两组行：

```text
D_gE：
    电压源树支路 cut-set KCL 中的 g 支路电流部分。

D_gg：
    g 树支路 cut-set KCL 中的 g 支路电流部分。
```

前面的 \(K\) 展开只是帮助看清楚这个分块长什么样，不是在引入新的约束。

### 7.2 回到 modified FP homotopy

论文没有用一句直觉解释“为什么负号一定好”，而是做了一个可证明的构造：

```text
MN 方程
    ↓ 变量变换 v=(T^{-1})^T u
fundamental MC 方程
    ↓ 选择特殊 A
证明 h(x,t)=0 的曲线在 t<1 时有界
```

在 fundamental MC 坐标下，作者使用：

$$
A=
\begin{bmatrix}
T^{-1}(T^{-1})^T&0\\
0&-1_M
\end{bmatrix}.
$$

这里左上角的 \(T^{-1}(T^{-1})^T\) 不只是变量替换带来的。要分清两件事：

```text
(T^{-1})^T：
    来自变量替换 v=(T^{-1})^T u。

左边那个 T^{-1}：
    来自把 KCL 残差从节点 KCL 坐标变成 cut-set KCL 坐标。
```

也就是说，作者不是只把原方程里的 \(v\) 换成 \(u\)，而是对整个 homotopy 的 KCL 残差一起左乘 \(T^{-1}\)。

从 MN 坐标中的 KCL homotopy 看：

$$
h_g^N(v,i,t)
=t f_g^N(v,i)+(1-t)(v-v^0).
$$

换到 MC 坐标时定义：

$$
h_g^C(u,i,t)
=T^{-1}h_g^N((T^{-1})^Tu,i,t).
$$

所以辅助项也一起被左乘：

$$
T^{-1}(v-v^0)
=T^{-1}(T^{-1})^T(u-u^0).
$$

因此 MC 坐标下 \(A\) 的左上角才是：

$$
T^{-1}(T^{-1})^T,
$$

而不是单独的 \((T^{-1})^T\)。

这个 \(A\) 与 MN 坐标中的

$$
\begin{bmatrix}
1_N&0\\
0&-1_M
\end{bmatrix}
$$

是对应的。写成 MC homotopy：

$$
h_g(x,t)
=tD_gg(D_g^Tu)+tD_Ei+tJ
+(1-t)T^{-1}(T^{-1})^T(u-u^0),
$$

$$
h_E(x,t)
=tD_E^Tu-tE-(1-t)(i-i^0).
$$

再用 \(D_E=[1_M,0]^T\) 和 \(u=[u_E,u_g]^T\) 展开：

$$
h_{gE}(x,t)
=tD_{gE}g(D_g^Tu)+ti+tJ_E
+(1-t)T_E T_E^T(u_E-u_E^0)
+(1-t)T_E T_g^T(u_g-u_g^0),
$$

$$
h_{gg}(u,t)
=tD_{gg}g(D_g^Tu)+tJ_g
+(1-t)T_g T_E^T(u_E-u_E^0)
+(1-t)T_g T_g^T(u_g-u_g^0),
$$

$$
h_E(u_E,i,t)=tu_E-tE-(1-t)(i-i^0),
$$

其中：

$$
T^{-1}=
\begin{bmatrix}
T_E\\
T_g
\end{bmatrix}.
$$

这三行就是证明的主战场。尤其最后一行：

$$
tu_E-tE-(1-t)(i-i^0)=0
$$

把 \(u_E\) 和 \(i\) 以带负号的方式耦合起来。这个符号让后面的有界性估计能闭合。

## 8. Uniform passivity 是证明的器件条件

论文定义：若存在 \(\gamma>0\)，使得对任意支路电压 \(v_b\)：

$$
(v_b-v_b^0)^T\left[g(v_b)-g(v_b^0)\right]
\ge
\gamma\|v_b-v_b^0\|^2,
$$

则称 \(g\) 在 \(v_b^0\) 上 uniformly passive。

直观理解：

```text
支路电压偏离 v_b0 时，支路电流变化在同方向上至少有一定正投影。
```

这排除了无限制的负阻抗式发散。论文说一大类电阻性器件，包括 BJT、二极管、隧道二极管和正线性电阻，在适当点上满足这个条件。

论文的主定理是：

```text
若 g Lipschitz 连续，且存在 vb0 使得 g 在 vb0 上 uniformly passive，
则对任意初始点 x0，修改后的 FP homotopy 解曲线从 (x0,0) 出发会到达 t=1。
```

这个定理就是作者要证明的全局收敛。

## 9. 附录证明的逻辑骨架

**（这部分我尝试努力去学了，但是真的感觉现在看不懂，虽然大致的框架有了一点印象，但也只停留于印象。这部分我先保留AI生成的东西，之后时不时回过来看看能不能看明白）**

证明目标仍然是第 5 节的第 3 条。也就是证明存在 \(r>0\)，使得：

$$
\exists r>0,\quad
\|x\|\ge r,\quad t\in[0,1)
\Longrightarrow
h(x,t)\ne0.
$$

等价地说：

```text
如果 h(x,t)=0 且 0≤t<1，
那么 x 不可能无界。
```

在 fundamental MC 坐标中：

$$
x=
\begin{bmatrix}
u\\
i
\end{bmatrix},
\qquad
u=
\begin{bmatrix}
u_E\\
u_g
\end{bmatrix}.
$$

证明的任务就是分别证明：

```text
u_E 不会无界
u_g 不会无界
i 不会无界
```

作者把证明分成两段：

```text
Case A：t∈[0,α]
    t 接近 0，辅助项 (1-t)A(x-x0) 仍然很强。

Case B：t∈[α,1)
    t 远离 0，原电路项有足够权重，需要用 passivity 控制。
```

其中 \(0<\alpha<1\)，论文说可以取 \(\alpha=0.5\) 这样的常数。

### 9.1 Lemma 1：整个证明的核心估计

Lemma 1 是整个附录最重要的引理。它把器件的 Lipschitz 连续性和 uniform passivity 转换成一个可用于证明有界性的下界。

论文证明存在常数：

$$
\beta_1>0,\qquad \beta_2>0,\qquad \beta_3>0,
$$

使得对所有 \(x\) 和 \(t\in[0,1)\)，都有：

$$
u^T h_g(x,t)
\ge
t\gamma\|u_g\|^2
+t u_E^T i
+(1-t)\beta_1\|u\|^2
-\beta_2\|u\|
-\beta_3.
$$

这就是论文的式 (A1)。它的作用非常大：只要 \(h_g(x,t)=0\)，左边就是 0。于是右边不能变成很大的正数。后面所有有界性证明，基本都是让右边在某个变量无界时变成正无穷，从而得到矛盾。

这条不等式里的每一项都有来源：

```text
tγ||u_g||^2：
    来自 uniform passivity。
    它给 g 支路网络提供正的二次控制。

t u_E^T i：
    来自电压源树支路 cut-set KCL 中的 i。
    这是麻烦项，后面要用 h_E 来处理。

(1-t)β1||u||^2：
    来自 modified FP homotopy 的辅助项。
    这里用到了 T^{-1}(T^{-1})^T 是正定的。

-β2||u||-β3：
    来自源项、初值项、Lipschitz 上界等低阶项。
```

Lemma 1 的证明思路是：

```text
1. 用 u^T 左乘 h_g。
2. 利用 u^T D_E = u_E^T，得到 t u_E^T i。
3. 用 uniform passivity 处理 (D_g^T u)^T g(D_g^T u)，得到正的二次项。
4. 用 Lipschitz 连续性把其他非线性项压成线性/常数项。
5. 用 T^{-1}(T^{-1})^T 的正定性得到 (1-t)β1||u||^2。
```

把这一步稍微展开看。MC 坐标下的 \(h_g\) 是：

$$
h_g(x,t)
=
tD_g g(D_g^Tu)
+tD_E i
+tJ
+(1-t)T^{-1}(T^{-1})^T(u-u^0).
$$

用 \(u^T\) 左乘：

$$
\begin{aligned}
u^T h_g
=&\ t u^TD_g g(D_g^Tu)
+t u^T D_E i
+t u^T J\\
&\ +(1-t)u^T T^{-1}(T^{-1})^T(u-u^0).
\end{aligned}
$$

第一项可以改写成：

$$
u^TD_g g(D_g^Tu)
=
(D_g^Tu)^Tg(D_g^Tu).
$$

令：

$$
w=D_g^Tu.
$$

则这一项是 \(w^Tg(w)\)。uniform passivity 给的是：

$$
(w-v_b^0)^T\left[g(w)-g(v_b^0)\right]
\ge
\gamma\|w-v_b^0\|^2.
$$

它不是直接作用在 \(w^Tg(w)\) 上，所以论文把 \(w^Tg(w)\) 拆成“passivity 可控制的部分”加上一些线性/常数扰动。直观上：

```text
passivity 部分：
    给出正二次项。

参考点 vb0、g(vb0)、源项等：
    用 Lipschitz 和范数不等式压成 -C||u||-C。
```

由于 fundamental MC 中：

$$
D_g^Tu
=
\begin{bmatrix}
u_g\\
D_{glE}^Tu_E+D_{glg}^Tu_g
\end{bmatrix},
$$

所以：

$$
\|D_g^Tu\|\ge \|u_g\|.
$$

因此 passivity 至少能给出控制 \(u_g\) 的正二次项：

$$
t\gamma\|u_g\|^2.
$$

第二项是：

$$
t u^T D_E i.
$$

因为在 fundamental MC 中：

$$
D_E=
\begin{bmatrix}
1_M\\
0
\end{bmatrix},
\qquad
D_E^Tu=u_E,
$$

所以：

$$
u^TD_Ei
=(D_E^Tu)^Ti
=u_E^Ti.
$$

这就得到 Lemma 1 中的麻烦项：

$$
t u_E^T i.
$$

它本身没有确定符号，后面要用 \(h_E=0\) 来处理。

第三项：

$$
t u^TJ
$$

只是源项，直接用 Cauchy 不等式压住：

$$
t u^TJ\ge -t\|u\|\|J\|.
$$

所以它会被吸收到：

$$
-\beta_2\|u\|
$$

里面。

第四项是辅助项：

$$
(1-t)u^T T^{-1}(T^{-1})^T(u-u^0).
$$

主项是：

$$
u^T T^{-1}(T^{-1})^T u
=
\|(T^{-1})^T u\|^2.
$$

因为 \(T\) 非奇异，存在 \(\beta_1>0\)，使得：

$$
\|(T^{-1})^T u\|^2
\ge
\beta_1\|u\|^2.
$$

论文里可以取类似：

$$
\beta_1=\frac{1}{\|T\|^2}.
$$

于是辅助项贡献：

$$
(1-t)\beta_1\|u\|^2.
$$

剩下的交叉项：

$$
-(1-t)u^TT^{-1}(T^{-1})^Tu^0
$$

也是线性项，可以吸收到 \(-\beta_2\|u\|\) 中。

最后把所有部分合起来：

```text
passivity：
    + tγ||u_g||²
    - 线性/常数项

电压源电流：
    + t u_E^T i

源项：
    - 线性项

辅助项：
    + (1-t)β1||u||²
    - 线性项
```

就得到 Lemma 1 的不等式：

$$
u^T h_g(x,t)
\ge
t\gamma\|u_g\|^2
+t u_E^T i
+(1-t)\beta_1\|u\|^2
-\beta_2\|u\|
-\beta_3.
$$

学习时可以把 Lemma 1 理解成：

```text
passivity 给出正二次项；
辅助项也给出正二次项；
源项和初值项只带来线性/常数扰动；
因此变量如果无界，就会让 u^T h_g 变成正数，和 h_g=0 矛盾。
```

### 9.2 当 t 接近 0

令：

$$
t\in[0,\alpha].
$$

此时 \(1-t\) 不小，辅助项还很强。作者用 Lemma 2 到 Lemma 4 证明 \(x=[u;i]\) 有界。

**Lemma 2：证明 \(u\) 有界。**

论文证明存在 \(r_1>0\)，使得：

```text
如果 ||u|| ≥ r1 且 t∈[0,α]，
那么 h(x,t) ≠ 0。
```

也就是说，如果 \(h(x,t)=0\)，那么 \(\|u\|<r_1\)。

证明思路：

```text
1. 假设 h_E=0。
2. 由 h_E 得到 u_E^T i 的下界，大致是 -C||u||。
3. 把这个下界代入 Lemma 1。
4. 因为 t≤α，所以 (1-t)β1||u||^2 至少有 (1-α)β1||u||^2。
5. 当 ||u|| 很大时，正二次项压过线性项，使 u^T h_g>0。
6. 但 h_g=0 时 u^T h_g 应该等于 0，矛盾。
```

所以 Lemma 2 的作用是：**在 \(t\) 接近 0 时，辅助项直接把 \(u\) 控住。**

**Lemma 3：在 \(u\) 有界后证明 \(i\) 有界。**

论文证明存在 \(r_2>0\)，使得：

```text
如果 ||u|| < r1，但 ||i|| ≥ r2，且 t∈[0,α]，
那么 h(x,t) ≠ 0。
```

证明思路：

```text
1. 用 (-i)^T 左乘 h_E。
2. h_E 里有 -(1-t)(i-i0)。
3. 因为 t≤α，所以 (1-t)||i||^2 是正的主导项。
4. u 已经由 Lemma 2 控住，其余项最多线性增长。
5. 因此 ||i|| 很大时 (-i)^T h_E>0，和 h_E=0 矛盾。
```

这里可以看到 modified FP homotopy 的负号很重要：它让 \(h_E\) 中出现可控的正二次项 \((1-t)\|i\|^2\)。

**Lemma 4：合并 Lemma 2 和 Lemma 3。**

如果 \(\|x\|\) 很大，那么要么 \(\|u\|\) 很大，要么在 \(\|u\|\) 有界时 \(\|i\|\) 很大。Lemma 2 和 Lemma 3 分别排除这两种情况，所以：

```text
t∈[0,α] 时，h(x,t)=0 的解 x 有界。
```

### 9.3 当 t 远离 0

令：

$$
t\in[\alpha,1).
$$

此时 \(t\) 不小，原电路项有足够权重。辅助项可能变弱，尤其当 \(t\to1\) 时 \((1-t)\) 很小，所以要更多依赖 passivity。

这一段的顺序是：


```text
Lemma 5：先证明 u_E 有界。
Lemma 6：在 u_E 有界后证明 u_g 有界。
Lemma 7：因此 u=[u_E;u_g] 有界。
Lemma 8：在 u 有界后证明 i 有界。
Lemma 9：因此 x=[u;i] 有界。
```

这个顺序和之前骨架中“先控 \(i\)”不同。对照论文附录，正确顺序是先控 \(u_E\)，最后控 \(i\)。

**Lemma 5：证明 \(u_E\) 有界。**

论文证明存在 \(r_4>0\)，使得：

```text
如果 ||u_E|| ≥ r4 且 t∈[α,1)，
那么 h(x,t) ≠ 0。
```

证明思路：

```text
1. 假设 h_E=0。
2. 由 h_E 可把 u_E^T i 转换成含 ||u_E||^2 的项。
3. 因为 t≥α，Lemma 1 中的 t u_E^T i 会贡献一个正二次项。
4. 其他项最多是线性/常数项。
5. 所以 ||u_E|| 很大时，u^T h_g>0，和 h_g=0 矛盾。
```

这一步说明：**当 \(t\) 远离 0 时，电压源约束 \(h_E\) 和 Lemma 1 合起来能把 \(u_E\) 控住。**

**Lemma 6：在 \(u_E\) 有界后证明 \(u_g\) 有界。**

论文证明存在 \(r_5>0\)，使得：

```text
如果 ||u_E|| < r4，但 ||u_g|| ≥ r5，且 t∈[α,1)，
那么 h(x,t) ≠ 0。
```

证明思路：

```text
1. 用 u_g^T 左乘 h_gg。
2. h_gg 是 g 树支路 cut-set KCL 的 homotopy 版本。
3. uniform passivity 给出 tγ||u_g||^2 这样的正二次控制。
4. u_E 已经由 Lemma 5 控住，其余项最多线性增长。
5. 因此 ||u_g|| 很大时 u_g^T h_gg>0，和 h_gg=0 矛盾。
```

Lemma 6 是 \(t\ge\alpha\) 区间里使用 passivity 最明显的一步。它把 \(g\) 网络的被动性转成对 \(u_g\) 的有界控制。

**Lemma 7：合并 Lemma 5 和 Lemma 6，得到 \(u\) 有界。**

因为：

$$
u=
\begin{bmatrix}
u_E\\
u_g
\end{bmatrix},
$$

只要 \(u_E\) 和 \(u_g\) 都有界，\(u\) 就有界。

**Lemma 8：在 \(u\) 有界后证明 \(i\) 有界。**

论文证明存在 \(r_7>0\)，使得：

```text
如果 ||u|| < r6，但 ||i|| ≥ r7，且 t∈[α,1)，
那么 h(x,t) ≠ 0。
```

证明思路：

```text
1. 用 i^T 左乘 h_gE。
2. h_gE 中有 t i。
3. 因为 t≥α，所以得到 α||i||^2 这样的正二次项。
4. u 已经由 Lemma 7 控住，所以 g(D_g^T u)、源项、辅助项都被控制住。
5. 因此 ||i|| 很大时 i^T h_gE>0，和 h_gE=0 矛盾。
```

这一步是 \(i\) 有界性的关键。它利用的是 \(h_{gE}\) 这行中电压源支路电流 \(i\) 的直接出现：

$$
h_{gE}
=
tD_{gE}g(D_g^Tu)
+ti
+tJ_E
+\cdots
$$

其中 \(ti\) 给了 \(i^T h_{gE}\) 里的 \(t\|i\|^2\)。

**Lemma 9：合并 Lemma 7 和 Lemma 8。**

如果 \(\|x\|\) 很大，那么要么 \(\|u\|\) 很大，要么 \(\|u\|\) 有界但 \(\|i\|\) 很大。Lemma 7 和 Lemma 8 分别排除这两种情况，所以：

```text
t∈[α,1) 时，h(x,t)=0 的解 x 有界。
```

### 9.4 难处理项 \(u_E^Ti\) 与 \(-I_M\) 的作用

现在回头看，整个证明里最特殊的项是 Lemma 1 中保留下来的：

$$
t u_E^T i.
$$

Lemma 1 没有把它直接压成 \(-C\|u\|-C\)，因为如果粗暴使用：

$$
u_E^T i\ge -\|u_E\|\|i\|,
$$

就会把 \(i\) 引入 Lemma 1，证明很难闭合。作者的做法是：先保留它，然后用 \(h_E=0\) 专门处理。

修改后的 FP homotopy 给出：

$$
h_E(u_E,i,t)
=tu_E-tE-(1-t)(i-i^0).
$$

令 \(h_E=0\)，得到：

$$
(1-t)(i-i^0)=t(u_E-E),
$$

也就是：

$$
i=i^0+\frac{t}{1-t}(u_E-E).
$$

于是：

$$
u_E^T i
=u_E^T i^0
+\frac{t}{1-t}\left(\|u_E\|^2-u_E^TE\right).
$$

这个式子正是证明能闭合的关键。

在 \(t\in[0,\alpha]\) 时，作者只需要一个粗下界。因为：

$$
u_E^T i^0\ge-\|u_E\|\|i^0\|,
$$

$$
-u_E^TE\ge-\|u_E\|\|E\|,
$$

而正项 \(\frac{t}{1-t}\|u_E\|^2\) 可以先丢掉，所以：

$$
u_E^T i\ge -C\|u_E\|\ge -C\|u\|.
$$

这就是 Lemma 2 里把 \(t u_E^Ti\) 当作线性坏项处理的原因。

在 \(t\in[\alpha,1)\) 时，作者反过来利用其中的正二次项：

$$
t u_E^T i
=t u_E^T i^0
+\frac{t^2}{1-t}\left(\|u_E\|^2-u_E^TE\right).
$$

由于 \(t\ge\alpha>0\)，当 \(\|u_E\|\) 很大时：

$$
\frac{t^2}{1-t}\|u_E\|^2
$$

会压过线性项。这就是 Lemma 5 能证明 \(u_E\) 有界的原因。

现在可以看出为什么 \(A\) 的电压源电流块必须取 \(-I_M\)。如果使用标准 FP homotopy 的正号，对应的 \(h_E\) 会变成：

$$
h_E^{\mathrm{std}}
=tu_E-tE+(1-t)(i-i^0).
$$

令它为零：

$$
i=i^0-\frac{t}{1-t}(u_E-E).
$$

于是：

$$
u_E^T i
=u_E^T i^0
-\frac{t}{1-t}\left(\|u_E\|^2-u_E^TE\right).
$$

关键二次项变成：

$$
-\frac{t}{1-t}\|u_E\|^2.
$$

再乘上 Lemma 1 中的 \(t\)，会得到负二次项：

$$
-\frac{t^2}{1-t}\|u_E\|^2.
$$

这不仅不能帮助控制 \(u_E\)，还会把 Lemma 1 的下界往负方向拉，后面的有界性估计无法闭合。

所以：

```text
modified A 的 -I_M：
    让 h_E=0 推出 i 随 u_E 同方向增长；
    从而让 u_E^T i 产生 +||u_E||²。

standard A 的 +I_M：
    会让 i 随 u_E 反方向增长；
    从而让 u_E^T i 产生 -||u_E||²。
```

这就是论文中“只改一个符号”却能改变全局收敛证明的核心原因。

### 9.5 最终合并

最后把两段合起来：

```text
t∈[0,α]：x 有界。
t∈[α,1)：x 有界。
    ↓
t∈[0,1)：x 有界。
    ↓
解曲线不会在 t<1 时逃到无穷远。
    ↓
由于 FP homotopy 的前两个全局收敛条件成立，曲线必须到达 t=1。
```

这就是论文主定理的完整证明链条。

第一遍读证明时，最值得细看的地方是：

```text
Lemma 1：
    全局能量估计。所有后续有界性证明的基础。

Lemma 5：
    t 远离 0 时，如何先用 h_E + Lemma 1 控住 u_E。

Lemma 6：
    如何用 passivity 控住 u_g。

Lemma 8：
    如何用 h_gE 中的 ti 项控住 i。
```

其他 Lemma 更多是“组合引理”：把已经得到的分块有界性合并成 \(u\) 或 \(x\) 的有界性。

## 10. 稳定工作点为什么也被讨论

实际 DC operating point 分析中，找到一个数学解还不够。电路可能有稳定工作点和不稳定工作点，不稳定工作点物理上通常不可观测，设计者更关心稳定解。

论文引用 Green 和 Willson 的判别方法。对 MN 方程的解 \(x^*\)，定义：

$$
\Gamma(x^*)=(-1)^M\det Df(x^*),
$$

其中 \(M\) 是独立电压源个数。

若：

$$
\Gamma(x^*)<0,
$$

则 \(x^*\) 是不稳定工作点。论文把：

```text
Γ(x*) > 0 的解称为 Γ+ solution。
Γ(x*) < 0 的解称为 Γ- solution。
```

\(\Gamma^-\) 一定不稳定，\(\Gamma^+\) 有很高概率是稳定解。

Homotopy 曲线还有一个符号定理：如果曲线从 \((x^0,0)\) 出发，在 \(0\le t<1\) 内行走，最后从 \(t<1\) 一侧到达 \((x^*,1)\)，则：

$$
\operatorname{sgn}\left[\det Df^0(x^0)\right]
=
\operatorname{sgn}\left[\det Df(x^*)\right].
$$

对修改后的 FP homotopy：

$$
Df^0(x^0)=A_{\mathrm{mod}},
$$

所以：

$$
\det Df^0(x^0)=\det A_{\mathrm{mod}}=(-1)^M.
$$

因此终点满足：

$$
\operatorname{sgn}\left[\det Df(x^*)\right]=(-1)^M.
$$

代回 \(\Gamma\)：

$$
\Gamma(x^*)=(-1)^M\det Df(x^*)>0.
$$

所以由修改后的 homotopy 从 \(t<1\) 一侧首次到达的解是 \(\Gamma^+\) 解，也就是高概率稳定的工作点。

这也是为什么论文标题虽然只说 solving MN equations，正文还专门讨论 stability：作者不仅想证明“能找到解”，还想说明“通常找到的是设计者想要的稳定解”。

## 11. 多解情况下会发生什么

如果电路有多个 DC 解，同一条 homotopy 曲线可能多次穿过 \(t=1\) 超平面。

论文指出：

```text
从 t<1 一侧穿过 t=1 得到 Γ+ 解。
继续跟踪曲线，从 t>1 一侧再次穿过 t=1，会得到 Γ- 解。
再下一次又是 Γ+ 解。
```

所以沿同一条曲线追踪，\(\Gamma^+\) 和 \(\Gamma^-\) 解会交替出现。

这并不等于“一条曲线能找到所有解”。它只能找到这条连通曲线穿过 \(t=1\) 的那些解。不同初值 \(x^0\) 可能进入不同曲线分支。

## 12. 落到实现：修改后的 MN homotopy

如果后面要在自己的 DC solver 里实现这篇论文的基本算法，直接从 MN 形式开始即可。需要构造：

$$
h(x,t)=
\begin{bmatrix}
h_g(v,i,t)\\
h_E(v,i,t)
\end{bmatrix},
\qquad
x=
\begin{bmatrix}
v\\
i
\end{bmatrix}.
$$

其中：

$$
h_g(v,i,t)
=t\left[D_gg(D_g^Tv)+D_Ei+J\right]
+(1-t)(v-v^0),
$$

$$
h_E(v,i,t)
=t(D_E^Tv-E)
-(1-t)(i-i^0).
$$

设支路电压为：

$$
v_b=D_g^Tv,
$$

器件小信号电导矩阵为：

$$
G_b(v_b)=\frac{\partial g(v_b)}{\partial v_b},
$$

则对 \(x=[v;i]\) 的 Jacobian 块为：

$$
\frac{\partial h_g}{\partial v}
=tD_gG_b(v_b)D_g^T+(1-t)1_N,
$$

$$
\frac{\partial h_g}{\partial i}
=tD_E,
$$

$$
\frac{\partial h_E}{\partial v}
=tD_E^T,
$$

$$
\frac{\partial h_E}{\partial i}
=-(1-t)1_M.
$$

对 homotopy 参数 \(t\) 的导数为：

$$
\frac{\partial h_g}{\partial t}
=D_gg(D_g^Tv)+D_Ei+J-(v-v^0),
$$

$$
\frac{\partial h_E}{\partial t}
=D_E^Tv-E+(i-i^0).
$$

这些块就是曲线跟踪时需要 stamp 的内容。

## 13. 曲线跟踪算法

论文数值实验使用 modified spherical method。理解和实现时，也可以先用常见 predictor-corrector / arclength 框架。

令：

$$
z=
\begin{bmatrix}
x\\
t
\end{bmatrix}.
$$

当前点 \(z_k=(x_k,t_k)\) 满足：

$$
h(z_k)=0.
$$

### 13.1 求切向量

沿解曲线 \(z=z(s)\) 有：

$$
h(z(s))=0.
$$

对 \(s\) 求导：

$$
h_x\frac{dx}{ds}+h_t\frac{dt}{ds}=0.
$$

因此切向量 \(q=[q_x,q_t]^T\) 满足：

$$
\begin{bmatrix}
h_x&h_t
\end{bmatrix}q=0.
$$

再加一个归一化或方向条件，例如：

$$
q_{\mathrm{old}}^Tq=1.
$$

于是求解：

$$
\begin{bmatrix}
h_x&h_t\\
q_{\mathrm{old}}^T
\end{bmatrix}
\begin{bmatrix}
q_x\\
q_t
\end{bmatrix}
=
\begin{bmatrix}
0\\
1
\end{bmatrix}.
$$

### 13.2 Predictor

用步长 \(\Delta s\) 沿切向量预测：

$$
\tilde z_{k+1}=z_k+\Delta s\,q_k.
$$

### 13.3 Corrector

用超平面约束把预测点拉回曲线：

$$
q_k^T(z-\tilde z_{k+1})=0.
$$

校正阶段解增广方程：

$$
\begin{cases}
h(z)=0,\\
q_k^T(z-\tilde z_{k+1})=0.
\end{cases}
$$

这个方程有 \(n+1\) 个未知量和 \(n+1\) 个方程，可以用 Newton 解。

流程是：

```text
z0=(x0,0)
    ↓
求切向量 q0
    ↓
predictor 得到 z~
    ↓
corrector 解 h(z)=0 + 超平面约束
    ↓
得到 zk+1
    ↓
重复直到曲线穿过 t=1
```

注意：不能只做 \(t=0,0.1,0.2,\ldots,1\) 的简单参数扫描，因为解曲线可能折返。在折返点附近 \(dt/ds=0\)，甚至 \(t\) 会暂时减小。弧长或球面类方法的意义就是允许 \(t\) 不是单调参数。

## 14. 读完这篇论文应该抓住的主线

这篇论文可以按下面这条线复述：

```text
1. DC operating point 要解 MN 方程 f(x)=0。
2. 普通 Newton 依赖初值，FP homotopy 有全局收敛潜力。
3. 标准 FP homotopy A=diag(I_N,I_M) 对 MN 方程不保证收敛。
4. MN 方程里 i 是独立电压源支路电流，结构上不同于节点电压 v。
5. 作者把 A 改成 diag(I_N,-I_M)。
6. 为了证明，把 MN 方程变换到等价的 fundamental MC 方程。
7. 在 MC 坐标下，利用 Lipschitz + uniform passivity 证明解曲线在 t<1 时有界。
8. FP homotopy 的起点唯一和不回头性质已知成立，因此有界性推出曲线必到 t=1。
9. 由于 det A=(-1)^M，首次到达 t=1 的解满足 Γ(x*)>0，因此高概率是稳定工作点。
10. 实现时构造修改后的 h(x,t)，再用曲线跟踪算法走到 t=1。
```

这就是作者的完整逻辑链。它比“homotopy 是把简单问题变成困难问题”更具体：这篇论文真正的贡献，是发现 MN 方程中电压源电流变量需要在 FP homotopy 的辅助线性项里换一个符号，并且这个符号让全局收敛证明闭合。
