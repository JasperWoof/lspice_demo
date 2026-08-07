# 从图论到 MNA：方程为什么这样长出来

参考：

- Farid N. Najm, *Circuit Simulation*, Chapter 1 §1.2，Chapter 2 §2.2--2.4。
- Sheldon Axler, *Linear Algebra Done Right*（第四版中文译本）, §6C、§7A「伴随」。
- 本文沿用 Najm 的方向约定；`notes/basis/MNAstamp.md` 继续负责具体器件的 stamp。

这篇笔记只做一件事：把 MNA 看成不是一张需要背诵的大矩阵，而是从**图的拓扑约束**、**支路元件方程**，再到**消去合适变量**后必然出现的方程。讨论对象先限制为线性、无动态元件的网络；瞬态中把电容、电感离散成 companion model 后，每个时间步仍可回到同一套线性 MNA 结构。

## 1. 约定：电路先变成有向图

设连通电路有 \(n\) 个节点（其中节点 \(0\) 是参考地）和 \(m\) 条支路。把每个元件看成一条边，并任意但固定地指定边方向。本文令支路电流和支路电压都采用同一参考方向：

```text
边 p -> q：
    i_k 的正方向是 p 流向 q
    u_k = v_p - v_q（p 是电压正端）
```

方向是记号，不是物理假设；最终算出负电流或负电压只表示真实方向与所选方向相反。

定义完整 incidence matrix \(M\in\mathbb R^{n\times m}\)：

\[
M_{jk}=
\begin{cases}
+1,&\text{支路 }e_k\text{ 从节点 }j\text{ 离开（tail）},\\
-1,&\text{支路 }e_k\text{ 进入节点 }j\text{（head）},\\
0,&\text{支路 }e_k\text{ 不接在节点 }j.
\end{cases}
\]

### 1.1 把定义用在 Najm 的例子上

下面两图摘自 Najm，第 2 章 Figure 2.12--2.13（印刷页 20）。Figure 2.12 的左图 \(N\) 是实际电路：电阻、电流源等元件各是一条支路，端点是节点 \(1,2,3,4\)。中图 \(G_d\) 删除了器件符号，只保留“哪两个节点相连”和每条支路选定的箭头方向；右图 \(G_n\) 再把箭头抹掉，只保留连接关系。

![Najm Figure 2.12：电路、对应有向图与无向图](../assets/najm-figure-2-12.png)

    N  ->  Gd：丢弃器件物理，保留连接关系 + 参考方向
    Gd ->  Gn：再丢弃参考方向，只保留连接关系

为了代入刚才 \(M_{jk}\) 的定义，Najm 随即把该例原来的节点 \(4\) 选作参考节点并改标为 \(0\)，再为六条边编号：

![Najm Figure 2.13：带支路编号的有向图与无向图](../assets/najm-figure-2-13.png)

从左侧 \(G_d\) 可逐条读出

    e1: 0 -> 1       e2: 1 -> 3       e3: 1 -> 2
    e4: 0 -> 2       e5: 3 -> 0       e6: 3 -> 0

按行 \(0,1,2,3\)、按列 \(e_1,\ldots,e_6\)，完整 incidence matrix 为

\[
M=
\begin{bmatrix}
 1& 0& 0& 1&-1&-1\\
-1& 1& 1& 0& 0& 0\\
 0& 0&-1&-1& 0& 0\\
 0&-1& 0& 0& 1& 1
\end{bmatrix}.
\tag{E1}
\]

例如 \(e_5:3\to0\)，故第 \(e_5\) 列在节点 \(3\) 行为 \(+1\)、节点 \(0\) 行为 \(-1\)，其余为零。删去参考节点 \(0\) 的第一行，就有

\[
A=
\begin{bmatrix}
-1& 1& 1& 0& 0& 0\\
 0& 0&-1&-1& 0& 0\\
 0&-1& 0& 0& 1& 1
\end{bmatrix}.
\tag{E2}
\]

下面的抽象推导都可以回到这个 \(A\) 检查：例如 \(Ai=0\) 的第一行就是节点 \(1\) 的 KCL，而 \(A^Tv\) 的第五个分量为 \(u_5=v_3\)，因为 \(e_5\) 的终点是参考地。

### 1.2 从一般矩阵回到 reduced incidence matrix

每一列恰有一个 \(+1\) 和一个 \(-1\)，所以所有行之和为零。删除地节点那一行得到 reduced incidence matrix：

\[
A\in\mathbb R^{(n-1)\times m}.
\]

电路连通时，\(A\) 满行秩，

\[
\operatorname{rank}(A)=n-1.
\]

这个矩阵的第 \(j\) 行就是节点 \(j\) 的“带符号支路连接表”：离开节点的支路系数为 \(+1\)，进入节点的支路系数为 \(-1\)。下面所有 KCL、KVL 和 stamp 的符号都来自这一条定义。

## 2. incidence matrix 同时写出 KVL 与 KCL

令

\[
i=[i_1,\ldots,i_m]^T,\qquad
u=[u_1,\ldots,u_m]^T,\qquad
v=[v_1,\ldots,v_{n-1}]^T.
\]

其中 \(v_j\) 是节点 \(j\) 相对地的电压。

### 2.1 KVL：支路电压来自节点势差

对支路 \(e_k:p\to q\)，第 \(k\) 个分量为

\[
(A^Tv)_k=\sum_{j=1}^{n-1}A_{jk}v_j=v_p-v_q=u_k.
\]

地节点没有出现在 \(v\) 里，可视为 \(v_0=0\)。因此

\[
\boxed{u=A^Tv}\tag{KVL}
\]

等价于“所有支路电压都能由单值节点势给出”，也就等价于每个闭合回路的带符号电压和为零。注意这不是在每个回路上逐一写 KVL；它是把所有回路 KVL 一次性编码成了一个参数化式。

### 2.2 KCL：每个节点的带符号电流和为零

第 \(j\) 个分量展开为

\[
(Ai)_j=\sum_{k=1}^m A_{jk}i_k
=\sum_{e_k\text{ 离开 }j}i_k-\sum_{e_k\text{ 进入 }j}i_k.
\]

所以

\[
\boxed{Ai=0}\tag{KCL}
\]

的第 \(j\) 行就是节点 \(j\ne0\) 的 KCL。若也把地节点写进去是 \(Mi=0\)，但各行之和恒为零，故地节点那一条由其他节点 KCL 自动推出，删去即可。

这里已经能看出两个对偶事实：\(A^T\) 把较少的节点电压坐标映射成合法支路电压；\(A\) 检验一组支路电流是否守恒。

## 3. 先得到通用但冗余的 STA

拓扑不能决定具体电路，还必须加入每条支路的元件方程。对线性电阻、独立源和线性受控源，全部支路方程可写为

\[
Zi-Yu=s,\tag{1}
\]

其中 \(Z,Y\in\mathbb R^{m\times m}\) 稀疏，\(s\) 是已知源项。这个符号约定便于后面令 admittance-form 为 \(i=Yu+s\)；若采用 \(Zi+Yu=s\) 的约定，只是把相应的 \(Y\) 或 \(s\) 改号，物理内容不变。

例如，电阻 \(u-Ri=0\)、电流源 \(i=I\)、电压源 \(u=V\)，以及各类线性受控源，都能各自占据式 (1) 的一行。

把 KCL、KVL、元件方程按未知量 \( (i,u,v) \) 堆叠：

\[
\begin{bmatrix}
A&0&0\\
0&I&-A^T\\
Z&-Y&0
\end{bmatrix}
\begin{bmatrix}i\\u\\v\end{bmatrix}
=
\begin{bmatrix}0\\0\\s\end{bmatrix}.
\tag{STA}
\]

这就是 sparse tableau analysis（STA）。它有 \(2m+n-1\) 个未知量：所有支路电流 \(i\)、所有支路电压 \(u\)、以及非地节点电压 \(v\)。它很通用而且非常稀疏，却保留了明显的冗余：\(u\) 已由 \(v\) 唯一决定；很多 \(i\) 也能由 \(u\) 唯一决定。MNA 的问题正是：**怎样消去能消去的电流，同时留下不能消去的那部分？**

在回答之前，先从图论把“拓扑约束到底有多少独立信息”看清楚。

## 4. cut set、tie set 与两个正交空间

### 4.1 cut set 与 bond space：KCL 的最小独立写法

**cut set（割集）** 是一组边；删掉它们后图会断开。给割集选择一个穿越方向，对属于割集的边按“边方向是否与割集方向一致”赋 \(+1/-1\)，其余边赋 \(0\)。这个 \(m\) 维行向量与 \(i\) 的乘积就是穿过该割面的净电流。因此，对任一割集，KCL 意味着该乘积为零。

选一棵 spanning tree。树有 \(n-1\) 条 tree edge（twig），其余 \(m-n+1\) 条是 link。逐一删除一条 twig，会得到一个最小的 **fundamental cut set**：它包含该 twig 和所有跨越这两个连通分量的 link。把这 \(n-1\) 个基本割集的带符号向量排成矩阵

\[
Q_f\in\mathbb R^{(n-1)\times m},
\]

称为 fundamental cut-set matrix。其行独立；每一行是一个支路赋值，故把这些行转置成列向量后，它们张成所有满足 KVL 的支路电压构成的空间。按本文始终使用“支路赋值为列向量”的约定，bond space 最终写成 \(\operatorname{range}Q_f^T\)。

这里的 \(+1/-1\) 规则要和支路箭头分开看。对每个基本割集：

1. 删除一条 twig，得到两个连通分量；
2. **人为选定**从其中一侧穿到另一侧的 cut 方向；
3. 割集中的支路箭头与这个 cut 方向同向，填 \(+1\)；反向，填 \(-1\)；没有跨越割集，填 \(0\)。

把 cut 方向整体反过来，只会使该行整体乘 \(-1\)，不会改变该行方程 \(q^Ti=0\)，也不会改变其张成的空间。通常把 cut 方向选成与对应 twig 的箭头同向，使该 twig 在本行取 \(+1\)。

#### 用第 1.1 节的图构造 \(Q_f\)

沿用第 1.1 节的 \(G_d\)，取 spanning tree

\[
\mathcal T=\{e_1,e_2,e_3\},
\]

其 link 为 \(e_4,e_5,e_6\)。按列顺序 \(e_1,\ldots,e_6\)，三个 fundamental cut set 如下：

- 删除 \(e_1\)：节点 \(0\) 与 \(\{1,2,3\}\) 分开。选 cut 方向 \(0\to\{1,2,3\}\)，则 \(e_1,e_4\) 同向，\(e_5,e_6\) 反向，得到
  \[
  q_1^T=[\,1,\ 0,\ 0,\ 1,\ -1,\ -1\,].
  \]
- 删除 \(e_2\)：节点 \(3\) 与 \(\{0,1,2\}\) 分开。选 cut 方向 \(\{0,1,2\}\to3\)，则 \(e_2\) 同向，\(e_5,e_6\) 反向，得到
  \[
  q_2^T=[\,0,\ 1,\ 0,\ 0,\ -1,\ -1\,].
  \]
- 删除 \(e_3\)：节点 \(2\) 与 \(\{0,1,3\}\) 分开。选 cut 方向 \(\{0,1,3\}\to2\)，则 \(e_3,e_4\) 都同向，得到
  \[
  q_3^T=[\,0,\ 0,\ 1,\ 1,\ 0,\ 0\,].
  \]

因此

\[
Q_f=
\begin{bmatrix}
1&0&0&1&-1&-1\\
0&1&0&0&-1&-1\\
0&0&1&1& 0& 0
\end{bmatrix}.
\tag{C1}
\]

把它乘到支路电流上，三行分别是

\[
\begin{aligned}
i_1+i_4-i_5-i_6&=0,\\
i_2-i_5-i_6&=0,\\
i_3+i_4&=0.
\end{aligned}
\tag{C2}
\]

它们确实都是 KCL：第一行是参考节点 \(0\) 的 KCL，第二、三行分别是第 1.1 节中 reduced \(A\) 的节点 \(3,2\) 行取相反数。这正预示着一般关系

\[
Q_f=HA,
\]

其中 \(H\in\mathbb R^{(n-1)\times(n-1)}\) 的第 \(r\) 行记录“第 \(r\) 个 fundamental cut set 由哪些节点 KCL 相加得到，以及是否整体反号”。对当前所选的 tree 与 cut 方向，\(H\) 恰为下式左侧矩阵，因此

\[
Q_f=
\begin{bmatrix}
-1&-1&-1\\
 0& 0&-1\\
 0&-1& 0
\end{bmatrix}A.
\tag{C3}
\]

这个 \(H\) 可逆，所以这不是巧合：\(Q_f\) 与 \(A\) 是同一个 KCL 行空间的两组基；转置后便有 \(\operatorname{range}Q_f^T=\operatorname{range}A^T\)。这个例子也解释了为什么 cut-set matrix 的每一行看起来不像“某一个节点”的 KCL——它可以是若干节点 KCL 的线性组合。

更本质地说，一条 cut-set KCL 就是**割面某一侧全部节点 KCL 的和**。把这一侧的节点 KCL 相加时，完全落在该侧内部的每条支路会在两个端点各出现一次：在起点是 \(+i_k\)，在终点是 \(-i_k\)，所以严格抵消；另一侧内部的支路根本没有出现。最后剩下的恰好是所有跨越割面的支路电流，并按“支路箭头与 cut 方向同向为 \(+1\)、反向为 \(-1\)”带符号相加。这就是 \(q^Ti=0\)。

本例的第一行尤其直观：取割面一侧 \(\{0\}\)，它的 cut-set KCL 就是节点 \(0\) 的 KCL；若只使用 reduced \(A\) 中的非地节点 KCL 来写，则因为全节点 KCL 的和为零，

\[
q_1^T
=-A_{1,:}-A_{2,:}-A_{3,:}.
\tag{C4}
\]

更一般地，矩阵 \(H\) 的每一行正是在说明“为了得到该 fundamental cut set，应该把哪一侧的哪些节点 KCL 相加，以及是否整体反号”。因此 \(Q_f=HA\) 不是碰巧的代数恒等式，而是 cut set 从局部节点守恒汇总成跨割面守恒的直接表达。

\[
\mathcal B
=\operatorname{range}Q_f^T
=\operatorname{range}A^T,
\qquad \dim\mathcal B=n-1.
\]

因为 \(Q_f\) 与 \(A\) 只是同一行空间的两组基，存在可逆矩阵 \(H\) 使 \(Q_f=HA\)。故

\[
Q_fi=0\quad\Longleftrightarrow\quad Ai=0.
\tag{2}
\]

也就是说，fundamental cut-set matrix 给出 \(n-1\) 条独立 KCL；实际做节点分析时直接选 \(A\)，因为它的每一行天然就是一个节点 KCL。

### 4.2 tie set 与 cycle space：KVL 的最小独立写法

与 fundamental cut set 对偶地，**tie set（回路集）** 是一个闭合回路所经过的边集。对一个 tie set 选定环行方向：回路中的支路箭头与环行方向同向填 \(+1\)，反向填 \(-1\)，不在回路中填 \(0\)。该行向量与 \(u\) 相乘，就是沿该回路的带符号电压和；KVL 要求它等于零。

仍取一棵 spanning tree。对每条 link 加回 tree，tree 中连接该 link 两端的唯一路径会与它组成唯一的 **fundamental tie set**。把这些带符号行向量排成

\[
T_f\in\mathbb R^{(m-n+1)\times m},
\]

即 fundamental tie-set matrix。和 cut 的方向一样，loop 方向并非物理上固定：整圈方向反过来只会使对应行整体乘 \(-1\)，并不改变 KVL 或 cycle space。通常选成与对应 link 的箭头同向，使该 link 在本行取 \(+1\)。

#### 用第 1.1 节的图构造 \(T_f\)

继续使用 4.1 中的

\[
\mathcal T=\{e_1,e_2,e_3\},
\qquad
\text{links}=\{e_4,e_5,e_6\}.
\]

按列顺序 \(e_1,\ldots,e_6\)，逐条把 link 加回 tree：

- 加回 \(e_4:0\to2\)：选 loop 方向先沿 \(e_4\) 的 \(0\to2\)，再沿 tree 路径 \(2\to1\to0\) 回来。\(e_4\) 同向，\(e_3,e_1\) 反向，得到
  \[
  t_4^T=[\,-1,\ 0,\ -1,\ 1,\ 0,\ 0\,].
  \]
- 加回 \(e_5:3\to0\)：选 loop 方向先沿 \(e_5\) 的 \(3\to0\)，再沿 tree 路径 \(0\to1\to3\) 回来。\(e_5,e_1,e_2\) 都同向，得到
  \[
  t_5^T=[\,1,\ 1,\ 0,\ 0,\ 1,\ 0\,].
  \]
- 加回 \(e_6:3\to0\)：tree 路径仍为 \(0\to1\to3\)，故只有 link 列改变，得到
  \[
  t_6^T=[\,1,\ 1,\ 0,\ 0,\ 0,\ 1\,].
  \]

因此

\[
T_f=
\begin{bmatrix}
-1&0&-1&1&0&0\\
 1&1& 0&0&1&0\\
 1&1& 0&0&0&1
\end{bmatrix}.
\tag{T1}
\]

把它乘到支路电压上，三行就是三个 fundamental loop 的 KVL：

\[
\begin{aligned}
-u_1-u_3+u_4&=0,\\
 u_1+u_2+u_5&=0,\\
 u_1+u_2+u_6&=0.
\end{aligned}
\tag{T2}
\]

这三条合写为

\[
\boxed{T_fu=0}.\tag{3}
\]

这里也可看到它和 4.1 的 KCL 关系。把 \(t_4,t_5,t_6\) 当作支路电流赋值时，每个回路上的电流在每个经过的节点都“一进一出”，故满足 KCL。用第 1.1 节的 \(A\) 直接验证：

\[
AT_f^T=0.
\tag{T3}
\]

例如，\(t_4^T=[-1,0,-1,1,0,0]\) 代入 \(A\) 的三行，分别得到

\[
\begin{bmatrix}
-1&1&1&0&0&0\\
 0&0&-1&-1&0&0\\
 0&-1&0&0&1&1
\end{bmatrix}
\begin{bmatrix}-1\\0\\-1\\1\\0\\0\end{bmatrix}
=
\begin{bmatrix}0\\0\\0\end{bmatrix}.
\tag{T4}
\]

因此每一个 \(t_k\) 都是一个 circulation。三条 link 各给一条独立 fundamental loop，故这些行向量（转成列向量）构成 cycle space 的一组基：

\[
\mathcal C=\operatorname{col}(T_f^T)=\ker A,
\qquad \dim\mathcal C=m-n+1,
\]

称为 **cycle space**。特别地，对所有 KVL 合法电压 \(u=A^Tv\)，

\[
T_fu=T_fA^Tv=0,
\]

所以 fundamental tie-set matrix 给出 \(m-n+1\) 条独立 KVL。它与 \(A\) 的角色很对称：\(A\) 的行逐节点检验 KCL；\(T_f\) 的行逐基本回路检验 KVL。


### 4.3 正交、补空间与 STA 的降维方向

#### 4.3.1 支路坐标空间：内积的人为规定

物理上电压与电流量纲不同，不能直接比较”长度”。但在只讨论拓扑时，电压列和电流列都是给 \(m\) 条支路各自赋一个实数，形式上都可以写成 \(\mathbb R^m\) 中的列向量。因此我们**人为规定**一个共同的支路坐标空间：

\[
\mathcal E = \mathbb R^m,
\qquad
\langle x, y \rangle_{\mathcal E} = x^T y = \sum_{k=1}^m x_k y_k.
\tag{4a}
\]

即：为每条支路 \(e_k\) 配备一个基向量 \(\varepsilon_k\)，它的含义是「在支路 \(e_k\) 上的一单位量」。于是 \(\varepsilon_1, \ldots, \varepsilon_m\) 构成 \(\mathcal E\) 的一组基，任意电压向量和电流向量分别展开为

\[
u = \sum_{k=1}^m u_k \varepsilon_k, \qquad
i = \sum_{k=1}^m i_k \varepsilon_k,
\]

其中标量系数 \(u_k, i_k\) 就是支路 \(e_k\) 上的电压值、电流值——也就是该支路在各自基方向上的”长度”。注意同一个 \(\varepsilon_k\) 同时承载电压和电流两种坐标：同一个基，两组不同的坐标值。

在此基础上，**人为规定**这组基是标准正交的：

\[
\langle \varepsilon_j, \varepsilon_k \rangle_{\mathcal E} = \delta_{jk}.
\]

于是内积按双线性展开：

\[
\langle u, i \rangle_{\mathcal E}
= \Bigl\langle \sum_j u_j \varepsilon_j,\; \sum_k i_k \varepsilon_k \Bigr\rangle
= \sum_{j,k} u_j i_k \langle \varepsilon_j, \varepsilon_k \rangle
= \sum_k u_k i_k
= u^T i,
\]

恰好等于总支路功率。注意这里预先规定的是**支路坐标之间的配对方式**（即内积），而不是预先规定 \(u\) 与 \(i\) 正交——后者的 \(\langle u, i \rangle = 0\) 是 KVL 与 KCL 共同作用后由 Tellegen 定理推出的**结论**，不是定义。这个共同坐标空间只服务于拓扑推导，不表示电压向量本身有物理”长度”。

一句话：先造好内积空间 \(\mathcal E\)，让「电压列与电流列做内积 = 总功率」这件事在记号上天然成立，然后就可以用伴随来处理正交关系。

#### 4.3.2 用伴随导出 \(\mathcal B = \mathcal C^\perp\)

把 reduced incidence matrix \(A\) 看作一个线性映射，它把支路电流映到节点 KCL 残差：

\[
T_A : \mathcal E = \mathbb R^m \longrightarrow \mathcal N = \mathbb R^{n-1},
\qquad
T_A(i) = A i.
\]

在目标空间 \(\mathcal N\) 上同样采用标准内积。对任意 \(x \in \mathcal E,\; y \in \mathcal N\)，

\[
\langle T_A x, y \rangle_{\mathcal N}
= (A x)^T y
= x^T A^T y
= \langle x, A^T y \rangle_{\mathcal E}.
\tag{4b}
\]

因此依 LADR 7.1 对伴随的定义，

\[
\boxed{T_A^* = A^T}.
\tag{4c}
\]

现在把 4.1、4.2 中两个子空间用 \(T_A\) 重新表述：

- KVL 合法的支路电压属于 \(\mathcal B = \operatorname{range} A^T = \operatorname{range} T_A^*\)（bond space）；
- KCL 合法的支路电流属于 \(\mathcal C = \ker A = \operatorname{null} T_A\)（cycle space）。

先直接验证包含关系。任取 \(u = A^T v \in \mathcal B\) 和 \(i \in \mathcal C\)（即 \(A i = 0\)），

\[
\langle u, i \rangle_{\mathcal E}
= u^T i
= (A^T v)^T i
= v^T A i
= 0.
\tag{4d}
\]

这就是本电路语境下的 **Tellegen 定理**：合法电压与合法电流的内积（总功率）为零。它给出 \(\mathcal B \subseteq \mathcal C^\perp\)。

要证明反过来也成立、二者恰好互为正交补，直接套用伴随的标准性质。LADR 7.6(b) 断言：对任意线性映射 \(T\)，

\[
\operatorname{range} T^* = (\operatorname{null} T)^\perp.
\]

代入 \(T = T_A\)，\(T^* = A^T\)，立即得到

\[
\boxed{\mathcal B = \mathcal C^\perp}.
\tag{4e}
\]

这就把 Tellegen 只给出的单向包含补全了。再由 LADR 6.49（有限维内积空间中，子空间与其正交补的直和等于全空间），

\[
\boxed{\mathbb R^m = \mathcal C \oplus \mathcal C^\perp = \mathcal C \oplus \mathcal B}.
\tag{4f}
\]

维数也随之自动得出，而不需要另外假设。由于连通图的 reduced incidence matrix 满行秩，

\[
\begin{aligned}
\dim \mathcal C &= \dim \ker A = m - \operatorname{rank} A = m - n + 1, \\
\dim \mathcal B &= \dim \mathcal C^\perp = m - \dim \mathcal C = n - 1,
\end{aligned}
\qquad
\dim \mathcal B + \dim \mathcal C = (n-1) + (m-n+1) = m.
\tag{4g}
\]

对交流相量，\(A\) 的元素仍为实数 \(0, \pm 1\)。若采用复内积 \(\langle x, y \rangle = x^H y\)，伴随变为 \(A^H = A^T\)，同一结论仍然成立。

#### 4.3.3 这个分解对建方程意味着什么

至此，支路坐标空间 \(\mathcal E = \mathbb R^m\) 被分解为两个正交子空间：

\[
\mathbb R^m = \underset{\dim = n-1}{\mathcal B} \oplus \underset{\dim = m-n+1}{\mathcal C},
\]

其中合法电压 \(u\) 只存在于低维的 \(\mathcal B\) 中，且完全由 \(n-1\) 个节点电压坐标 \(v\) 参数化（\(u = A^T v\)）；合法电流 \(i\) 只能落在 \(\mathcal C\) 中。

这解释了为何两种紧凑的拓扑约束——

\[
Q_f i = 0 \quad (n-1 \text{ 条 KCL}),
\qquad
T_f u = 0 \quad (m-n+1 \text{ 条 KVL}),
\]

——合起来恰好是 \(m\) 条独立约束，而不是 STA 中把 \(i, u, v\) 一并保留时显得那么多的变量。NA 和 MNA 的消元策略（第 5、6 节）正是顺着这个正交分解结构走的：用 KVL 把 \(u\) 全部消去，再根据元件方程把能消去的电流消掉，只保留必须保留的那部分。

## 5. Nodal analysis：先把所有支路电流消掉

### 5.1 NA 的假定，以及它为什么太强

Najm 的 simplifying assumption 是：网络中**没有独立或受控的理想电压源**。在这个限制下，全部支路方程都能整理为 admittance form：

\[
\boxed{i=Yu+s}.\tag{5}

\]

电阻、独立电流源、VCCS 都直接满足这种形式。CCCS 只有在控制支路能改写为电压控制、且没有循环控制依赖时才能纳入。理想电压源却根本不能写成“其电流由端电压决定”：它只规定电压，电流是待求量。这正是 NA 不能作为通用 SPICE 方程的根本原因。

将式 (5) 和 KVL 代回 KCL：

\[
\begin{aligned}
0&=Ai\\
 &=A(Yu+s)\\
 &=A\bigl(YA^Tv+s\bigr),
\end{aligned}
\]

于是

\[
\boxed{Gv=-As,\qquad G\equiv AYA^T}.\tag{NA}
\]

未知量从 STA 的 \(i,u,v\) 只剩 \(v\in\mathbb R^{n-1}\)。\(G\) 就是 nodal admittance matrix / conductance matrix。

### 5.2 把 \(AYA^T\) 按矩阵乘法拆开：第 \(p\) 行就是节点 \(p\) 的 KCL

把 \(G = AYA^T\) 作用在 \(v\) 上，按矩阵乘法的结合顺序分三步走：

**第一步：\(A^T v\)——KVL，从节点电压计算支路电压。**

\[
u = A^T v,
\qquad
u_k = (A^T v)_k = \sum_{q=1}^{n-1} A_{qk} v_q.
\tag{6}
\]

对支路 \(e_k: p \to q\)，\(A_{pk} = +1\)、\(A_{qk} = -1\)（若一端为地则相应项消失），所以 \(u_k = v_p - v_q\)。这一步把 \(n-1\) 个节点电压映射成 \(m\) 条支路电压。

**第二步：\(Y u + s\)——元件方程，从支路电压计算支路电流。**

\[
i = Y u + s,
\qquad
i_k = \sum_{\ell=1}^{m} Y_{k\ell} u_\ell + s_k.
\tag{7}
\]

对没有跨支路耦合的简单导纳，\(Y = \operatorname{diag}(y_1, \ldots, y_m)\)，上式退化为 \(i_k = y_k u_k + s_k\)。

**第三步：\(A i\)——KCL，把支路电流按节点汇总。**

\[
(A i)_p = \sum_{k=1}^{m} A_{pk} i_k
= \sum_{e_k\text{ 离开 }p} i_k - \sum_{e_k\text{ 进入 }p} i_k.
\tag{8}
\]

现在把三步串起来。将 (6) 代入 (7) 得到用 \(v\) 表示的支路电流，再代入 (8)：

\[
(A i)_p
= \sum_{k=1}^{m} A_{pk}
  \left( \sum_{\ell=1}^{m} Y_{k\ell} \sum_{q=1}^{n-1} A_{q\ell} v_q + s_k \right).
\]

左边是节点 \(p\) 的 KCL 左端（流出该节点的净电流），右边按矩阵乘法结合律正是

\[
(A i)_p = (A(Y A^T v + s))_p = (AYA^T v)_p + (As)_p.
\]

令 KCL 成立（\((A i)_p = 0\)），得到

\[
(AYA^T v)_p = -(As)_p.
\]

所以 \((AYA^T v)_p\) 就是节点 \(p\) 的 KCL，只是把每条支路电流沿 \(i = Yu + s = Y A^T v + s\) 这条链用节点电压表达之后的显式形式。整个推导没有引入任何额外假设：三步分别对应 KVL → 元件方程 → KCL，矩阵乘法自动编排了所有的下标求和。

若 \(Y = \operatorname{diag}(y_1, \ldots, y_m)\)，\(G\) 的矩阵元可以进一步写成

\[
G_{pq} = \sum_{k=1}^m A_{pk} y_k A_{qk}.
\tag{10}
\]

一条仅连接节点 \(p, q\) 的支路，在 \(G_{pp}, G_{qq}\) 给 \(+y_k\)，在 \(G_{pq}, G_{qp}\) 给 \(-y_k\)；连接 \(p\) 与地的支路只给 \(G_{pp}\) 加 \(+y_k\)。这已经是 stamp 的矩阵影子。受控源让 \(Y\) 出现非对角元，但三步的物理对应（KVL → 元件 → KCL）完全不变。

### 5.3 变量归约：从 \((u, i)\) 到 \(v\) 的等价链

STA 有 \(2m + (n-1)\) 个未知量 \((i, u, v)\)，NA 只有 \(n-1\) 个 \((v)\)。这个归约之所以是「等价」的——即 NA 的解 \(v\) 与 STA 的解 \((i, u, v)\) 一一对应——靠的是一条三步的代入链：

\[
v \;\xrightarrow{u = A^T v}\; u \;\xrightarrow{i = Yu + s}\; i \;\xrightarrow{Ai = 0}\; AYA^T v = -As.
\]

**第一步：KVL 消去 \(u\)。** \(u = A^T v\)。连通电路中 \(\operatorname{rank} A^T = n-1\)，故 \(v \mapsto u\) 是单射：不同的 \(v\) 给出不同的 \(u\)，且所有合法的支路电压都在 \(\mathcal B = \operatorname{range} A^T\) 中。\(m\) 个支路电压被归约到 \(n-1\) 个节点电压——这是降维最关键的一步。

**第二步：元件方程消去 \(i\)（group 1）。** \(i = Yu + s = YA^T v + s\)。在 NA 的假设下每条支路都能写成导纳形式，因此支路电流也由 \(v\) 唯一确定。注意这里只需要 \(Y|_{\mathcal B}\) 是良定义的映射，不要求 \(Y\) 在整个 \(\mathbb R^m\) 上可逆——电流源支路的 \(Y\) 行全为零，完全合法，只是表示该支路电流不依赖于任何电压。

**第三步：KCL 给出方程。** \(Ai = 0\) 代入得 \(AYA^T v = -As\)。这是 \(n-1\) 个方程、\(n-1\) 个未知量。系数矩阵 \(AYA^T\) 是一个 \((n-1) \times (n-1)\) 方阵。

三步合起来就是：**KVL 把 \(u\) 变成 \(v\) 的函数，元件方程把（group 1 的）\(i\) 也变成 \(v\) 的函数，唯一剩下的独立约束是 \(n-1\) 条 KCL，恰好用来定 \(n-1\) 个 \(v\)。** 归约过程中信息没有丢失，因为每一步都是可逆的：从 \(v\) 可唯一重建 \(u = A^T v\) 和 \(i = Yu + s\)；而从 STA 的解 \((i, u, v)\) 提取 \(v\) 则平凡地就是它的节点电压分量。

换个方向看，这同一个问题也可以用第 4 节的子空间语言描述。KVL 说 \(u \in \mathcal B = \operatorname{range} A^T\)，元件方程把 \(\mathcal B\) 映成电流空间中的仿射集 \(s + Y\mathcal B\)，KCL 说 \(i \in \mathcal C = \ker A\)。因此 NA 等价于在 \(\mathbb R^m\) 中求交点

\[
i \in (s + Y\mathcal B) \cap \mathcal C,
\]

再从 \(u = A^T v\) 反解 \(v\)。这和上面的代入链是同一个问题的两个方向：代入链是「先把一切用 \(v\) 表达，再让 KCL 定 \(v\)」——方程 \(AYA^T v = -As\) 就是这个交点条件的坐标形式；几何视角是「先在电流空间里找到交点 \(i\)，再通过 KVL 映射回 \(v\)」。两者殊途同归。


## 6. 从 NA 到 MNA：只留下不能消去的电流

理想电压源使式 (5) 失败，但并不需要退回完整 STA。MNA 的折中是：

```text
group 1：电流可由支路电压消去的元件；其电流记 i1。
group 2：电流不能或不应消去的元件；其电流保留为未知量 i2。
```

标准 MNA 至少保留所有独立/受控电压源电流；还保留 CCVS、CCCS 的控制电流，以及需要输出的支路电流。动态 MNA 中也保留电感电流。按这个分组把列分开：

\[
i=\begin{bmatrix}i_1\\i_2\end{bmatrix},\quad
u=\begin{bmatrix}u_1\\u_2\end{bmatrix},\quad
A=[\,A_1\;A_2\,].
\]

对 group 1，关键是其方程可整理为

\[
i_1+Z_{12}i_2=Y_{11}u_1+Y_{12}u_2+s_1.\tag{11}
\]

对 group 2，保留一般形式

\[
Z_{22}i_2=Y_{21}u_1+Y_{22}u_2+s_2.\tag{12}

\]

再把 KCL/KVL 分块：

\[
A_1i_1+A_2i_2=0,
\qquad
u_1=A_1^Tv,\quad u_2=A_2^Tv.
\tag{13}

\]

先由式 (11) 消去 \(i_1\)，再代入式 (13)，得到每个非地节点一行 KCL：

\[
\left(A_1Y_{11}A_1^T+A_1Y_{12}A_2^T\right)v
+\left(A_2-A_1Z_{12}\right)i_2
=-A_1s_1.
\tag{14}

\]

再对每个 group 2 元件，从它自己的方程式 (12) 出发、仅消去支路电压：

\[
-\left(Y_{21}A_1^T+Y_{22}A_2^T\right)v+Z_{22}i_2=s_2.
\tag{15}

\]

合并即 Najm 的一般线性 MNA：

\[
\boxed{
\begin{bmatrix}
A_1Y_{11}A_1^T+A_1Y_{12}A_2^T & A_2-A_1Z_{12}\\
-Y_{21}A_1^T-Y_{22}A_2^T & Z_{22}
\end{bmatrix}
\begin{bmatrix}v\\i_2\end{bmatrix}
=
\begin{bmatrix}-A_1s_1\\s_2\end{bmatrix}.
}\tag{MNA}
\]

它与 STA 的关系现在很明确：

```text
STA：保留 i、u、v。
NA ：用 i=Yu+s 和 u=A^T v，消去全部 i、u；但不能容纳理想电压源。
MNA：总能用 KVL 消去全部 u；只消去 group 1 的 i1，保留 group 2 的 i2，
     并为每个 i2 加上该元件的支路方程。
```

无受控源且 group 2 中没有电流源时，常见形式进一步化为

\[
\begin{bmatrix}
A_1Y_{11}A_1^T&A_2\\
-A_2^T&Z_{22}
\end{bmatrix}
\begin{bmatrix}v\\i_2\end{bmatrix}
=
\begin{bmatrix}-A_1s_1\\s_2\end{bmatrix}.
\]

符号会随支路方向和元件方程的移项而变化，但“上半是节点 KCL、下半是保留支路的元件/KVL 约束”不变。

## 7. 为什么现在可以 stamp：以电阻为例

第 5.2 节已经严格证明：MNA/NA 上半部分的每一行就是相应非地节点的 KCL。因此组装矩阵时无需显式相乘 \(AYA^T\)，只需让每个元件把它对相关 KCL 和自身方程的局部贡献加进去。

设电阻 \(R\) 接在节点 \(p\)（正端）和 \(q\)（负端）之间，\(g=1/R\)，电流方向 \(p\to q\)：

\[
i_R=g(v_p-v_q).
\]

它在节点 \(p\) 的 KCL 中以 \(+i_R\) 出现，在节点 \(q\) 中以 \(-i_R\) 出现：

\[
\begin{aligned}
\text{node }p:&\quad +g v_p-g v_q,\\
\text{node }q:&\quad -g v_p+g v_q.
\end{aligned}

\]

于是局部 stamp 正是

\[
\begin{array}{c|cc}
 &v_p&v_q\\ \hline
\mathrm{KCL}(p)&+g&-g\\
\mathrm{KCL}(q)&-g&+g
\end{array}
\]

即

\[
G_{pp}\mathrel{+}=g,\quad G_{pq}\mathrel{-}=g,\quad
G_{qp}\mathrel{-}=g,\quad G_{qq}\mathrel{+}=g.
\]

若 \(p\) 或 \(q\) 是地，就删掉相应的地节点行/列，只保留非地节点有关项。这与式 (10) 中 \(a_ka_k^Tg\) 的贡献完全相同，其中 \(a_k\) 是 \(A\) 的第 \(k\) 列。

电压源等 group 2 元件则除了在上半 KCL 中通过其未知电流 \(i_2\) 贡献 \(A_2\) 的一列，还会在下半留下自己的电压约束。这就是 `notes/basis/MNAstamp.md` 中各种器件 stamp 的共同来源；接下来应在那篇笔记中按器件逐一展开，而不必再重复这一条图论到 MNA 的主线。

## 附录：正文引用的两个 LADR 定理

4.3 节用到了 LADR 的 7.6(b) 和 6.49。这里把证明概述出来。

### A.1 LADR 7.6(b)：\(\operatorname{range} T^* = (\operatorname{null} T)^\perp\)

**定理** 设 \(V, W\) 是有限维内积空间，\(T: V \to W\) 是线性映射，\(T^*: W \to V\) 是其伴随。则

\[
\operatorname{range} T^* = (\operatorname{null} T)^\perp.
\]

> 左端是 \(V\) 的子空间（"哪些向量能被 \(T^*\) 打到"），右端是 \(V\) 中与 \(\operatorname{null} T\) 正交的全体向量。

**证明**

**(i) \(\operatorname{range} T^* \subseteq (\operatorname{null} T)^\perp\)**

任取 \(w = T^* y \in \operatorname{range} T^*\)（\(y \in W\)）。对任意 \(x \in \operatorname{null} T\)（即 \(T x = 0\)），

\[
\langle x, w \rangle
= \langle x, T^* y \rangle
= \langle T x, y \rangle
= \langle 0, y \rangle
= 0.
\]

故 \(w \in (\operatorname{null} T)^\perp\)。

**(ii) 维数相等**

这一步的关键是证明 \(\dim \operatorname{range} T^* = \dim \operatorname{range} T\)（它们分别是 \(V\) 和 \(W\) 的子空间，但维数相同）。需要先调用 7.6(a) 作为引理，再加一次正交补维数公式。

**引理（LADR 7.6(a)）**：\(\operatorname{null} T^* = (\operatorname{range} T)^\perp\)。

> 这个方向的证明与 (i) 几乎相同：\(x \in \operatorname{null} T^*\) ⇔ \(T^* x = 0\) ⇔ 对一切 \(y\)，\(\langle T^* x, y \rangle = 0\) ⇔ 对一切 \(y\)，\(\langle x, T y \rangle = 0\) ⇔ \(x \in (\operatorname{range} T)^\perp\)。

现在算维数。对 \(T^*: W \to V\) 用秩-零化度定理：

\[
\dim \operatorname{null} T^* + \dim \operatorname{range} T^* = \dim W.
\tag{a}
\]

由 7.6(a)，\(\operatorname{null} T^* = (\operatorname{range} T)^\perp\)，再对子空间 \(\operatorname{range} T \subseteq W\) 用正文维数公式（A.2 式 6.49 的推论）：

\[
\dim \operatorname{null} T^*
= \dim (\operatorname{range} T)^\perp
= \dim W - \dim \operatorname{range} T.
\tag{b}
\]

将 (b) 代入 (a)：

\[
(\dim W - \dim \operatorname{range} T) + \dim \operatorname{range} T^* = \dim W,
\]

消去 \(\dim W\) 即得

\[
\boxed{\dim \operatorname{range} T^* = \dim \operatorname{range} T}.
\]

最后对 \(T: V \to W\) 用秩-零化度定理：\(\dim \operatorname{range} T = \dim V - \dim \operatorname{null} T\)。同时由正交补维数公式，

\[
\dim (\operatorname{null} T)^\perp
= \dim V - \dim \operatorname{null} T.
\]

因此

\[
\dim \operatorname{range} T^*
= \dim \operatorname{range} T
= \dim V - \dim \operatorname{null} T
= \dim (\operatorname{null} T)^\perp.
\]

**(iii) 包含 + 等维 → 相等**

(i) 给出子空间包含，(ii) 给出二者维数相同。有限维内积空间中，子空间包含且等维则必然相等。故

\[
\operatorname{range} T^* = (\operatorname{null} T)^\perp.
\]

> 回到电路语境：\(T = T_A\) 是 reduced incidence matrix \(A\) 作用于电流列，\(\operatorname{null} T_A = \mathcal C\)（cycle space），\(\operatorname{range} T_A^* = \operatorname{range} A^T = \mathcal B\)（bond space）。定理直接给出 \(\mathcal B = \mathcal C^\perp\)。注意第 (i) 步正是 4.3.2 中 Tellegen 定理（式 4d）的抽象版本：每一个被 \(A^T\) 打到的电压向量，都与所有满足 \(Ai = 0\) 的电流向量正交。定理反过来保证 **凡是与所有合法电流正交的电压向量，一定能写成一个节点电压向量被 \(A^T\) 打出的形式**——即必定满足 KVL。这正是 Tellegen 只给出包含、但没给反向的部分。

---

### A.2 LADR 6.49：\(V = U \oplus U^\perp\)

**定理** 设 \(U\) 是有限维内积空间 \(V\) 的子空间，则

\[
V = U \oplus U^\perp.
\]

**证明**

**(i) \(U \cap U^\perp = \{0\}\)**

若 \(u \in U \cap U^\perp\)，则 \(\langle u, u \rangle = 0\)。由内积的正定性，\(u = 0\)。

**(ii) \(V = U + U^\perp\)**（任一 \(v\) 可分解成"属于 \(U\) 的分量 + 属于 \(U^\perp\) 的分量"）

取 \(U\) 的一组标准正交基 \(e_1, \ldots, e_m\)（Gram–Schmidt 保证存在）。对任意 \(v \in V\)，构造

\[
u = \sum_{i=1}^m \langle v, e_i \rangle e_i \in U,
\qquad
w = v - u.
\]

只需验证 \(w \in U^\perp\)：对每个基向量 \(e_i\)，

\[
\langle w, e_i \rangle
= \langle v, e_i \rangle - \sum_{j=1}^m \langle v, e_j \rangle \langle e_j, e_i \rangle
= \langle v, e_i \rangle - \langle v, e_i \rangle
= 0.
\]

由于 \(e_1, \ldots, e_m\) 张成 \(U\)，\(w\) 与 \(U\) 中一切向量正交，故 \(w \in U^\perp\)。于是 \(v = u + w\) 给出所需的直和分解。这两个条件合起来就是直和的定义，定理得证。

> 回到电路：\(V = \mathbb R^m\)（支路坐标空间），\(U = \mathcal C\)（cycle space）。定理给出 \(\mathbb R^m = \mathcal C \oplus \mathcal C^\perp\)，再配合 A.1 的 \(\mathcal C^\perp = \mathcal B\)，得到正文中的式 (4f)：\(\mathbb R^m = \mathcal C \oplus \mathcal B\)。
