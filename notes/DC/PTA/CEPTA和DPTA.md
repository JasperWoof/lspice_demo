# CEPTA 和 DPTA

## 1. 从 DC 方程到普通 PTA

设 DC 工作点问题写为

\[
F(x)=0.
\]

其中 \(x\) 是 MNA 未知量，包含非地节点电压以及电压型支路的支路电流。

普通 pseudo-transient analysis（PTA）不直接求这个代数方程，而是人为加入伪电容和伪电感，将问题改成伪动态系统：

\[
D\dot x+F(x)=0.
\]

这里的 \(\tau\) 是伪时间，不是物理瞬态时间；\(D\) 表示伪电容和伪电感在 MNA 变量上的作用。

- 对电流型支路，可并联伪电容，使其电压成为带记忆的状态；
- 对电压型支路，可串联伪电感，使其电流成为带记忆的状态。

若伪电路最终静止，\(\dot x=0\)，则伪元件的贡献为零，立刻得到原方程 \(F(x)=0\)。因此 PTA 改变的是到达工作点的路径，不是最终目标。

以 Backward Euler 离散：

\[
\dot x_{n+1}\approx\frac{x_{n+1}-x_n}{h_{n+1}},
\]

第 \(n+1\) 个伪时间步需解

\[
F(x_{n+1})+
\frac{D}{h_{n+1}}(x_{n+1}-x_n)=0.
\]

对这个子问题作 Newton 线性化，在内层第 \(q\) 次迭代有

\[
\left[J_F(x^{(q)})+\frac{D}{h_{n+1}}\right]\Delta x
=-F(x^{(q)})-
\frac{D}{h_{n+1}}(x^{(q)}-x_n).
\]

\(D/h\) 一方面限制单步状态变化，另一方面给 Jacobian 加上动态项。小伪步稳定但推进慢；大伪步接近原始 NR，推进快但可能失去稳定性。

## 2. CEPTA：Compound Element PTA

CEPTA 的 compound 不是指增加很多伪元件，而是让每个伪元件带有耗散部分：

\[
\text{伪电容}\quad\longrightarrow\quad R_v(\tau)\text{ 与 }C_0\text{ 串联},
\]

\[
\text{伪电感}\quad\longrightarrow\quad G_v(\tau)\text{ 与 }L_0\text{ 并联}.
\]

两种复合支路是：

| 名称 | 拓扑 | Honbun 3.2.2 的插入位置 |
| --- | --- | --- |
| RVC | \(R_v(\tau)\) 与固定 \(C_0\) 串联 | 并联在独立/非线性电流源两端 |
| GVL | \(G_v(\tau)\) 与固定 \(L_0\) 并联 | 串联在独立/非线性电压源中 |

其中 \(R_v\) 是时变电阻，\(G_v\) 是时变电导。二者在伪时间中都增大，而不是衰减：RVC 因 \(R_v\to\infty\) 退出，GVL 因 \(G_v\to\infty\) 退出。

### 2.1 本项目采用的精确插入位置

图 3-1(d)--(g) 不能被理解成“对所有节点任意加电容”。图中的位置是：

| 对象 | CEPTA branch | 本项目的端点/变量 |
| --- | --- | --- |
| 独立电压源 \(V\) | GVL 串联 | 使用原有 \(I(V)\) 支路电流未知量，修改该源的电压约束行 |
| 独立电流源 \(I\) | RVC 并联 | I 源的正、负端节点 |
| BJT | 两条 RVC 并联 | B--C 与 B--E 支路（图 3-1(f)） |
| MOS | 两条 RVC 并联 | G--D' 与 G--S' 支路（图 3-1(g)）；\(D',S'\) 是模型含 RD/RS 时的内部端点 |

因此当前实现**不会**给每个非地节点接 RVC，也不会对普通 R/C/L、二极管、受控源或 MOS 的 body junction 自动加 RVC。论文的图画的是三端 MOS；项目的四端模型保留 bulk 原有 DC stamp，但按图中 gate--drain/source 两条位置加辅助支路。

### 2.2 RVC 的连续方程

设某电流型支路两端电压为 \(v_b\)，RVC 的支路电流为 \(i_p\)。由于 \(R_v\) 与 \(C_0\) 串联，电容电压为

\[
v_C=v_b-R_vi_p.
\]

电容关系是

\[
i_p=C_0\frac{dv_C}{d\tau}.
\]

代入得到

\[
i_p=C_0\frac{d}{d\tau}(v_b-R_vi_p)
=C_0\dot v_b-C_0R_v\dot i_p-C_0\dot R_vi_p.
\]

最后一项 \(-C_0\dot R_vi_p\) 很重要：它来自电阻随伪时间变化，不能把 \(R_v\) 当常数后直接套普通 RC 的 stamp。

### 2.3 RVC 的 Backward Euler companion

在 \(\tau_{n+1}\) 处，记 \(h=h_{n+1}\)，将上式作 Backward Euler 离散：

\[
\left(
\frac{h}{C_0}+R_v^{n+1}+h\dot R_v^{n+1}
\right)i_p^{n+1}
=v_b^{n+1}-v_b^n+R_v^{n+1}i_p^n.
\]

因此它可以写为

\[
i_p^{n+1}=G_{\mathrm{eq}}v_b^{n+1}+I_{\mathrm{eq}},
\]

其中

\[
G_{\mathrm{eq}}
=\left(
\frac{h}{C_0}+R_v^{n+1}+h\dot R_v^{n+1}
\right)^{-1},
\]

\[
I_{\mathrm{eq}}
=G_{\mathrm{eq}}
\left(R_v^{n+1}i_p^n-v_b^n\right).
\]

符号会随支路电流参考方向而改变，但结构不变：RVC 在每个伪时间步仍可作为“并联导纳 + 历史电流源” stamp 到 MNA。若 RVC 端点为 \(p,m\)，它贡献完整的两端 Norton stamp，而不是只加一个 \(A_{pp}\)：

\[
\begin{array}{ll}
A_{pp}=G_{\rm eq},& A_{pm}=-G_{\rm eq},\\
A_{mp}=-G_{\rm eq},& A_{mm}=G_{\rm eq},\\
b_p\mathrel{+}=-I_{\rm eq},&b_m\mathrel{+}=I_{\rm eq}.
\end{array}
\]

### 2.4 GVL 的连续方程与 companion

设 GVL 两端电压为 \(u\)，总支路电流为 \(i_p\)。其中并联电导的电流为 \(G_vu\)，所以电感电流为

\[
i_L=i_p-G_vu.
\]

电感关系为

\[
u=L_0\frac{di_L}{d\tau}
=L_0\frac{d}{d\tau}(i_p-G_vu).
\]

令 \(h=\tau_{n+1}-\tau_n\)，在 \(n+1\) 处使用 \(G_v\) 与 \(\dot G_v\)。Backward Euler 离散并整理为

\[
\left(\frac h{L_0}+G_v^{n+1}+h\dot G_v^{n+1}\right)u^{n+1}
=i_p^{n+1}-i_p^n+G_v^{n+1}u^n,
\]

即

\[
u^{n+1}=R_{\mathrm{eq}}i_p^{n+1}+V_{\mathrm{eq}},
\]

其中核心的等效串联电阻是

\[
R_{\mathrm{eq}}
=\left(
\frac{h}{L_0}+G_v^{n+1}+h\dot G_v^{n+1}
\right)^{-1}.
\]

其中

\[
V_{\mathrm{eq}}
=R_{\mathrm{eq}}\left(-i_p^n+G_v^{n+1}u^n\right).
\]

若 GVL 串在方向为 \(p\to m\) 的理想电压源 \(V_s\) 上，则原约束

\[
v_p-v_m=V_s
\]

变为

\[
v_p-v_m-R_{\mathrm{eq}}i_p=V_s+V_{\mathrm{eq}}.
\]

所以不必为 CEPTA 新增一个内部节点：既有的 \(I(V)\) 仍是串联支路电流，只需在该 MNA 约束行增加 \(-R_{\mathrm{eq}}\) 的对角项和 \(V_{\mathrm{eq}}\) 的 RHS 项。

### 2.5 为什么 CEPTA 消振且不改变 DC 解

CEPTA 令耗散参数随伪时间增长，例如

\[
R_v(\tau)=R_{v0}e^{\tau/T},
\qquad
G_v(\tau)=G_{v0}e^{\tau/T}.
\]

RVC、GVL 的品质因数趋势分别为

\[
Q_{\mathrm{RVC}}=\frac{1}{\omega C_0R_v},
\qquad
Q_{\mathrm{GVL}}=\frac{1}{\omega L_0G_v}.
\]

因此随 \(R_v,G_v\) 增大有 \(Q\to0\)：串联电阻和并联电导会耗散伪 \(C/L\) 网络中的能量，振荡逐渐衰减。

与此同时，复合伪支路会自动退出：

- \(R_v\to\infty\) 时，串联 \(R_v+C_0\) 的 RVC 支路开路；
- \(G_v\to\infty\) 时，\(L_0\parallel G_v\) 的 GVL 支路短路。

RVC 原本并联在电流型支路上，最终开路；GVL 原本串联在电压型支路中，最终短路。因此两者都不再改变原电路，最终剩下的仍是 \(F(x)=0\)。

CEPTA 的顺序是：先用 \(C_0,L_0\) 制造可追踪的伪动态，再用 \(R_v,G_v\) 耗散人工振荡，最后令伪支路拓扑上消失。

## 3. DPTA：Damped Pseudo-Transient Analysis

DPTA 保留纯伪电容和纯伪电感，连续方程仍然是

\[
D\dot x+F(x)=0.
\]

它不通过真实的 \(R_v,G_v\) 耗散伪能量，而是改变 \(\dot x\) 的离散方式，使离散递推关系具有更强的人工数值阻尼。

### 3.1 从普通 Backward Euler 到 k 步 DDF

普通 PTA 使用

\[
\dot x_{n+1}\approx\frac{x_{n+1}-x_n}{h_{n+1}}.
\]

DPTA 使用 \(k\) 步 damped differentiation formula（DDF）。令

\[
H_n^{(k)}=
\sum_{j=0}^{k-1}h_{n+1-j},
\]

则它近似为

\[
\dot x_{n+1}
\approx
\frac{x_{n+1}-x_{n+1-k}}{H_n^{(k)}}.
\]

它不是常规的 BDF（backward differentiation formula）。例如等步长 \(h\) 的 BDF2 是

\[
\dot x_{n+1}
\approx
\frac{3x_{n+1}-4x_n+x_{n-1}}{2h},
\]

目标是提高对真实 ODE 的积分精度；DDF-2 则是

\[
\dot x_{n+1}
\approx
\frac{x_{n+1}-x_{n-1}}{2h},
\]

它故意跳过紧邻的 \(x_n\)。DPTA 不追求精确复现伪时间轨迹，而是有意修改离散递推关系，使不希望的伪动态更容易被数值过程压制。

若 \(D\) 可逆，连续伪动态也可写成 \(\dot x=f(x,\tau)=-D^{-1}F(x)\)，DDF 于是写成

\[
x_{n+1}
=x_{n+1-k}
+f(x_{n+1},\tau_{n+1})H_n^{(k)}.
\]

但 MNA 常含代数变量，\(D\) 不必可逆；实现时应直接从 \(D\dot x+F(x)=0\) 离散。DPTA 的第 \(n+1\) 个伪步方程为

\[
F(x_{n+1})
+\frac{D}{H_n^{(k)}}
\left(x_{n+1}-x_{n+1-k}\right)=0.
\]

### 3.2 \(k=1\) 与 \(k=2\)

当 \(k=1\) 时：

\[
H_n^{(1)}=h_{n+1},
\qquad
x_{n+1-k}=x_n,
\]

所以 DPTA 完全退化为普通 PTA 的 Backward Euler。

当 \(k=2\) 时：

\[
\dot x_{n+1}
\approx
\frac{x_{n+1}-x_{n-1}}{h_{n+1}+h_n}.
\]

以电容为例：

\[
i_C^{n+1}
=C\frac{v_{n+1}-v_{n-1}}{h_{n+1}+h_n}.
\]

与普通 BE 的

\[
i_C^{n+1}=C\frac{v_{n+1}-v_n}{h_{n+1}}
\]

相比，DPTA 不只是换成更大的步长：它跳过紧邻历史点 \(x_n\)，改变了整个多步递推的稳定性与放大因子。这一离散递推性质才是所谓人工阻尼的来源，并不是电路中多出了一只物理电阻。

要精确看它改变了什么，考虑标量测试模态

\[
\dot q=\lambda q.
\]

先取等步长 \(h\)，记 \(z=h\lambda\)。DDF-\(k\) 给出

\[
q_{n+1}=q_{n+1-k}+kh\lambda q_{n+1},
\]

即

\[
(1-kz)q_{n+1}=q_{n+1-k}.
\]

令离散模态为 \(q_n=\xi^n\)，则

\[
(1-kz)\xi^k=1.
\]

因此 DDF-\(k\) 的 \(k\) 个离散放大根满足

\[
\xi_m
=(1-kz)^{-1/k}e^{j2\pi m/k},
\qquad
m=0,\ldots,k-1.
\]

对 \(k=1\)，这正是 BE：

\[
\xi=\frac1{1-z}.
\]

对 \(k=2\)，有两个根

\[
\xi_\pm
=
\pm(1-2z)^{-1/2}.
\]

负号对应一个逐步正负交替的寄生离散模态。特别地，若 \(\lambda=0\)，DDF-2 满足

\[
q_{n+1}=q_{n-1},
\]

所以常量模态和交替模态都不会自动消失。这说明 DDF 不是无条件更稳定的万能公式；它需要合适的起步、步长和实际残差终止条件。

若连续模态是纯振荡的 \(\lambda=j\omega\)，令 \(\Omega=h\omega\)，则每个 DDF-\(k\) 根的模为

\[
|\xi_m|
=
(1+k^2\Omega^2)^{-1/(2k)}.
\]

小 \(\Omega\) 下，

\[
\log |\xi_m|
\approx
-\frac{k}{2}\Omega^2.
\]

而 BE 有

\[
\log |\xi_{\mathrm{BE}}|
\approx
-\frac12\Omega^2.
\]

所以对低归一化频率的振荡模态，DDF-\(k\) 的首阶数值衰减确实比 BE 强约 \(k\) 倍；这就是 DPTA 名称中 damped 的主要离散机制。高频与寄生根的行为并不简单，因此不能把它概括为“任何频率都比 BE 更强阻尼”。

### 3.3 DPTA 的 Newton 方程

在 Newton 内层第 \(q\) 次迭代，对 DPTA 子问题线性化：

\[
\left[
J_F(x^{(q)})+\frac{D}{H_n^{(k)}}
\right]\Delta x
=-F(x^{(q)})
-\frac{D}{H_n^{(k)}}
\left(x^{(q)}-x_{n+1-k}\right).
\]

形式上与普通 PTA 完全相同，只是

\[
h_{n+1}\longrightarrow H_n^{(k)},
\qquad
x_n\longrightarrow x_{n+1-k}.
\]

因此实现 DPTA 需要保存至少 \(k\) 个伪时间历史状态。起步时历史点不够，通常先用 \(k=1\) 的普通 BE 建立历史。

### 3.4 最终为何仍回到原 DC 解

若伪系统已经静止，则

\[
x_{n+1}=x_n=\cdots=x_{n+1-k}.
\]

因此 DDF 项为零：

\[
\frac{D}{H_n^{(k)}}
\left(x_{n+1}-x_{n+1-k}\right)=0.
\]

剩下的就是

\[
F(x_{n+1})=0.
\]

## 4. CEPTA 与 DPTA 的关系

| | CEPTA | DPTA |
| --- | --- | --- |
| 主要改变处 | 伪电路拓扑 | 伪瞬态积分公式 |
| 阻尼来源 | 时变电阻/电导的物理耗散 | 多步差分的数值阻尼 |
| 伪元件 | RVC、GVL 复合支路 | 纯伪 \(C/L\) |
| 主要代价 | 额外元件、内部节点、stamp 与稀疏结构更复杂 | 需要多步历史、启动和多步稳定性处理 |
| 回到原 DC 的原因 | RVC 开路、GVL 短路 | 稳态时历史差分为零 |

两者不是同一种算法的两个阶段，而是两条不同的抗伪振荡路线。

当前 solver 已实现 CEPTA 的支路级版本：RVC/GVL 的位置按 2.1 选择，时变 companion 由 CEPTA 外层维护，原 DC MNA 与器件 DC companion 不被改写。DPTA 仍是后续工作；若 CEPTA 本身仍出现伪振荡，再为纯 PTA 引入多步历史、启动策略和离散稳定性处理。
