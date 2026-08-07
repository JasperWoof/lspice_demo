# PTA 学习笔记：把难收敛的 DC 问题变成会停下来的伪动态过程

PTA 是 pseudo-transient analysis，中文常叫“伪瞬态分析”。它的目的不是求真实的时间响应，而是求 DC operating point：

\[
F(x)=0.
\]

这里 \(x\) 是 MNA 未知量向量，包含非地节点电压和必要的支路电流；\(F(x)\) 是原始 DC MNA 的残差。PTA 的思路很朴素：如果直接 Newton 求静态平衡点不稳定、来回跳或卡住，就先人为给这个纯代数电路加入“惯性”，让它沿一条伪时间轨迹慢慢走向平衡。等伪动态停下时，动态项自动消失，留下的就是原 DC 方程。

```text
原问题：        F(x) = 0

加入人工动态：  D dx/dτ + F(x) = 0

伪时间走到稳态：dx/dτ -> 0
                因而 F(x) -> 0
```

\(\tau\) 是伪时间，不是电路真实时间。PTA 输出的中间轨迹没有物理波形意义；我们只关心它最后是否停在原电路的一个 DC 工作点。

## 1. PTA 要解决什么问题

DC operating point 的本质是一组非线性代数方程。以节点电压、支路电流组成的向量 \(x\) 为未知量，MNA 可记为：

\[
F(x)=0.
\]

Newton-Raphson 在第 \(k\) 轮取 \(x^{(k)}\)，解：

\[
J_F\bigl(x^{(k)}\bigr)\Delta x
=-F\bigl(x^{(k)}\bigr),
\]

再更新：

\[
x^{(k+1)}=x^{(k)}+\Delta x.
\]

若初值已经在某个解的局部吸引域内，而且 \(J_F\) 条件良好，Newton 的局部二次收敛非常快。但真实晶体管电路常出现下面的情况：

- 指数器件使 Jacobian 在不同工作区变化很剧烈；
- 正反馈、锁存器、施密特触发器有多个工作点；
- 初值离目标解太远，完整 Newton step 跨过了本应逐渐经过的区域；
- 线性化后的方程接近奇异，或 Newton 在两个区域之间往返；
- 直接 NR、damped NR、source stepping、gmin stepping 都失败。

PTA 不是把 \(F\) 改成另一条 homotopy 曲线，也不是把源缩小后再恢复。它保留原 DC 方程 \(F\)，但给求解过程加一个伪动态项，使更新不再能在一次 Newton 中任意跳远。

## 2. 先区分三个“时间”

项目里已经有真实 transient。PTA 与真实 transient 的数值形式相像，但目标完全不同。

| 名称 | 自变量 | 动态元件 | 中间结果是否有物理意义 | 终点 |
| --- | --- | --- | --- | --- |
| DC | 无 | 真实 C 开路、真实 L 短路 | 无 | \(F(x)=0\) |
| 真实 transient | 真实时间 \(t\) | 真实器件电荷、真实 C/L | 有 | 整段波形 |
| PTA | 伪时间 \(\tau\) | 人工 pseudo C/L 或等价 \(D\) | 无 | 原 DC 解 |

因此 PTA 不能直接复用真实 transient 的物理状态：

```text
真实 transient：要保留器件真实电荷、真实电感电流和真实历史电流。

PTA：          真实 C/L 在 DC 中仍按开路/短路处理；
               另行维护人工 pseudo-element 的历史状态。
```

两者可以复用的，是更底层的能力：每步组装 MNA、非线性 companion、Newton、稀疏 LU、步长成功/失败后的回滚。

更重要的是，PTA **不先求原电路的 DC initial operating point**。如果先要求解 \(F(x)=0\) 才能开始 PTA，就已经把 PTA 要解决的问题重新求了一遍，形成循环。

PTA 的初态是人为指定的伪初态，例如：

```text
全部节点电压、支路电流取 0；
或使用调用者给出的初值；
或使用前一个失败收敛策略留下的有限解作为初值。
```

对于 pseudo capacitor，直接指定初始电压；对于 pseudo inductor，直接指定初始电流。它们的作用正是把原来的代数问题变成一个允许从任意 \(x_0\) 出发的初值问题：

\[
D\frac{dx}{d\tau}+F(x)=0,
\qquad x(0)=x_0.
\]

这里并不要求 \(F(x_0)=0\)。第一个隐式伪时间步会解：

\[
F(x_1)+\frac{D}{h_0}(x_1-x_0)=0,
\]

从而把任意初态向伪动态轨迹拉过去。真实 transient 的“默认先求 DC operating point”只是 SPICE 为得到物理一致初态的常规选择；PTA 必须绕开这一步，不能调用该流程。

## 3. 从标量例子理解伪动态

先只看一个未知量 \(v\)。原 DC 方程是：

\[
f(v)=0.
\]

PTA 人为加一个 pseudo capacitor \(C_p>0\)，得到：

\[
C_p\frac{dv}{d\tau}+f(v)=0.
\]

如果 \(f(v)>0\)，则 \(dv/d\tau<0\)；如果 \(f(v)<0\)，则 \(dv/d\tau>0\)。只要构造出的伪动态在该平衡点附近稳定，\(v\) 就会逐渐向 \(f(v)=0\) 的位置移动。

对一个伪时间步 \(h=\Delta\tau\) 使用 Backward Euler：

\[
C_p\frac{v_{n+1}-v_n}{h}+f(v_{n+1})=0.
\]

整理为：

\[
f(v_{n+1})+\frac{C_p}{h}v_{n+1}
=\frac{C_p}{h}v_n.
\]

它正好是：

```text
原 DC 方程
+ 一个导纳 C_p/h
+ 一个由上一伪时间点 v_n 决定的历史电流源。
```

当 \(h\) 很小时，\(C_p/h\) 很大，新的 \(v_{n+1}\) 被强烈拉在旧值 \(v_n\) 附近，更新稳定但慢。当 \(h\) 逐渐变大，人工导纳 \(C_p/h\) 逐渐变小，方程越来越接近原来的 \(f(v)=0\)。

这就是 PTA 的两阶段直觉：

```text
小伪步：像稳定、保守的隐式动态过程，避免跳远。

大伪步：人工动态影响变弱，逐渐恢复成快速的 DC/Newton 求解。
```

## 4. 一般向量形式

对整个 MNA 未知量向量 \(x\)，引入人工“质量矩阵” \(D\)：

\[
D\frac{dx}{d\tau}+F(x)=0.
\]

\(D\) 不是原电路真实的电容/电感矩阵，而是由 pseudo-elements 决定。最简单的选择是：

\[
D=
\begin{bmatrix}
C_p I & 0\\
0 & 0
\end{bmatrix}.
\]

它只给非地节点电压加 pseudo capacitance，不给支路电流未知量加伪动态。更完整的电路 PTA 则还会给某些支路电流配 pseudo inductance，于是 \(D\) 的对应块也非零。

用 Backward Euler 离散：

\[
\frac{D}{h_n}(x_{n+1}-x_n)+F(x_{n+1})=0.
\]

定义本伪步要解的方程：

\[
R_n(x)
=F(x)+\frac{D}{h_n}(x-x_n).
\]

于是第 \(n\) 个伪时间步不是直接解 \(F(x)=0\)，而是解：

\[
R_n(x_{n+1})=0.
\]

注意 \(x_n\) 是已经接受的上一个伪时间点，不是当前内层 Newton 的上一轮迭代值。

## 5. 一个伪时间步内的 Newton 到底解什么

设当前伪步的 Newton 点为 \(x^{(k)}\)。对 \(R_n\) 线性化：

\[
R_n(x^{(k)}+\Delta x)
\approx
R_n(x^{(k)})+
\left[J_F(x^{(k)})+\frac{D}{h_n}\right]\Delta x.
\]

令线性化残差为零，得到：

\[
\left[J_F(x^{(k)})+\frac{D}{h_n}\right]\Delta x
=-F(x^{(k)})-\frac{D}{h_n}(x^{(k)}-x_n).
\]

这就是 PTA 每个伪步的 Newton 方程。

与普通 DC Newton 相比，多出的只有两部分：

\[
\boxed{\frac{D}{h_n}}
\]

进入 Jacobian/MNA 矩阵，以及：

\[
\boxed{\frac{D}{h_n}x_n}
\]

进入 RHS 历史项。

因此 PTA 并不要求新的线性求解器。KLU 仍然只看到一轮 CSC 矩阵和 RHS；非线性器件仍然照常生成本轮 companion model。

## 6. 在 MNA 中如何看这两项

以某个非地节点 \(i\) 的 pseudo capacitor \(C_{p,i}\) 为例。对当前伪步 \(h_n\)：

\[
g_{p,i}=\frac{C_{p,i}}{h_n}.
\]

它的 BE companion 是：

\[
i_{p,i}=g_{p,i}v_i-g_{p,i}v_{i,n}.
\]

所以 MNA stamp 为：

\[
A_{ii}\mathrel{+}=g_{p,i},
\qquad
b_i\mathrel{+}=g_{p,i}v_{i,n}.
\]

这和 ground gmin stepping 的矩阵位置一样，都是节点对角线；但它们的含义不同：

| 方法 | 对角项 | RHS 历史项 | 参数最终如何消失 |
| --- | --- | --- | --- |
| Ground gmin | \(g_{\min}\) | 无 | 人为把 \(g_{\min}\to0\) |
| PTA pseudo C | \(C_p/h_n\) | \((C_p/h_n)v_{i,n}\) | 伪稳态时 \(v_{i,n+1}-v_{i,n}\to0\)，两项相消；增大 \(h_n\) 只会加快这一过程 |

若有 pseudo inductor，形式也完全对偶。对支路电流 \(i_b\) 加 pseudo inductance \(L_p\)，其离散关系会在对应的支路方程中给出 \(L_p/h_n\) 的对角项与 \((L_p/h_n)i_{b,n}\) 的历史项。

## 7. 为什么理论上最终还是原 DC 解

PTA 的稳态条件是：

\[
\frac{dx}{d\tau}=0.
\]

代回伪动态方程：

\[
D\frac{dx}{d\tau}+F(x)=0
\quad\Longrightarrow\quad
F(x)=0.
\]

所以只要伪轨迹真的收敛到一个静止点，那个静止点一定是原始 DC working point。

但反过来不能说所有 DC 解都会被 PTA 找到：

- PTA 从给定初值出发，只会走进该人工伪动态的某个吸引域；
- 多稳态电路可能有多个 DC 解，PTA 通常返回其中一个；
- 某个原 DC 解在人工动态下也可能不是稳定吸引点；
- 选择 pseudo-element 的位置和数值会改变伪轨迹以及它的吸引域。

因此 PTA 是“找一个稳态解”的强力 fallback，不是多解枚举算法。要系统追踪多个解，仍应使用 homotopy + pseudo-arclength。

## 8. PTA 的收敛必须分三层看

这是实现时最关键的区分。

### 8.1 内层 Newton 是否收敛

固定 \(x_n\)、\(h_n\) 后，内层 Newton 解的是伪步方程：

\[
R_n(x)=0.
\]

这表示“本伪时间步是否可被隐式地走完”。若失败：

```text
丢弃这个候选伪步；
恢复已接受状态 x_n；
减小 h_n；
重新尝试同一个伪步。
```

这一步可用普通 Newton，失败后再用 Armijo-damped Newton，和当前 transient 的每个真实时间步一样。

### 8.2 本伪步是否接受

内层收敛不代表一定要让下一步继续变大。一个实用控制器会观察：

- 本步 Newton 迭代次数；
- 是否触发过 Armijo damping；
- 原 DC 残差 \(\|F(x_{n+1})\|\) 是明显下降还是停滞；
- 是否出现非有限值、奇异矩阵或反复回退。

最简单的迭代数控制是：

```text
Newton 迭代很少：      下一步增大 h；

迭代数适中：           保持 h；

迭代数太多或本步失败： 回滚，并减小 h。
```

这不是 LTE 控制。真实 transient 的 LTE 要控制物理波形误差；PTA 的中间轨迹没有物理精度目标，步长控制只服务于“稳定且尽快到达 DC 平衡”。

另一类常见控制是 SER（switched evolution relaxation）风格：若原残差下降，则按残差下降比例放大伪步长，例如：

\[
h_{n+1}
=\min\left(h_{\max},
h_n\frac{\|F(x_n)\|}{\|F(x_{n+1})\|}\right).
\]

实际实现必须对增长倍率设上限，且在残差未下降时回退或缩步；不能机械地相信这个比值。

### 8.3 PTA 是否已经找到 DC 解

绝不能只检查伪方程残差 \(\|R_n(x_{n+1})\|\)。因为在有限 \(h_n\) 时完全可能有：

\[
R_n(x_{n+1})=0,
\qquad
F(x_{n+1})\ne0.
\]

它只说明伪动态方程在这一小步自洽，不说明原 DC 已经平衡。

外层终止必须检查原始 DC 残差：

\[
\|F(x_n)\|\le \varepsilon_F.
\]

同时检查伪轨迹确实已经基本停止：

\[
\frac{\|x_n-x_{n-1}\|}{\text{对应变量容差}}
\le \varepsilon_x.
\]

实践中以原始 \(F\) 为主，更新量为辅。否则在 \(h\) 很小、人工动态很强时，\(x_{n+1}\) 变化很小也可能只是“被 pseudo C 暂时钉住”，而不是已经到达 DC 解。

## 9. Honbun 2.3 中的两类传统 PTA

传统 PTA 分成两类。共同流程是：把 pseudo-element 插入原 DC 电路，从人为指定的伪初态出发作 transient；当 pseudo-element 的电压/电流不再变化时，把该状态作为原电路 DC 解。这里不要求、也不能先求原电路的 DC initial operating point。

### 9.1 常值 pseudo-C / pseudo-L PTA

第一类的 pseudo-C/L 在整段伪瞬态中取常数，按**支路的电流/电压定义方式**插入，而不是把所有节点接地：

| 原支路 | 插入元件 | 位置 |
| --- | --- | --- |
| 独立或非线性的电流定义支路 | pseudo-C | 并联在支路两端 |
| 独立或非线性的电压定义支路 | pseudo-L | 串联在支路中 |

描述的 SPICE 实现为：独立 I 源并 1 F pseudo-C，独立 V 源串 1 H pseudo-L，BJT 的非线性支路使用其结电容作为 pseudo-C；初始条件选为使伪瞬态初始解为零。每一伪步用 Backward Euler 形成非线性 MNA 子问题。一个具体的步长规则是：Newton 超过 10 次，步长除以 8；少于 5 次，步长加倍。停止条件是电压源/pseudo-L 电压小于 \(10^{-9}\)，且电流源/pseudo-C 电流小于 \(10^{-12}\)。这些是经验阈值；本项目仍应以无 pseudo stamp 的 \(\lVert F(x)\rVert\) 和状态更新量作最终判据。

常值元件并不需要参数趋零：伪稳态时 \(i_C=C\dot v=0\)、\(v_L=L\dot i=0\)，并联 pseudo-C 等价开路、串联 pseudo-L 等价短路，故原 DC 方程恢复。

### 9.2 时变对地 pseudo-C PTA

第二类只使用随伪时间减小的 pseudo-C，插入规则是：

\[
\boxed{\text{每一个非地节点与地之间各插一只 pseudo-C。}}
\]

这才是“每节点对地加电容”的传统 time-varying PTA。小电容提供节点对角线上的动态 companion 导纳，使矩阵更接近对角占优；电容随伪时间变小，辅助作用逐渐退出。它对强耦合电路或本身有大 C/L 的电路常有效，但可能需要很长伪时间。

Honbun 的设定是：独立 V/I 源从指定值开始，其余节点初值为零；原电路的电感、电容（含寄生）在 PTA 期间 operative。文中还提到 dynamic-ramping 变体：电源在 rise time 内升到标称值，再经历 settle time。

收敛的层次仍相同：内层 Newton 失败则回滚并缩小 \(h\)，成功则按 Newton 工作量或原 DC 残差调整 \(h\)，终止时必须检查原始 \(\lVert F(x)\rVert\) 和相邻伪时间状态。新增动态可能形成振荡环路；一旦伪电路不 settle，PTA 就失败。

### 9.3 不要混同这两类 \(D\)

| | 常值 C/L PTA | 时变对地 C PTA |
| --- | --- | --- |
| 选择位置 | 电流/电压定义的支路 | 每个非地节点 |
| 动态状态 | 支路电压与支路电流 | 节点电压 |
| 辅助项的 DC 极限 | C 开路、L 短路 | C 变小且稳态电流为零 |

第一类是 CEPTA 的直接前身；第二类是全节点对地 RVC 思路。两者虽然都可概括为 \(D\dot x+F(x)=0\)，但 \(D\) 的结构、危险模态和适合的器件位置不同。
