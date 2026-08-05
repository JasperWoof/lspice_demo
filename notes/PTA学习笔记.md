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

## 9. PTA 与现有 DC 策略的关系

| 策略 | 改动什么 | 路径的含义 | 终点保证 |
| --- | --- | --- | --- |
| Damped NR | 限制 Newton 更新长度 | 在原 \(F(x)=0\) 上更谨慎地走 | 成功即原 DC 解 |
| Source stepping | 缩放独立源 | 从零源问题延拓到完整源问题 | \(\lambda=1\) 时是原 DC 解 |
| Junction gmin | 给 PN 结加局部导纳 | 从较易收敛的器件特性延拓回来 | \(g_{\min}\to0\) 时是原 DC 解 |
| Ground gmin | 所有节点对地加导纳 | 从更不易奇异的网络延拓回来 | \(g_{\min}\to0\) 时是原 DC 解 |
| PTA | 加人工 \(D\dot x\) | 沿伪动态向平衡点松弛 | \(\dot x\to0\) 时是原 DC 解 |
| Homotopy | 构造辅助方程并追踪解曲线 | 沿 \(t\) 或弧长追踪 | 到 \(t=1\) 时是原 DC 解 |

从工程用途看，PTA 最像：

```text
ground gmin stepping 的“逐渐移除辅助项”
+ transient 的“每一步先隐式求解”
+ damped NR 的“失败就缩步并重试”。
```

但 PTA 没有 source stepping 那样明确的单参数电路族，也没有 homotopy 那样保证跨过折返的曲线追踪能力。它更像是一个强力的单解 fallback。

## 10. 在 lspice 中实现基础 PTA 的最小方案

当前工程已经有足够的层次，不需要改 parser、device model、KLU 或真实 transient 主流程。基础 PTA 可以作为 `component/dc` 中独立的一种单工作点策略。

### 10.1 不应修改的部分

```text
parse：        PTA 不引入新的网表语法。

device：       diode/BJT/MOS 仍只负责给当前 x 生成 DC companion。

MNA base：     DC 下真实 C 仍开路、真实 L 仍短路。

SparseLU/KLU： 仍接收本轮 CSC 的 A 和 b。

真实 transient：不复用其物理电荷状态，也不改变其 LTE 逻辑。

初始 operating point：PTA 不调用真实 transient 的 DC 初值求解流程；
                     PTA 自己从指定的伪初态 x_0 开始。
```

### 10.2 应新增的状态

PTA 外层只需要维护自己的状态：

```cpp
vector<double> acceptedX;       // 上一个已接受的伪时间点 x_n
double pseudoStep;              // h_n
vector<double> pseudoCap;       // 各节点的 C_p，可先统一取值
int acceptedSteps;
```

若未来加入 pseudo inductor，再增加对应支路电流的 \(L_p\) 和历史电流状态；这些仍属于 PTA，不属于物理 transient 的 `TransientState`。

### 10.3 每个伪步的 MNA 生成顺序

对内层 Newton 的当前试探点 \(x^{(k)}\)：

```text
1. 从线性 DC base clone 出一份 MNA；
2. 对 D/Q/M 在 x^(k) 生成普通 DC nonlinear companion；
3. 对每个非地节点 i，补 PTA stamp：
       g_i = C_p,i / pseudoStep
       A(i,i) += g_i
       b(i)   += g_i * acceptedX[i]
4. 压缩为 CSC；
5. 交给 KLU；
6. 得到本轮 Newton 更新。
```

第 3 步的位置应在完整 DC MNA 组装完成后。它是收敛策略的辅助项，不应该伪装成线性电路元件，也不应该散落进每个 nonlinear device 的 stamp 函数。

### 10.4 外层流程

```text
x = 初值
h = h_initial

while 未达到最大伪步数：
    oldX = x

    固定 oldX 和 h，建立 R(x)=F(x)+D(x-oldX)/h
    用 Newton；失败后再用 damped Newton 解 R(x)=0

    若本步失败：
        x = oldX
        h = h * shrink
        若 h < h_min：PTA 失败
        continue

    接受 candidate 为新的 x
    重新计算原始 DC residual ||F(x)||

    若原始 residual 已足够小：PTA 成功

    按本步 Newton 难度和 residual 变化更新 h
```

这里“重新计算原始 DC residual”必须用**没有 PTA stamp**的 `generateNonlinearMnaForIteration(...)`。否则检查到的是 \(R\)，不是 \(F\)。

### 10.5 初始参数应保守

第一版不追求自动选出最优 \(C_p\)。先使用统一、可配置的人工电容和简单步长规则：

```text
pseudoCapacitance = 常数 C_p
h_initial         = 小正数
h_min             = 防止无限缩步
h_max             = 防止过早退化成裸 Newton
grow              = 例如 2
shrink            = 例如 0.5
```

先在二极管、CMOS inverter、ring、latch 等已有压力网表上观察：

- 是否能解决某些 source/gmin 失败的 case；
- 是否会进入伪振荡；
- 是否在 \(h\) 增大后原始残差持续下降；
- 最终是否返回正确的原 DC residual；
- 与 source/gmin/homotopy 的总迭代次数和 KLU factor 次数相比如何。

只有当基础版的行为可解释，才值得进入 CEPTA 的器件局部 embedding、DPTA 的多步强阻尼公式、或更复杂的自适应 pseudo-element。
