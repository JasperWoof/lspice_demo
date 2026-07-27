# Charge/Flux 模型与多端动态器件学习笔记

参考：

- Farid N. Najm, *Circuit Simulation*, Chapter 5.7.5 Charge-Based and Flux-Based Models, 5.7.6 Multiterminal Elements

说明：这份笔记是 transient 的进阶部分。线性 RC/RLC transient 可以先不读这份；一旦要做非线性电容、MOS 电荷模型、动态多端器件，就必须认真处理 charge/flux conservation。

## 1. 为什么 C(v)dv/dt 不够

线性电容：

$$
i=C\frac{dv}{dt}
$$

非线性电容常写成：

$$
i=C(v)\frac{dv}{dt}
$$

但更根本的关系其实是：

$$
i=\frac{dq}{dt}
$$

其中 \(q\) 是电荷。

如果：

$$
q=q(v)
$$

则：

$$
i=\frac{dq}{dv}\frac{dv}{dt}=C(v)\frac{dv}{dt}
$$

理论上这两个式子等价。

但数值离散后，它们不一定等价。

## 2. Charge Conservation 问题

考虑一个非线性电容。

如果电压从 \(V\) 出发，绕了一圈后又回到 \(V\)：

$$
v(t_0)=V,\quad v(t_1)=V
$$

那么电荷也应该回到同一个值：

$$
q(t_0)=q(t_1)
$$

也就是说，总注入电荷应该为 0：

$$
\int_{t_0}^{t_1} i(t)dt=0
$$

如果数值方法导致一圈回来后电荷变了，就出现 charge non-conservation。

这里要区分两层。

device level 上的问题是：

```text
器件给出的动态电流，
不是某个一致的 charge 函数 q 的时间导数；
或者离散以后没有严格满足：

  ∫ i dt = q(t1) - q(t0)
```

circuit level 上，MNA/KCL 仍然可能被 Newton 解得很好。也就是说，每个时间点满足的是：

```text
sum of model currents = 0
```

但如果 device model current 本身已经是不守恒的动态电流，那么电路求解器只是忠实地求解了一组错误的 KCL 方程：

```text
KCL 守恒的是模型给出的电流账本；
如果模型电流和真实 charge 变化不一致，
最终电路结果就会体现为漂移、伪电流或错误波形。
```

典型表现：

```text
1. 器件层：电容在 DC 状态下出现非零动态电流。
2. 器件层：MOS terminal charge 分配不一致或累积错误。
3. 电路层：switched-capacitor 电路最终电压不符合电荷守恒。
4. 电路层：DRAM、采样保持电路的存储电压随时间漂移。
```

## 3. Capacitance-Based BE 离散

从：

$$
i=C(u)\frac{du}{dt}
$$

出发，用 BE：

$$
i_{n+1}=C(u_{n+1})\frac{u_{n+1}-u_n}{h}
$$

定义：

$$
g_C(u_{n+1})=
C(u_{n+1})\frac{u_{n+1}-u_n}{h}
$$

这叫 capacitance-based model。

问题在于：

```text
它离散的是 C(u) du/dt，
不是直接离散 q 的变化。
```

连续时间里，如果：

$$
C(u)=\frac{dq}{du}
$$

那么：

$$
C(u)\frac{du}{dt}
=
\frac{dq}{du}\frac{du}{dt}
=
\frac{dq}{dt}
$$

这一步没有问题。

但离散以后，从 \(u_n\) 到 \(u_{n+1}\) 是一个有限电压变化。真实电荷变化应该是：

$$
q(u_{n+1})-q(u_n)
=
\int_{u_n}^{u_{n+1}} C(u)\,du
$$

而 capacitance-based BE 使用的是：

$$
C(u_{n+1})(u_{n+1}-u_n)
$$

这等价于在电压方向上，对积分：

$$
\int_{u_n}^{u_{n+1}} C(u)\,du
$$

做了一个右端点矩形近似：

$$
\int_{u_n}^{u_{n+1}} C(u)\,du
\approx
C(u_{n+1})(u_{n+1}-u_n)
$$

所以它的问题不是 Newton 没有收敛。Newton 可以很好地收敛到：

$$
i_{n+1}=C(u_{n+1})\frac{u_{n+1}-u_n}{h}
$$

但这个方程本身只是在近似真实的 charge difference：

$$
\frac{q(u_{n+1})-q(u_n)}{h}
$$

如果 \(C(u)\) 在 \([u_n,u_{n+1}]\) 内变化很快，这个右端点矩形近似就会有明显误差，最终表现为 charge non-conservation。

一句话：

```text
capacitance-based 离散是在电压方向上对 C(u) 做矩形积分；
当 C(u) 变化过快时，它不能准确表示这一段的电荷变化。
```

## 4. Charge-Based BE 离散

从根本关系：

$$
i=\frac{dq}{dt}
$$

出发。

BE：

$$
i_{n+1}=\frac{q(u_{n+1})-q(u_n)}{h}
$$

定义：

$$
g_Q(u_{n+1})=\frac{q(u_{n+1})-q(u_n)}{h}
$$

这和 companion model 那份笔记的 section 10 是同一个 Newton 模板：

```text
先把动态元件在当前时间步写成 i = g(u)；
再在 Newton 第 k 轮把 g(u) 线性化成 G u + I。
```

Newton 线性化：

$$
i\approx g_Q(u^{(k)})+g_Q'(u^{(k)})(u-u^{(k)})
$$

因为：

$$
g_Q'(u)=\frac{1}{h}\frac{dq}{du}
$$

所以 companion model：

$$
i=G^{(k)}u+I^{(k)}
$$

其中：

$$
G^{(k)}
=
\frac{1}{h}
\frac{dq}{du}(u^{(k)})
$$

如果把：

$$
C_q(u)=\frac{dq}{du}(u)
$$

叫作小信号电容，那么也可以写成：

$$
G^{(k)}=\frac{C_q(u^{(k)})}{h}
$$

但这里的 \(C_q\) 只是 \(q\) 的导数，也就是 Newton Jacobian 里的等效导纳来源；它不是用来做：

$$
C(u_{n+1})(u_{n+1}-u_n)
$$

这种整段电荷变化近似的。

$$
I^{(k)}=
\frac{q(u^{(k)})-q(u_n)}{h}
-
\frac{1}{h}
\frac{dq}{du}(u^{(k)})u^{(k)}
$$

关键区别：

```text
RHS 历史项里出现 q(u_n) 和 q(u^{(k)})，
而不是只出现 C(u)。
```

这让数值积分更接近真实的电荷变化。

### 4.1 每次 Newton 迭代中两个模型如何变化

在同一个时间步 \(t_{n+1}\) 内，历史量固定：

$$
u_n,\quad q(u_n),\quad h
$$

Newton 迭代中变化的是当前时间点的猜测：

$$
u^{(0)},\quad u^{(1)},\quad u^{(2)},\dots
$$

每一轮 Newton 都会根据 \(u^{(k)}\) 重新生成一个线性 Norton companion：

$$
i\approx G^{(k)}u+I^{(k)}
$$

这里的 \(u\) 是这一轮线性方程里的未知量，解出来以后成为下一轮猜测 \(u^{(k+1)}\)。

capacitance-based 定义：

$$
g_C(u)=C(u)\frac{u-u_n}{h}
$$

第 \(k\) 轮 Newton 先计算函数值：

$$
g_C(u^{(k)})
=
C(u^{(k)})\frac{u^{(k)}-u_n}{h}
$$

再计算导数：

$$
g_C'(u^{(k)})
=
\frac{1}{h}
\left[
C'(u^{(k)})(u^{(k)}-u_n)+C(u^{(k)})
\right]
$$

所以这一轮的 Norton 形式是：

$$
i\approx G_C^{(k)}u+I_C^{(k)}
$$

其中：

$$
G_C^{(k)}
=
\frac{
C'(u^{(k)})(u^{(k)}-u_n)+C(u^{(k)})
}{h}
$$

$$
I_C^{(k)}
=
C(u^{(k)})\frac{u^{(k)}-u_n}{h}
-
G_C^{(k)}u^{(k)}
$$

因此 capacitance-based 每轮 Newton 更新的是：

```text
C(u^(k))
C'(u^(k))
G_C^(k)
I_C^(k)
```

它收敛以后满足的是：

$$
i_{n+1}
=
C(u_{n+1})\frac{u_{n+1}-u_n}{h}
$$

也就是用当前点的电容值乘整段电压变化。

charge-based 定义：

$$
g_Q(u)=\frac{q(u)-q(u_n)}{h}
$$

第 \(k\) 轮 Newton 先计算函数值：

$$
g_Q(u^{(k)})
=
\frac{q(u^{(k)})-q(u_n)}{h}
$$

再计算导数：

$$
g_Q'(u^{(k)})
=
\frac{1}{h}
\frac{dq}{du}(u^{(k)})
$$

所以这一轮的 Norton 形式是：

$$
i\approx G_Q^{(k)}u+I_Q^{(k)}
$$

其中：

$$
G_Q^{(k)}
=
\frac{1}{h}
\frac{dq}{du}(u^{(k)})
$$

$$
I_Q^{(k)}
=
\frac{q(u^{(k)})-q(u_n)}{h}
-
G_Q^{(k)}u^{(k)}
$$

因此 charge-based 每轮 Newton 更新的是：

```text
q(u^(k))
dq/du(u^(k))
G_Q^(k)
I_Q^(k)
```

它收敛以后满足的是：

$$
i_{n+1}
=
\frac{q(u_{n+1})-q(u_n)}{h}
$$

也就是直接用这一时间步的电荷差。

核心区别：

```text
capacitance-based:
  Newton 解的是 C(u_{n+1}) [u_{n+1}-u_n] / h。
  即使用 Newton 解得很准，这个方程本身仍然是电荷差的矩形近似。

charge-based:
  Newton 解的是 [q(u_{n+1})-q(u_n)] / h。
  dq/du 只出现在 Jacobian 里，用来生成每轮的等效导纳。
```

所以二者的 stamp 形式相同，都是：

$$
i\approx G^{(k)}u+I^{(k)}
$$

但 device/integrator 接口需要不同：charge-based 必须能拿到 \(q(u)\) 和 \(\frac{dq}{du}\)，不能只拿一个 \(C(u)\) 然后由 solver 自动做 \(C(u)\Delta u/h\)。

### 4.2 charge 模型到底给什么

从上面的 Newton 对比可以看出：stamp 形式不需要改，仍然是 Norton companion；真正需要改的是 device/integrator 接口。

理想的 charge-based device model 应该给：

```text
1. 大信号 charge:
   q(u)

2. charge 对端口电压的导数:
   dq/du
```

solver 使用方式是：

```text
大信号 transient 电流:
  用 [q(u_{n+1}) - q(u_n)] / h

Newton Jacobian:
  用 (dq/du)(u^(k)) / h
```

所以模型里仍然可能出现“capacitance”这个词，但它的含义要小心。

如果定义：

$$
C_q(u)=\frac{dq}{du}(u)
$$

那么 \(C_q\) 是 charge 函数的导数，也就是小信号电容。它用于 Newton Jacobian：

$$
G^{(k)}=\frac{C_q(u^{(k)})}{h}
$$

但它不是用来替代大信号电荷差的：

$$
q(u_{n+1})-q(u_n)
$$

也就是说，不应该把 transient 电流写成：

$$
i_{n+1}=C_q(u_{n+1})\frac{u_{n+1}-u_n}{h}
$$

除非你明确接受这只是对电荷差的矩形近似。

因此更准确的接口直觉是：

```text
model 给 Q 和 dQ/dV；
solver 用 Q 的时间差分算动态电流；
solver 用 dQ/dV 组 Newton Jacobian。
```

多端 MOS 中也是一样。模型应给 terminal charges：

$$
Q_g(v),\quad Q_d(v),\quad Q_s(v),\quad Q_b(v)
$$

以及 charge Jacobian：

$$
\frac{\partial Q_i}{\partial v_j}
$$

这些导数经常被叫作 capacitance matrix，但它们必须来自同一组 terminal charges \(Q_i\)。如果只是手工给一堆 \(C_{ij}\)，却没有一致的 \(Q_i\) 可以积分回去，就容易破坏 charge conservation。

### 4.3 \(q\) 也可能来自 \(C\) 的积分

charge-based model 不一定意味着物理测量或模型推导一开始就直接给出 \(q(u)\)。

很多时候，建模者最先掌握的可能是：

```text
测得的 C-V 曲线
拟合出来的 capacitance 表达式
某个工作区里的小信号电容模型
```

也就是先有：

$$
C(u)
$$

如果这个 \(C(u)\) 确实代表：

$$
C(u)=\frac{dq}{du}
$$

那么可以在 model 构造阶段定义：

$$
q(u)=q(u_{\mathrm{ref}})+\int_{u_{\mathrm{ref}}}^{u} C(\xi)\,d\xi
$$

这样 \(q(u)\) 当然可能是从 \(C(u)\) 积分出来的。

关键不是“绝对不能出现 \(C\)”，而是：

```text
积分 C -> q 这件事应该由 model 构造/模型评价层认真完成；
不要在 transient MNA 每个时间步里临时用 C(u_{n+1})Δu 做端点矩形近似。
```

model 层做这件事更合适，因为它可以：

```text
1. 对 C-V 数据做更高精度的数值积分。
2. 构造单值、连续、可导的 q(u)。
3. 保证 q(u) 和 dq/du 彼此一致。
4. 对多端 MOS 做 terminal charge partition。
5. 保证 Qg+Qd+Qs+Qb=0。
```

而 transient solver 每一步只有：

```text
当前步长 h
上一时间点 u_n
当前 Newton 猜测 u^(k)
```

如果这时才用：

$$
C(u^{(k)})(u^{(k)}-u_n)
$$

去近似电荷差，本质上就是在电压方向做右端点矩形积分。这个近似会依赖时间步和当前迭代点，遇到强非线性 \(C(u)\) 时误差可能很明显。

因此更合理的分工是：

```text
physical/device layer:
  描述 C/Q 的物理关系。

model construction layer:
  从 C 构造一致的 Q，或者直接拟合 Q；
  同时提供 dQ/dV。

solver layer:
  不重新发明电荷积分；
  只用 Q 的时间差分算电流，
  用 dQ/dV 做 Newton stamp。
```

一句话：

```text
即使 q 最终来自 C 的积分，
这个积分也应该在模型构造阶段完成，
而不是在 MNA transient 步进中用端点矩形临时完成。
```

## 5. Charge-Based TR 离散

TR 可以从积分形式看：

$$
q_{n+1}-q_n=\int_{t_n}^{t_{n+1}}i(t)dt
$$

TR 近似：

$$
q(u_{n+1})-q(u_n)
\approx
\frac{h}{2}(i_{n+1}+i_n)
$$

整理：

$$
i_{n+1}
=\frac{2}{h}(q(u_{n+1})-q(u_n))-i_n
$$

定义：

$$
g_Q(u_{n+1})
=\frac{2}{h}(q(u_{n+1})-q(u_n))-i_n
$$

Newton 线性化：

$$
G^{(k)}
=
\frac{2}{h}
\frac{dq}{du}(u^{(k)})
$$

$$
I^{(k)}
=\frac{2}{h}(q(u^{(k)})-q(u_n))-i_n
-
\frac{2}{h}
\frac{dq}{du}(u^{(k)})u^{(k)}
$$

这仍然可以用 Norton stamp。

## 6. Flux-Based 电感模型

电感的根本关系是：

$$
v=\frac{d\phi}{dt}
$$

线性时：

$$
\phi=Li
$$

非线性时：

$$
\phi=\phi(i)
$$

如果只写：

$$
v=L(i)\frac{di}{dt}
$$

也会遇到类似的 flux conservation 问题。

更可靠的是直接离散磁通。

BE：

$$
v_{n+1}=\frac{\phi(i_{n+1})-\phi(i_n)}{h}
$$

TR：

$$
v_{n+1}=\frac{2}{h}(\phi(i_{n+1})-\phi(i_n))-v_n
$$

然后对 \(i_{n+1}\) 做 Newton 线性化。

## 7. 多端动态器件为什么更复杂

二端电容只有一个电压：

$$
q=q(u)
$$

MOSFET 这类多端器件的电荷依赖多个 terminal voltage：

$$
q=q(v_1,v_2,\dots,v_m)
$$

因此电流：

$$
i=\frac{dq}{dt}
=\sum_j \frac{\partial q}{\partial v_j}\frac{dv_j}{dt}
$$

这里的：

$$
C_j=\frac{\partial q}{\partial v_j}
$$

可能是 self capacitance，也可能是 mutual capacitance。

如果每个 mutual capacitance 都被当成独立二端电容，很容易破坏 charge conservation。

正确做法是：

```text
把这些电容看成多端器件自身 charge model 的一部分。
```

## 8. 多端 Charge-Based Companion

设某个端口电流来自：

$$
i=\frac{d}{dt}q(v)
$$

其中：

$$
v=
\begin{bmatrix}
v_1\\
v_2\\
\vdots
\end{bmatrix}
$$

BE：

$$
i_{n+1}=\frac{q(v_{n+1})-q(v_n)}{h}
$$

Newton 线性化：

$$
i\approx g_Q(v^{(k)})
+\sum_j
\frac{\partial g_Q}{\partial v_j}(v_j-v_j^{(k)})
$$

而：

$$
\frac{\partial g_Q}{\partial v_j}
=\frac{1}{h}\frac{\partial q}{\partial v_j}
$$

TR 则把 \(1/h\) 换成 \(2/h\)，并加入历史电流项。

所以多端 charge model 需要器件模型提供：

```text
1. q(v)
2. partial derivatives dq/dv_j
```

这比只提供 capacitance 数值更稳健。

## 9. 多端 charge-based companion 的统一形式

设一个 \(m\) 端动态器件的 terminal voltage 向量为：

$$
v=
\begin{bmatrix}
v_1\\
v_2\\
\vdots\\
v_m
\end{bmatrix}
$$

每个端子都有一个 terminal charge：

$$
Q(v)=
\begin{bmatrix}
Q_1(v)\\
Q_2(v)\\
\vdots\\
Q_m(v)
\end{bmatrix}
$$

这里约定 \(I_{Q,i}\) 是从电路节点流入器件第 \(i\) 个端子的电流，也就是 MNA KCL 里该器件贡献到第 \(i\) 个节点方程的电流。

端口动态电流为：

$$
I_Q=\frac{dQ}{dt}
$$

也就是：

$$
I_{Q,i}=\frac{dQ_i}{dt}
$$

模型还需要提供 charge Jacobian：

$$
C_Q(v)
=
\frac{\partial Q}{\partial v}
=
\begin{bmatrix}
\frac{\partial Q_1}{\partial v_1} & \frac{\partial Q_1}{\partial v_2} & \cdots & \frac{\partial Q_1}{\partial v_m}\\
\frac{\partial Q_2}{\partial v_1} & \frac{\partial Q_2}{\partial v_2} & \cdots & \frac{\partial Q_2}{\partial v_m}\\
\vdots & \vdots & \ddots & \vdots\\
\frac{\partial Q_m}{\partial v_1} & \frac{\partial Q_m}{\partial v_2} & \cdots & \frac{\partial Q_m}{\partial v_m}
\end{bmatrix}
$$

这个矩阵是 terminal charge 向量 \(Q(v)\) 的 Jacobian。它经常被叫作 capacitance matrix，但这个名字容易让人误以为它就是一堆二端电容；这个区别放到 section 12.1 里结合 MOS 例子再解释。

每个时间步里，Newton 线性化之后都要得到同一个形式：

$$
I_Q\approx J^{(k)}v+I_{\mathrm{eq}}^{(k)}
$$

然后 stamp 到 MNA：

$$
A_{\mathrm{local}}\mathrel{+}=J^{(k)}
$$

$$
b_{\mathrm{local}}\mathrel{-}=I_{\mathrm{eq}}^{(k)}
$$

这就是多端 charge-based companion model 的核心。

## 10. 多端 BE companion

BE 直接离散：

$$
I_{Q,n+1}
=
\frac{Q(v_{n+1})-Q(v_n)}{h}
$$

定义：

$$
Q_n=Q(v_n)
$$

以及当前时间步的非线性函数：

$$
g_{\mathrm{BE}}(v)
=
\frac{Q(v)-Q_n}{h}
$$

在 Newton 第 \(k\) 轮，当前猜测是 \(v^{(k)}\)。函数值为：

$$
g_{\mathrm{BE}}(v^{(k)})
=
\frac{Q(v^{(k)})-Q_n}{h}
$$

Jacobian 为：

$$
J_{\mathrm{BE}}^{(k)}
=
\frac{\partial g_{\mathrm{BE}}}{\partial v}(v^{(k)})
=
\frac{1}{h}C_Q(v^{(k)})
$$

Newton 线性化：

$$
I_Q
\approx
g_{\mathrm{BE}}(v^{(k)})
+
J_{\mathrm{BE}}^{(k)}(v-v^{(k)})
$$

展开：

$$
I_Q
\approx
J_{\mathrm{BE}}^{(k)}v
+
\left[
g_{\mathrm{BE}}(v^{(k)})
-
J_{\mathrm{BE}}^{(k)}v^{(k)}
\right]
$$

因此：

$$
I_Q\approx J_{\mathrm{BE}}^{(k)}v+I_{\mathrm{eq,BE}}^{(k)}
$$

其中：

$$
J_{\mathrm{BE}}^{(k)}
=
\frac{1}{h}C_Q(v^{(k)})
$$

$$
I_{\mathrm{eq,BE}}^{(k)}
=
\frac{Q(v^{(k)})-Q_n}{h}
-
\frac{1}{h}C_Q(v^{(k)})v^{(k)}
$$

所以局部 MNA stamp 是：

$$
A_{\mathrm{local}}\mathrel{+}=
\frac{1}{h}C_Q(v^{(k)})
$$

$$
b_{\mathrm{local}}\mathrel{-}=
I_{\mathrm{eq,BE}}^{(k)}
$$

展开到第 \(i\) 个端子方程：

$$
\sum_j
\frac{1}{h}
\frac{\partial Q_i}{\partial v_j}(v^{(k)})v_j
=
-
\left[
\frac{Q_i(v^{(k)})-Q_{i,n}}{h}
-
\sum_j
\frac{1}{h}
\frac{\partial Q_i}{\partial v_j}(v^{(k)})v_j^{(k)}
\right]
$$

所以写进全局 MNA 时：

$$
A_{i,j}\mathrel{+}=
\frac{1}{h}
\frac{\partial Q_i}{\partial v_j}(v^{(k)})
$$

$$
b_i\mathrel{-}=
\left[
\frac{Q_i(v^{(k)})-Q_{i,n}}{h}
-
\sum_j
\frac{1}{h}
\frac{\partial Q_i}{\partial v_j}(v^{(k)})v_j^{(k)}
\right]
$$

这里的 \(i,j\) 是器件局部端子编号，实际实现时要映射到全局节点。

## 11. 多端 TR companion

TR 从积分形式出发：

$$
Q(v_{n+1})-Q(v_n)
=
\int_{t_n}^{t_{n+1}}I_Q(t)\,dt
$$

梯形近似：

$$
Q(v_{n+1})-Q(v_n)
\approx
\frac{h}{2}(I_{Q,n}+I_{Q,n+1})
$$

解出当前电流：

$$
I_{Q,n+1}
=
\frac{2}{h}\left[Q(v_{n+1})-Q_n\right]
-
I_n
$$

定义：

$$
g_{\mathrm{TR}}(v)
=
\frac{2}{h}\left[Q(v)-Q_n\right]
-
I_n
$$

其中 \(I_n\) 是上一时间点已经接受的 terminal dynamic current。

Newton 第 \(k\) 轮：

$$
g_{\mathrm{TR}}(v^{(k)})
=
\frac{2}{h}\left[Q(v^{(k)})-Q_n\right]
-
I_n
$$

Jacobian：

$$
J_{\mathrm{TR}}^{(k)}
=
\frac{2}{h}C_Q(v^{(k)})
$$

线性化：

$$
I_Q
\approx
g_{\mathrm{TR}}(v^{(k)})
+
J_{\mathrm{TR}}^{(k)}(v-v^{(k)})
$$

整理成 companion：

$$
I_Q
\approx
J_{\mathrm{TR}}^{(k)}v
+
I_{\mathrm{eq,TR}}^{(k)}
$$

其中：

$$
I_{\mathrm{eq,TR}}^{(k)}
=
\frac{2}{h}\left[Q(v^{(k)})-Q_n\right]
-
I_n
-
\frac{2}{h}C_Q(v^{(k)})v^{(k)}
$$

于是局部 stamp：

$$
A_{\mathrm{local}}\mathrel{+}=
\frac{2}{h}C_Q(v^{(k)})
$$

$$
b_{\mathrm{local}}\mathrel{-}=
I_{\mathrm{eq,TR}}^{(k)}
$$

TR 比 BE 多保存一个历史量：

```text
BE 保存:
  Q_n

TR 保存:
  Q_n
  I_n
```

第一步常用 BE 启动，之后再切换到 TR，避免一开始缺少 \(I_n\)。

## 12. 四端 MOS 的局部矩阵

以 MOS 四端为例，局部端子顺序取：

$$
v=
\begin{bmatrix}
v_g\\
v_d\\
v_s\\
v_b
\end{bmatrix}
$$

terminal charge 向量：

$$
Q(v)=
\begin{bmatrix}
Q_g(v)\\
Q_d(v)\\
Q_s(v)\\
Q_b(v)
\end{bmatrix}
$$

terminal dynamic current：

$$
I_Q=
\begin{bmatrix}
i_g\\
i_d\\
i_s\\
i_b
\end{bmatrix}
=
\frac{d}{dt}
\begin{bmatrix}
Q_g\\
Q_d\\
Q_s\\
Q_b
\end{bmatrix}
$$

charge Jacobian：

$$
C_Q=
\begin{bmatrix}
\frac{\partial Q_g}{\partial v_g} & \frac{\partial Q_g}{\partial v_d} & \frac{\partial Q_g}{\partial v_s} & \frac{\partial Q_g}{\partial v_b}\\
\frac{\partial Q_d}{\partial v_g} & \frac{\partial Q_d}{\partial v_d} & \frac{\partial Q_d}{\partial v_s} & \frac{\partial Q_d}{\partial v_b}\\
\frac{\partial Q_s}{\partial v_g} & \frac{\partial Q_s}{\partial v_d} & \frac{\partial Q_s}{\partial v_s} & \frac{\partial Q_s}{\partial v_b}\\
\frac{\partial Q_b}{\partial v_g} & \frac{\partial Q_b}{\partial v_d} & \frac{\partial Q_b}{\partial v_s} & \frac{\partial Q_b}{\partial v_b}
\end{bmatrix}
$$

BE 下：

$$
J^{(k)}=\frac{1}{h}C_Q(v^{(k)})
$$

$$
I_{\mathrm{eq}}^{(k)}
=
\frac{Q(v^{(k)})-Q_n}{h}
-
J^{(k)}v^{(k)}
$$

局部 companion 方程：

$$
\begin{bmatrix}
i_g\\
i_d\\
i_s\\
i_b
\end{bmatrix}
\approx
J^{(k)}
\begin{bmatrix}
v_g\\
v_d\\
v_s\\
v_b
\end{bmatrix}
+
I_{\mathrm{eq}}^{(k)}
$$

stamp 到全局矩阵时：

```text
for local row a in [g,d,s,b]:
    row = node(a)
    if row is ground:
        skip row contribution

    b[row] -= Ieq[a]

    for local col c in [g,d,s,b]:
        col = node(c)
        if col is ground:
            skip column contribution
        A[row, col] += J[a, c]
```

TR 只需把：

$$
J^{(k)}=\frac{1}{h}C_Q(v^{(k)})
$$

换成：

$$
J^{(k)}=\frac{2}{h}C_Q(v^{(k)})
$$

并把等效源改成：

$$
I_{\mathrm{eq}}^{(k)}
=
\frac{2}{h}[Q(v^{(k)})-Q_n]
-
I_n
-
J^{(k)}v^{(k)}
$$

注意：这里不是把 MOS 电容拆成 \(C_{gs},C_{gd},C_{gb}\) 几个二端电容分别 stamp。真正 stamp 的是 \(Q\) 的 Jacobian block。

### 12.1 为什么这和二端 \(q(u)\) 差分是同一个思想

二端非线性电容里，连续时间下：

$$
i=C(u)\frac{du}{dt}
$$

如果：

$$
C(u)=\frac{dq}{du}
$$

那么解析上：

$$
C(u)\frac{du}{dt}
=
\frac{dq}{du}\frac{du}{dt}
=
\frac{dq}{dt}
$$

这两个写法是等价的。

但离散以后：

$$
C(u_{n+1})\frac{u_{n+1}-u_n}{h}
$$

和：

$$
\frac{q(u_{n+1})-q(u_n)}{h}
$$

不一定相等。

前者隐含的是：

$$
q(u_{n+1})-q(u_n)
\approx
C(u_{n+1})(u_{n+1}-u_n)
$$

也就是对：

$$
\int_{u_n}^{u_{n+1}}C(u)\,du
$$

做右端点矩形近似。后者直接使用 \(q\) 的有限差分，保留的是这一时间步真正的电荷差。

多端 MOS 的 charge-based companion 只是把这个思想从标量推广成向量：

```text
二端:
  u -> q(u)
  i = dq/dt
  BE: i = [q(u_{n+1}) - q(u_n)] / h
  Newton: G = (1/h) dq/du

多端:
  v -> Q(v)
  I = dQ/dt
  BE: I = [Q(v_{n+1}) - Q(v_n)] / h
  Newton: J = (1/h) dQ/dv
```

所以多端 charge-based companion 的本质是：

```text
二端 q(u) 差分：
  标量电荷差 + 标量 Jacobian

多端 Q(v) 差分：
  terminal charge 向量差 + Jacobian block
```

一个很小的 MOS 电荷例子可以帮助建立直觉。

假设有一团沟道电荷：

$$
Q_{\mathrm{ch}}=Q_{\mathrm{ch}}(V_g)
$$

它主要由 gate 电压控制。再假设这团沟道电荷按某个比例分配到 drain/source：

$$
Q_d=\alpha(V_d)Q_{\mathrm{ch}}(V_g)
$$

$$
Q_s=[1-\alpha(V_d)]Q_{\mathrm{ch}}(V_g)
$$

这里 \(\alpha(V_d)\) 表示 drain 电压会影响沟道电荷更偏向 drain 还是 source。这只是一个极简模型，真实 MOS 会依赖 \(V_g,V_d,V_s,V_b\)，但它足够说明问题。

现在看一个 cross term：

$$
\frac{\partial Q_d}{\partial V_g}
=
\alpha(V_d)\frac{\partial Q_{\mathrm{ch}}}{\partial V_g}
$$

它的意思是：

```text
gate 电压变化
  -> 沟道总电荷变化
  -> drain 分到的那部分电荷也变化
```

再看另一个方向：

$$
\frac{\partial Q_g}{\partial V_d}
$$

它描述的是：

```text
drain 电压变化
  -> 沟道形状/分配比例/夹断区变化
  -> gate terminal charge 如何变化
```

这两条物理路径不是同一件事，所以一般没有理由要求：

$$
\frac{\partial Q_d}{\partial V_g}
=
\frac{\partial Q_g}{\partial V_d}
$$

如果是普通二端电容，电荷是成对出现的：

$$
Q_g=C(V_g-V_d),\quad Q_d=-C(V_g-V_d)
$$

那么对应的小信号矩阵自然对称。

但 MOS charge partition 不是简单的“gate 和 drain 之间放了一颗电容”。更准确的图像是：

```text
某些端口电压控制内部空间电荷总量；
某些端口电压影响这团电荷的空间分布和端子分配；
terminal charge 是这些内部电荷被分配后的记账结果。
```

所以 \(C_Q=\partial Q/\partial v\) 是多端 charge sensitivity matrix，不是互易二端电容网络。

这也解释了为什么虽然 \(C_Q\) 经常被叫作 capacitance matrix，但它一般不要求对称：

$$
\frac{\partial Q_i}{\partial v_j}
\ne
\frac{\partial Q_j}{\partial v_i}
$$

如果一个矩阵真的是由一堆互易二端电容组成的，那么它会对称。但 MOS 的 \(C_Q\) 来自 terminal charge 向量 \(Q(v)\) 的 Jacobian，描述的是：

```text
第 j 个端口电压变化
  -> 第 i 个 terminal charge 如何变化
```

它不要求能被拆成 pairwise capacitor network。

这里最容易混的是“解析上等价”和“离散后等价”。

连续时间里：

```text
C(u)du/dt 和 dq/dt 可以等价。
```

但数值计算里：

```text
离散 C(u)du/dt：
  保留局部电容斜率；
  可能不保留有限电荷差。

离散 dq/dt：
  保留有限电荷差；
  dq/du 只在 Newton Jacobian 里出现。
```

MOS 的 DC 导电模型并没有替代这个动态部分。总的 transient 线性化是两块相加：

$$
J_{\mathrm{total}}^{(k)}
=
J_{\mathrm{cond}}^{(k)}
+
J_{\mathrm{charge}}^{(k)}
$$

其中 BE 下：

$$
J_{\mathrm{charge}}^{(k)}
=
\frac{1}{h}\frac{\partial Q}{\partial v}(v^{(k)})
$$

DC 里的 \(g_m,g_{ds},g_{mb}\) 描述的是导电电流：

```text
电压变化 -> 沟道导电电流变化
```

charge Jacobian 描述的是动态电荷：

```text
电压变化 -> terminal charge 变化 -> 充放电电流变化
```

它们最后都进入 MNA Jacobian，但来源不同；不是谁替代谁。

在 Newton 迭代里，这两部分不是先后关系。

不是：

```text
先用 DC conductive model 求出新电压；
等新电压出来后，再把多出来的 charge current 补上。
```

而是每一轮 Newton 都同时做：

```text
1. 在 v^(k) 处线性化 conductive current。
2. 在 v^(k) 处线性化 charge difference。
3. 把两部分 Jacobian 和等效源一起 stamp 进同一个 MNA 方程。
4. 解出来的新 v 作为 v^(k+1)。
```

所以对 BE 来说，这一轮实际进入矩阵的是：

$$
J_{\mathrm{total}}^{(k)}
=
\frac{\partial I_{\mathrm{cond}}}{\partial v}(v^{(k)})
+
\frac{1}{h}\frac{\partial Q}{\partial v}(v^{(k)})
$$

右端等效源也是两部分相加：

$$
I_{\mathrm{eq,total}}^{(k)}
=
I_{\mathrm{eq,cond}}^{(k)}
+
I_{\mathrm{eq,charge}}^{(k)}
$$

直觉上：

```text
每次 Newton 迭代都把“如果电压再变一点，会多出多少导电电流”
和“如果电压再变一点，会多出多少充放电电流”
同时告诉线性求解器。
```

因此 transient 不是“先 DC 后补电容电流”，而是：

```text
导电电流变化量 + 动态电荷电流变化量
在每一轮 Newton 中同时参与求解。
```

一句话：

```text
连续等价不代表离散等价。
选择离散哪个变量，决定了数值方法保留什么结构。
charge-based transient 选择保留的是 charge/flux conservation。
```

## 13. 守恒约束如何体现在矩阵里

charge-based 多端模型必须满足：

$$
\sum_{i=1}^m Q_i(v)=0
$$

对时间求导：

$$
\sum_{i=1}^m I_{Q,i}=0
$$

这说明器件内部不会凭空产生净电荷。

对任意控制电压 \(v_j\) 求偏导：

$$
\sum_{i=1}^m
\frac{\partial Q_i}{\partial v_j}
=
0
$$

也就是说，charge Jacobian 的每一列求和应为 0：

$$
\mathbf{1}^T C_Q=0
$$

这保证所有 terminal dynamic currents 加起来为 0。

另外，如果模型只依赖端子间电压，而不依赖整体公共电位平移，那么对每个 \(Q_i\) 还应有：

$$
\sum_{j=1}^m
\frac{\partial Q_i}{\partial v_j}
=
0
$$

也就是：

$$
C_Q\mathbf{1}=0
$$

它表示把所有 terminal voltage 同时加同一个常数，不应改变器件内部电荷。

这两个约束给实现一个很直接的检查：

```text
column sums near zero:
  terminal current conservation

row sums near zero:
  common-mode voltage invariance
```

如果 \(Q\) 本身满足这些约束，且 \(C_Q=\partial Q/\partial v\) 是一致求出来的，那么 BE/TR companion stamp 会自然保留这些守恒关系。

## 14. Meyer、Ward-Dutton 和实现重点

早期 Meyer capacitance 的问题不是“不能写出几个电容”，而是它常常没有从一组完整 terminal charges 出发。

如果只给：

$$
C_{gs},\quad C_{gd},\quad C_{gb}
$$

然后把它们当成独立二端电容 stamp，就不一定存在一组：

$$
Q_g,\quad Q_d,\quad Q_s,\quad Q_b
$$

使得这些电容全部等于同一个 \(Q\) 模型的偏导数。

现代 MOS charge model 要做的是 terminal charge partition，例如 Ward-Dutton partition：

```text
把 channel charge 分配到 source/drain/body/gate terminal；
保证 Qg+Qd+Qs+Qb=0；
再由这些 Q_i 求 dQ_i/dv_j；
最后用上面的多端 companion block stamp。
```

所以第一版实现可以分层：

```text
最低可跑通:
  线性 C/L + BE companion

下一步:
  二端 nonlinear q(u) + dq/du

再下一步:
  多端 Q_i(v) + dQ_i/dv_j block stamp

MOS 认真实现:
  terminal charge partition + charge Jacobian + BE/TR history
```

最终要记住的是：

```text
多端 charge-based companion model 的重点不是讨论电容名字；
而是直接 stamp 由 terminal charges Q_i 生成的 Jacobian block。
```
