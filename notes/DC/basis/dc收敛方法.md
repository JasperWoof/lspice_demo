# DC 收敛方法

这份笔记专门整理 DC operating point 的收敛增强方法。目标不是一开始就写完整 SPICE，而是沿着下面这条路线逐层理解：

```text
DC Solver
  ↓
Newton-Raphson
  ↓
Damped NR
  ↓
Source Stepping
  ↓
Gmin Stepping
  ↓
Homotopy
```

当前代码已经有：

```text
1. parser
2. 线性元件 stamp
3. diode / MOS companion model
4. 每轮重新生成 MNA
5. dense LU / Gauss 求解
6. 按更新量判断收敛
7. 简单电压步长阻尼
```

所以这份笔记重点放在后面三类方法：

```text
Damped NR
Source Stepping
Gmin Stepping
```

它们共同回答一个问题：

```text
如果普通 Newton 不收敛，solver 接下来应该怎么办？
```

## 1. 普通 Newton 为什么会失败

非线性 DC 方程可以写成：

$$
F(x)=0
$$

其中 \(x\) 是所有 MNA 未知量，包括节点电压和额外支路电流。Newton-Raphson 在第 \(k\) 轮做线性化：

$$
F(x^{(k)}+\Delta x)
\approx
F(x^{(k)}) + J(x^{(k)})\Delta x
$$

令线性近似为 0：

$$
J(x^{(k)})\Delta x = -F(x^{(k)})
$$

然后更新：

$$
x^{(k+1)} = x^{(k)} + \Delta x
$$

如果初值已经靠近真实解，Newton 通常很快，甚至二次收敛。但 DC operating point 常常从全 0 初值开始，离真实解可能很远，这时候 Newton 的局部线性化会出问题。

常见失败原因：

```text
1. Newton 步太大，直接跨过解，之后来回振荡。
2. 当前 bias 点太离谱，二极管/MOS 指数项或导数巨大。
3. 当前 companion model 得到的矩阵病态或奇异。
4. 电路有悬浮节点，缺少 DC path。
5. 多稳态电路中，初值被吸到不想要的解附近。
6. 当前线性化方向本身不好，走一步后残差反而变大。
```

因此真实 DC solver 不能只写：

```text
while not converged:
    Newton step
```

而要在 Newton 外面加收敛策略：

```text
先让每一步别走太猛：Damped NR
如果原问题太难，就先解容易问题：Source Stepping / Gmin Stepping
```

## 2. Damped Newton-Raphson

### 2.1 核心想法

普通 Newton 更新是：

$$
x^{(k+1)} = x^{(k)} + \Delta x
$$

Damped NR 把这一步改成：

$$
x^{(k+1)} = x^{(k)} + \alpha \Delta x
$$

其中：

$$
0 < \alpha \le 1
$$

\(\alpha\) 叫 damping factor，也可以叫 step scale。

直觉：

```text
Newton 算出来的方向可能有用，
但步长可能太大。

Damping 保留方向，
只缩短步长。
```

如果 \(\alpha=1\)，就是普通 Newton。如果 \(\alpha<1\)，就是阻尼 Newton。

### 2.2 为什么 damping 有用

Newton 的线性化只在当前点附近可信。对于二极管和 MOS 这种强非线性器件，如果一步跳太远，下一轮可能进入很差的 bias 区域。

例如二极管：

$$
i_D = I_S(e^{v_D/V_T}-1)
$$

当 \(v_D\) 多增加几十毫伏，电流就可能放大很多倍。如果 Newton 一步让某个 PN 结从 \(0\text{ V}\) 跳到 \(1\text{ V}\)，导数会突然变得非常大：

$$
g_D = \frac{I_S}{V_T}e^{v_D/V_T}
$$

这会导致下一轮 MNA 矩阵数值很差，甚至让迭代振荡或发散。

Damping 的作用是：

```text
1. 限制每轮电压变化。
2. 防止跨过解太远。
3. 防止进入指数爆炸区域。
4. 让 companion model 的局部近似更可信。
```

### 2.3 固定阻尼

最简单的 damping 是固定 \(\alpha\)：

```text
alpha = 0.5

for each Newton iteration:
    solve J dx = -F
    x = x + alpha * dx
```

优点：

```text
实现简单。
```

缺点：

```text
1. alpha 太小，收敛很慢。
2. alpha 太大，可能仍然发散。
3. 不同电路适合的 alpha 不一样。
```

所以固定阻尼可以帮助理解算法，但通常不是最好的工程实现。

### 2.4 当前代码与 line search 的关系

当前实现已经不再使用固定的 maxVoltageStep。普通 NR 直接接受完整 Newton 步，Damped NR 使用真实非线性残差的 Armijo backtracking。

当前实现的两种更新方式是：

```text
普通 NR：直接接受完整 Newton 步，不限制步长；
Damped NR：从 alpha=1 开始，只按真实残差的 Armijo 条件回溯 alpha。
```

Line search 的流程则不同：

```text
先计算 Newton 方向：

    p = x_candidate - x_old

先尝试完整步：

    alpha = 1
    x_trial = x_old + alpha * p

重新计算 x_trial 处的真实非线性残差

如果残差下降得足够多：
    接受 x_trial
否则：
    alpha 缩小，再重新尝试
```

也就是说：

| 方法 | 步长由什么决定 | 是否检查真实残差 | 主要作用 |
| --- | --- | --- | --- |
| 普通 NR | 固定使用 alpha=1 | 不检查 | 保持完整 Newton 步 |
| Damped NR / line search | 根据真实残差回溯 alpha | 检查 | 在完整步不可靠时寻找可接受步长 |

line search 常用的接受条件是：

$$
\phi(x+\alpha p)<\phi(x)
$$

更严格时使用 Armijo 条件：

$$
\phi(x+\alpha p)
\le
\phi(x)+c\alpha\nabla\phi(x)^Tp
$$

它表达的是：实际残差不仅要下降，而且要达到一定的“足够下降”。这里的 \(\alpha\) 是通过残差反馈调整的，不再根据电压跳变一次性计算 `scale`。

因此，当前代码中的 Damped NR 本身就是 line search；普通 NR 则保留完整 Newton 步，不附加步长限制。

### 2.5 Backtracking line search

更正式的 damping 会检查真实非线性残差是否下降。这里需要区分两件事：

```text
damping      = 规定或计算一个较小的步长；
line search   = 沿着一个方向尝试不同步长，并根据函数值决定是否接受。
```

#### 2.5.1 从非线性方程定义 merit function

把 DC operating point 写成：

$$
F(x)=0
$$

其中 \(x\) 是 MNA 未知量向量，包含节点电压和支路电流，\(F(x)\) 是对应的非线性 MNA 残差向量。例如，残差可以包含节点 KCL 不平衡、电压源 KVL 不满足以及二极管/MOS 电流方程不满足的部分。

由于 \(F(x)\) 是向量，不能直接把它当作一个标量目标函数，因此定义：

$$
\phi(x)=\frac{1}{2}\|F(x)\|_2^2
      =\frac{1}{2}F(x)^TF(x)
$$

这就是 line search 使用的 merit function。它满足：

$$
\phi(x)\ge 0
$$

并且：

$$
\phi(x)=0 \quad\Longleftrightarrow\quad F(x)=0
$$

因此，求解 \(F(x)=0\) 可以通过让 \(\phi(x)\) 下降来辅助判断迭代点是否走在正确方向上。

这里使用平方范数而不是直接使用 \(\|F(x)\|_2\)，主要是因为平方范数在 \(F(x)=0\) 附近更容易求导。令：

$$
J(x)=\frac{\partial F(x)}{\partial x}
$$

则：

$$
\begin{aligned}
d\phi
&=\frac{1}{2}d\left(F^TF\right)\\
&=\frac{1}{2}\left((dF)^TF+F^TdF\right)\\
&=F^TdF\\
&=F^TJ\,dx\\
&=\left(J^TF\right)^Tdx
\end{aligned}
$$

所以：

$$
\boxed{\nabla\phi(x)=J(x)^TF(x)}
$$

#### 2.5.2 \(\nabla\phi(x)^Tp\) 的数学含义

给定一个方向 \(p\)，沿这条方向定义一元函数：

$$
\psi(\alpha)=\phi(x+\alpha p)
$$

根据链式法则：

$$
\left.\frac{d\psi}{d\alpha}\right|_{\alpha=0}
=\nabla\phi(x)^Tp
$$

因此：

$$
\nabla\phi(x)^Tp
$$

不是一个额外的抽象量，而是 \(\phi\) 沿方向 \(p\) 的初始变化率：

```text
∇φ(x)^T p < 0  ：沿 p 出发，phi 一开始下降，p 是下降方向；
∇φ(x)^T p = 0  ：一阶近似下没有变化；
∇φ(x)^T p > 0  ：沿 p 出发，phi 一开始上升。
```

#### 2.5.3 Newton 方向下的推导

在第 \(k\) 轮，Newton 线性化为：

$$
F(x_k)+J(x_k)p_k=0
$$

因此 Newton 修正量 \(p_k\) 满足：

$$
\boxed{J(x_k)p_k=-F(x_k)}
$$

将它代入 merit function 的方向导数：

$$
\begin{aligned}
\nabla\phi(x_k)^Tp_k
&=\left(J(x_k)^TF(x_k)\right)^Tp_k\\
&=F(x_k)^TJ(x_k)p_k\\
&=F(x_k)^T\left[-F(x_k)\right]\\
&=-\|F(x_k)\|_2^2
\end{aligned}
$$

只要当前残差不为零，就有：

$$
\boxed{\nabla\phi(x_k)^Tp_k=-\|F(x_k)\|_2^2<0}
$$

这说明，精确 Newton 方向是 merit function 的下降方向。注意这里的 \(p_k\) 就是 Newton correction，不是新的解：

$$
p_k=x_{\mathrm{candidate}}-x_k
$$

当前代码中先解：

$$
A(x_k)x_{\mathrm{candidate}}=b(x_k)
$$

然后相当于令：

$$
p_k=x_{\mathrm{candidate}}-x_k
$$

如果直接接受完整 Newton 步，就是：

$$
x_{k+1}=x_k+p_k
$$

如果使用 line search，则改成：

$$
\boxed{x_{k+1}=x_k+\alpha_kp_k}
$$

其中 \(0<\alpha_k\le 1\)。

#### 2.5.4 Armijo 条件

Armijo 条件要求实际下降量至少达到局部线性模型预测下降量的一小部分：

$$
\boxed{
\phi(x_k+\alpha_kp_k)
\le
\phi(x_k)
+c\alpha_k\nabla\phi(x_k)^Tp_k
}
$$

其中：

$$
0<c<1
$$

通常取 \(c=10^{-4}\) 左右。因为 Newton 方向满足 \(\nabla\phi^Tp_k<0\)，所以右侧小于 \(\phi(x_k)\)，Armijo 条件必然要求 merit function 下降。

将 Newton 方向下的：

$$
\nabla\phi(x_k)^Tp_k=-\|F(x_k)\|_2^2
$$

代入，得到本问题中更具体的形式：

$$
\boxed{
\frac{1}{2}\|F(x_k+\alpha_kp_k)\|_2^2
\le
\frac{1}{2}\|F(x_k)\|_2^2
-c\alpha_k\|F(x_k)\|_2^2
}
$$

这就是 Newton-Armijo line search 在 DC 求解中的接受条件。

Armijo 条件的数学含义可以从 Taylor 展开看出来：

$$
\phi(x_k+\alpha p_k)
\approx
\phi(x_k)+\alpha\nabla\phi(x_k)^Tp_k
$$

右边是沿 \(p_k\) 的一阶预测值。Armijo 不要求真实函数值完全符合这个预测，只要求至少实现预测下降量的 \(c\) 倍：

$$
\phi(x_k)-\phi(x_k+\alpha p_k)
\ge
-c\alpha\nabla\phi(x_k)^Tp_k
$$

因为右侧为正，这个式子就是“实际下降量足够大”的数学表达。

#### 2.5.5 Backtracking 实现

从完整 Newton 步开始尝试：

```text
计算当前点的真实残差 F(x)
计算 Newton 修正量 p，使 J(x) p = -F(x)

alpha = 1
c     = 1e-4
rho   = 0.5

while true:
    x_trial = x + alpha * p

    重新计算真实非线性残差 F(x_trial)
    phi_trial = 0.5 * norm(F(x_trial))^2
    phi_old   = 0.5 * norm(F(x))^2

    directional_derivative = -norm(F(x))^2

    if phi_trial <= phi_old + c * alpha * directional_derivative:
        接受 x_trial
        break

    alpha = rho * alpha

    if alpha < alpha_min:
        本轮 line search 失败
```

这里最重要的一点是：\(F(x_{\mathrm{trial}})\) 必须用原始的非线性器件方程重新计算。

不能只计算：

$$
A(x_k)x_{\mathrm{trial}}-b(x_k)
$$

因为这个表达式使用的是固定在 \(x_k\) 处的 companion model，而不是原始二极管/MOS 的真实非线性方程。特别是完整 Newton 候选点本来就满足：

$$
A(x_k)x_{\mathrm{candidate}}-b(x_k)\approx0
$$

如果把它误当成真实残差，就会错误地认为完整步一定很好。

### 2.6 Damped NR 的失败条件

Damping 不是万能的。它仍然可能失败：

```text
1. alpha 已经非常小，但残差仍不下降。
2. 达到最大 Newton 迭代次数。
3. 每轮都被限制得很小，前进非常慢。
4. 当前电路在原始源值下太难，初值离解太远。
5. MNA 矩阵奇异或接近奇异。
```

这时就需要 stepping。

Damped NR 可以理解成：

```text
原问题不变，只是每次 Newton 走得谨慎一点。
```

而 Source Stepping / Gmin Stepping 是：

```text
先不直接解原问题，
而是构造一串从简单到困难的问题。
```

## 3. Source Stepping

### 3.1 核心想法

Source Stepping，也叫源步进。它把所有独立源按比例打开。

引入参数：

$$
0 \le \lambda \le 1
$$

当 \(\lambda=0\)：

```text
所有独立源为 0。
```

当 \(\lambda=1\)：

```text
恢复原始电路。
```

如果原始非线性 DC 方程写成：

$$
F(x)=0
$$

更具体地写成：

$$
Gx + H g(x) - s = 0
$$

其中 \(s\) 是独立源造成的 RHS，那么 Source Stepping 构造：

$$
F(x,\lambda)
=
Gx + H g(x) - \lambda s
=
0
$$

然后从 \(\lambda=0\) 慢慢走到 \(\lambda=1\)。

### 3.1.1 从 MNA stamp 看 \(\lambda\) 加在哪里

Source Stepping 不是把整个 MNA 矩阵乘上 \(\lambda\)，也不是把非线性器件模型乘上 \(\lambda\)。它做的事情更具体：

```text
只把独立源的值乘以 lambda；
在线性 MNA 中，这通常表现为只修改 RHS 向量 b；
源的拓扑、支路电流未知量以及矩阵中的连接关系保持不变。
```

下面分别看独立电流源和独立电压源。

#### 独立电流源的 stamp

考虑一个从节点 \(p\) 流向节点 \(m\) 的独立电流源：

```spice
I1 p m I
```

按照当前 MNA 的符号约定，它对 RHS 的贡献是：

$$
b_p \mathrel{+}= -I
$$

$$
b_m \mathrel{+}= I
$$

做 Source Stepping 后，电流源值变成：

$$
I(\lambda)=\lambda I
$$

因此 stamp 变成：

$$
b_p \mathrel{+}= -\lambda I
$$

$$
b_m \mathrel{+}= \lambda I
$$

电流源只对 RHS 有贡献，本来就不修改矩阵 \(A\)。Source Stepping 只是把它加入 RHS 的数值从 \(I\) 改成 \(\lambda I\)。

例如：

```spice
I1 bias 0 10u
```

当 \(\lambda=0.3\) 时，相当于：

```text
I1 = 3 uA
b(bias) += -3 uA
b(0)     +=  3 uA   // 地节点通常不显式存储
```

#### 独立电压源的 stamp

独立电压源需要在 MNA 中增加一个支路电流未知量。考虑：

```spice
V1 p m V
```

令新增的支路电流未知量为 \(i_{V1}\)，其 stamp 为：

$$
A(p,i_{V1}) \mathrel{+}=1
$$

$$
A(m,i_{V1}) \mathrel{+}=-1
$$

$$
A(i_{V1},p) \mathrel{+}=1
$$

$$
A(i_{V1},m) \mathrel{+}=-1
$$

最后一行约束对应：

$$
V_p-V_m=V
$$

所以 RHS 还有一项：

$$
b(i_{V1}) \mathrel{+}=V
$$

进行 Source Stepping 后：

$$
V(\lambda)=\lambda V
$$

矩阵中的四个连接项完全不变，只有约束方程的 RHS 改变：

$$
b(i_{V1}) \mathrel{+}=\lambda V
$$

例如：

```spice
VDD vdd 0 5
```

在 \(\lambda=0.3\) 时：

```text
VDD = 1.5 V

A(vdd, i_VDD) +=  1
A(0,   i_VDD) += -1   // 地节点通常不显式存储
A(i_VDD, vdd) +=  1
A(i_VDD, 0)   += -1   // 地节点通常不显式存储
b(i_VDD)     +=  1.5 V
```

因此，电压源的拓扑和支路电流未知量始终存在；当 \(\lambda=0\) 时，它只是变成一个 0 V 理想电压源，也就是短路，而不是从 MNA 中删除。

#### 两个独立源合在一起

假设电路同时包含：

```spice
I1 bias 0 10u
VDD vdd 0 5
```

在 \(\lambda\) 下，两个源对 RHS 的贡献可以写成：

$$
s(\lambda)=
\lambda
\begin{bmatrix}
\vdots\\
-10\,\mu\mathrm{A}\quad\text{(bias 行)}\\
\vdots\\
5\,\mathrm{V}\quad\text{(VDD 支路电流行)}\\
\vdots
\end{bmatrix}
$$

于是整体方程可以写成：

$$
A(x)x_{\mathrm{new}}=b_{\mathrm{linear}}+\lambda s
$$

或者移到残差形式：

$$
F(x,\lambda)=Gx+Hg(x)-\lambda s=0
$$

这里的 \(A(x)\) 仍然可能因为二极管/MOS 的当前工作点而变化，但 \(\lambda\) 对独立源的作用仍然是进入 RHS；它不改变电路的连接结构。

所以从 stamp 的角度看，Source Stepping 的本质是：

```text
lambda = 0：独立电流源为 0，独立电压源为 0 V；
逐渐增加 lambda：逐渐增加 RHS 中独立源的贡献；
lambda = 1：恢复原始独立源值。
```

### 3.2 为什么源为 0 更容易

很多电路在所有独立源为 0 时，解接近 0。

例如：

```text
VDD = 5 V
VIN = 1.2 V
```

source stepping 会变成：

```text
lambda = 0.0: VDD = 0 V,   VIN = 0 V
lambda = 0.1: VDD = 0.5 V, VIN = 0.12 V
lambda = 0.2: VDD = 1.0 V, VIN = 0.24 V
...
lambda = 1.0: VDD = 5 V,   VIN = 1.2 V
```

每一个 \(\lambda\) 下都求一个 DC operating point，并且用上一个 \(\lambda\) 的解作为下一个 \(\lambda\) 的初值。

因此 Newton 不再是从全 0 一下子跳到最终电路，而是沿着一条连续路径慢慢接近最终解。

### 3.3 Source Stepping 算法流程

最简单版本：

```text
x = 0

for lambda in [0.0, 0.1, 0.2, ..., 1.0]:
    把所有独立源乘以 lambda
    用 x 作为初值做 Damped NR
    如果收敛：
        x = 当前 lambda 的解
    如果失败：
        source stepping 失败
```

更实用的版本会自适应步长：

```text
x = 0
lambda = 0
delta = sourceStepInitial = 0.1

while lambda < 1:
    trialLambda = min(1, lambda + delta)

    用 x 作为初值求 F(x, trialLambda)=0
    当前代码里这里仍然调用 Damped NR

    if 收敛:
        x = 解
        lambda = trialLambda

        if 这一轮 Damped NR 迭代次数 <= sourceStepGrowthIterationLimit:
            delta = delta * sourceStepGrowth
        else:
            delta = delta

        delta = min(1 - lambda, max(sourceStepMin, delta))
    else:
        delta = delta / 2
        if delta < sourceStepMin:
            source stepping 失败
```

这个自适应版本更像真实 solver：

```text
走得顺，也就是当前 lambda 子问题的 NR 迭代次数少，就加快；
能收敛但 NR 迭代次数多，说明这一段已经比较吃力，就先不放大步长；
走不动，也就是当前 lambda 子问题不收敛，就缩小 lambda 步长。
```

对应当前代码，几个默认参数是：

```text
sourceStepInitial = 0.1
sourceStepGrowth = 10.0
sourceStepMin = 1e-3
sourceStepGrowthIterationLimit = 10
```

所以如果 `lambda = 0.1` 这一轮在 10 次以内收敛，下一步 `delta` 会从 `0.1` 放大到 `1.0`，再被剩余距离裁剪成 `0.9`，也就是直接尝试 `lambda = 1.0`。

这里的判断标准不是残差下降了多少，也不是曲线几何形状，而是把 **NR 迭代次数** 当成当前 continuation 路径是否好走的粗略指标。

### 3.4 哪些源要 scale

Source Stepping 主要 scale **独立源**：

```text
V source
I source
```

例如：

```spice
VDD vdd 0 5
IREF bias 0 10u
```

在 \(\lambda=0.3\) 时变成：

```text
VDD = 1.5 V
IREF = 3 uA
```

通常不直接 scale：

```text
电阻
电容
电感
受控源的 gain
二极管参数
MOS 参数
```

受控源本身由电路状态控制。独立源被 scale 后，控制量自然会跟着变化。

### 3.5 Source Stepping 对 MNA 的影响

对当前代码来说，Source Stepping 最适合放在 stamp 层。

电流源 stamp：

```text
原来：
    I

source stepping：
    lambda * I
```

电压源 stamp：

```text
原来 RHS：
    b[branch] += V

source stepping：
    b[branch] += lambda * V
```

也就是说：

```text
矩阵 A 的拓扑结构通常不变；
主要是 RHS b 变了。
```

如果电路里有独立源参与非线性器件的 bias，Newton 会随着 \(\lambda\) 逐步接近最终工作点。

### 3.6 Source Stepping 的失败条件

Source Stepping 也可能失败：

```text
1. lambda=0 的问题本身就奇异。
2. 某个 lambda 区间解路径突变或不存在。
3. 电路有多稳态，路径走到不想要的分支。
4. 步长已经很小，当前 lambda 仍不收敛。
5. 悬浮节点导致矩阵不可解。
```

特别是第一点很常见。所有源为 0 不代表矩阵一定好解。例如某些节点可能完全悬浮，或者电路缺少 DC path。

这时 Gmin Stepping 就会有用。

## 4. Gmin Stepping

### 4.1 Gmin 是什么

Gmin 是一个很小的人工电导，常见默认量级例如：

$$
G_{\min}=10^{-12}\text{ S}
$$

电导对应电阻：

$$
R = \frac{1}{G}
$$

所以：

$$
10^{-12}\text{ S}
\Rightarrow
10^{12}\Omega
$$

它几乎不影响正常电路结果，但能给数值求解提供一条很弱的泄放路径。

对于二极管，可以把模型写成：

$$
i_D
=
I_S(e^{v_D/V_T}-1)
+
G_{\min}v_D
$$

导数是：

$$
g_D
=
\frac{I_S}{V_T}e^{v_D/V_T}
+
G_{\min}
$$

这个 \(G_{\min}v_D\) 就像在 PN 结两端并联了一个很大的电阻。

因此，junction \(G_{\min}\) 可以从两个角度理解：

```text
物理角度：在 PN 结旁边增加一条很小的线性泄漏通道；
数值角度：给 PN 结的微分导纳设置一个下限，避免 Newton
           线性化时该分支完全接近开路。
```

它不会把指数函数本身变成线性函数。更准确地说，它是在指数电流之外增加一项线性电流。

当 PN 结处于反偏或接近零偏时，指数项的导纳可能非常小，此时 \(G_{\min}\) 提供导纳下限，改善 Jacobian 和 MNA 矩阵的数值条件。这个泄漏项可以有一定的物理解释，但通常主要是数值正则化，不应直接当作经过校准的真实 leakage 参数。

### 4.2 固定 Gmin 和 Gmin Stepping 的区别

固定 Gmin：

```text
一直使用目标 gmin，例如 1e-12
```

Gmin Stepping：

```text
一开始使用很大的 gmin，例如 1e-3
然后逐步减小：

1e-3 -> 1e-4 -> 1e-5 -> ... -> 1e-12
```

所以固定 Gmin 只是模型的一部分；Gmin Stepping 是一个外层 continuation 算法。

### 4.3 为什么大 Gmin 更容易收敛

大 Gmin 有两个作用。

第一，给悬浮节点提供 DC path：

```text
节点不再完全悬浮，
矩阵更不容易奇异。
```

第二，让 Newton 线性化后的器件分支不至于完全退化：

$$
i_D
=
I_S(e^{v_D/V_T}-1)
+
G_{\min}v_D
$$

当 \(G_{\min}\) 很大时，线性项 \(G_{\min}v_D\) 在某些区域会主导，Newton 看到的 Jacobian 分支导纳更大、更稳定。但这不是把指数函数本身变成线性函数；它只是增加了一条线性正则化支路。

然后逐步减小 \(G_{\min}\)，每一步都用上一步解作为初值。这样最终回到目标电路时，初值已经比较接近真实解。

### 4.4 两种常见 Gmin

实际 SPICE 里可以看到两类作用层次不同的 Gmin。它们都可能改善收敛，但不能理解成同一种电导：

```text
junction Gmin：器件模型内部的 PN 结正则化；
node-to-ground Gmin：电路拓扑层面的节点泄放路径。
```

#### 4.4.1 Junction Gmin


```text
在二极管 PN 结两端并联 gmin。
在 MOS 的 bulk-source / bulk-drain PN 结两端并联 gmin。
```

这和你现在 device model 里的 `model.gmin` 很接近。

#### 4.4.2 Node-to-ground Gmin

```text
给每个非地节点到地并联一个很小电导。
```

这个可以帮助悬浮节点，但会更直接改变整个 MNA 的对角项。

它的主要目的不是修正 PN 结的指数导纳，而是给没有 DC path 的节点提供一个参考路径：

```text
A(i, i) += G_shunt
G_shunt = 1 / R_shunt
```

这样可以破除悬浮节点带来的零空间，使节点导纳矩阵更容易满秩；但它也会直接改变对应节点的 KCL 和 MNA 对角项。

如果这个节点本来应该近似开路，那么这里使用的应该是：

```text
很大的 R_shunt
很小的 G_shunt = 1 / R_shunt
```

这样只提供很弱的泄放路径，尽量不改变原电路的工作点。它和 junction Gmin 的含义不同：

```text
junction Gmin：并联在 PN 结两端，给器件导纳设置下限；
node-to-ground G_shunt：并联在节点到地之间，给悬浮节点提供 DC path。
```

因此，不能简单地把两者使用同一个数值。

#### 4.4.3 两种电导的典型量级关系

Gmin stepping 中，junction Gmin 经常会从较大的初始值开始，例如：

```text
1e-3 S -> ... -> 1e-12 S
```

这样做是为了在早期明显增强 PN 结的导纳，帮助 Newton 找到解。

而 node-to-ground 的电导通常是为了模拟“几乎开路”的弱连接，所以它的正常工作值一般要小得多，或者至少要小到不会明显加载电路。例如：

```text
G_shunt = 1e-12 S
R_shunt = 1e12 ohm
```

所以在“junction Gmin 从大到小做 stepping，而 node-to-ground 只作为很弱的泄放”这种常见策略下，node-to-ground 的目标值通常会比 junction Gmin 的初始值小很多。这样才不会把原本应该悬浮或开路的节点强行拉到地。

但这不是一个绝对的数值规则。如果 node-to-ground 电导本身也参与 stepping，也可以先取大一些来消除奇异性，再逐步减小到很小的目标值：

```text
初始阶段：较大的 G_shunt，优先保证矩阵可解；
后续阶段：逐步减小 G_shunt，恢复节点接近开路的性质。
```

关键是最终的 G_shunt 必须足够小，并且要检查它对目标节点电压和 KCL 的影响。

第一版可以先实现 junction gmin stepping，因为你的 diode/MOS 模型已经有 `gmin` 参数。后面如果遇到悬浮节点，再考虑 node-to-ground gmin。

### 4.5 Gmin Stepping 算法流程

简单版本：

```text
x = 0

for gmin in [1e-3, 1e-4, 1e-5, ..., 1e-12]:
    用当前 gmin 生成 diode / MOS companion model
    用 x 作为初值做 Damped NR
    如果收敛：
        x = 当前 gmin 的解
    如果失败：
        gmin stepping 失败
```

自适应版本：

```text
x = 0
gmin = 1e-3
targetGmin = 1e-12
ratio = 0.1

while gmin > targetGmin:
    trialGmin = max(targetGmin, gmin * ratio)

    用 x 作为初值求当前 trialGmin 下的电路

    if 收敛:
        x = 解
        gmin = trialGmin
        ratio 可以更激进一点
    else:
        ratio = sqrt(ratio)
        if ratio 太接近 1:
            gmin stepping 失败
```

这里和 source stepping 的方向相反：

```text
source stepping：lambda 从 0 增加到 1
gmin stepping：gmin 从大减小到目标值
```

### 4.6 Gmin Stepping 对当前代码的接口

你的 diode model 现在已经有：

```cpp
struct DiodeModelParams {
    double gmin = 1e-12;
};
```

MOS model 也有：

```cpp
struct Mos1ModelParams {
    double gmin = 1e-12;
};
```

因此可以在 nonlinear MNA options 里加一个本轮使用的临时 gmin：

```cpp
struct NonlinearMnaOptions {
    double temperature;
    double gmin;
};
```

每轮 linearize 前，把模型参数改成：

```text
effectiveGmin = max(model.gmin, options.gmin)
```

或者：

```text
effectiveGmin = model.gmin + steppingGmin
```

两者区别：

```text
max：当前 stepping gmin 不低于模型默认目标值。
add：在模型目标 gmin 之外额外加一个临时 gmin。
```

第一版用 `max` 更容易理解：

```text
外层 gmin 从 1e-3 降到 1e-12；
模型默认也是 1e-12；
最后 effectiveGmin 回到 1e-12。
```

### 4.7 Gmin Stepping 的失败条件

Gmin Stepping 仍然可能失败：

```text
1. gmin 已经很大，矩阵仍奇异。
2. 从大 gmin 到小 gmin 的路径中发生跳变。
3. 步长缩到很小，当前 gmin 仍不收敛。
4. 大 gmin 改变电路太多，最后回到目标电路时路径不顺。
5. 电路本身没有合理 DC operating point。
```

因此 Gmin Stepping 不是数学保证，而是工程上非常有用的 continuation 策略。

## 5. 三者的关系

可以这样区分：

```text
Damped NR：
    原问题不变，只改变 Newton 更新步长。

Source Stepping：
    改变独立源，从 0 慢慢变到原始值。

Gmin Stepping：
    改变人工电导，从大慢慢变到目标值。
```

从数学上看：

```text
Damped NR:
    x_{k+1} = x_k + alpha * dx

Source Stepping:
    F(x, lambda) = 0
    lambda: 0 -> 1

Gmin Stepping:
    F(x, gmin) = 0
    gmin: large -> target
```

从 solver 控制流程看：

```text
先尝试普通 Damped NR。

如果失败：
    尝试 Source Stepping。

如果 Source Stepping 失败：
    尝试 Gmin Stepping。

如果还失败：
    尝试 Source Stepping + Gmin Stepping，
    或者更一般的 homotopy / pseudo-transient。
```
