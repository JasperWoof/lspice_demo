# 瞬态环振：默认容差卡住与放宽容差后恢复振荡

## 现象

使用下列环形振荡器网表进行瞬态仿真：

```bash
./build/lspice_transient component/trans/test/netlists/ring_oscillator_3stage.sp --method tr
```

旧的默认容差为：

```text
reltol = 1e-3
vntol  = 1e-6
abstol = 1e-12
```

在这组较严格的容差下，仿真可以完成，也不会报 Newton 不收敛；但是波形在很早的时间停住。例如曾得到：

```text
V(n1) = 1.75194206 V
V(n2) = 0.03174030 V
V(n3) = 1.30194206 V
```

其中：

```text
V(n1) - V(n3) = 0.45000000 V
```

这正好是网表中 MOS1 的阈值电压 `VTO = 0.45 V`。它不是该环振的物理直流工作点；直流解接近三个节点都为 `0.9 V`。因此这是数值计算卡在 MOS 工作区分段边界的伪稳态，而不是振荡器真正停振。

将默认容差改为：

```text
reltol = 1e-2
vntol  = 1e-4
abstol = 1e-12
```

后，同一个网表、同一种 TR 方法可以持续振荡至 `3 ns`。最后 `1 ns` 内三个节点的摆幅约为 `0.02 V` 到 `1.81 V`。

## 原因：当前 MOS1 内禀电荷在分段边界不够连续

MOS1 的 Meyer 内禀电容由工作区分段计算。在 `Vgd = VTO` 一类的边界附近，当前实现的 `Cgd` 会从 `0` 直接切换到一个有限值，而不是平滑过渡。

当前端口电荷又按下式构造：

\[
Q_{gd}=C_{gd}(V)(V_g-V_d)
\]

因此，当 `Cgd` 跳变时，`Qgd` 也会发生有限跳变。真实器件模型可以有电容的折点，但总电荷 `Q(V)` 应连续；这里直接使用 `C(V) * V`，使得模型在分段边界附近的电荷精度和连续性不足。

瞬态积分中，内禀电容电流由电荷变化得到。对 BE 或 TR，都可概括为：

\[
i_Q \sim \frac{Q(V_{n+1})-Q(V_n)}{h}
\]

若一个时间步跨过上述边界，电荷跳变会给出额外的 `ΔQ`。于是产生的数值电流量级为：

\[
i_{jump}\sim\frac{\Delta Q}{h}
\]

时间步 `h` 越小，这个非物理数值电流越大。严格容差会反复拒绝 LTE 误差较大的步，并把 `h` 缩小；这反而强化了阈值边界上的数值障碍，使解容易停在 `Vgd = VTO` 附近。

## 为什么放宽容差后可以工作

放宽 `reltol` 和 `vntol` 后，LTE 更容易被接受，时间步不会为追踪这一电荷跳变而缩得过小，并更容易回到 `.TRAN` 规定的最大步长。

较大的 `h` 会减小 `ΔQ / h` 这一伪瞬态电流的量级，因此 Newton 迭代能够跨过分段边界，环形振荡器恢复正常翻转。

这就是：

```text
旧 tol：频繁缩小时间步 -> 电荷跳变的影响被放大 -> 易卡在 VTO 边界
新 tol：时间步不缩得过小 -> 跳变造成的伪电流减弱 -> 可以持续振荡
```

目前将 `reltol=1e-2`、`vntol=1e-4` 作为默认值，是针对当前 MOS1 模型的实用参数选择。

## 关于“为何没有报 Newton 不收敛”

当前 damped Newton 会通过线搜索缩小本次 Newton 更新：

\[
x_{k+1}=x_k+\alpha\Delta x
\]

此前瞬态求解器只以更新量是否足够小作为收敛条件。在线搜索把 `α` 缩小时，实际更新 `αΔx` 可以很小，因此可能被判为收敛，即使它实际停在分段边界附近。实际上这是一个之前没发现的bug:damped NR的步长可以缩小到收敛判据内。此bug已修复。

## 6T SRAM 写入例：Newton 改动的完整复现

对应网表为 `component/trans/test/netlists/sram_6t_write.sp`，运行命令为：

```bash
./build/lspice_transient component/trans/test/netlists/sram_6t_write.sp --method tr
```

电路是两个交叉耦合 CMOS 反相器加两个 NMOS access transistor 的 6T SRAM。初态由 `.IC` 设为 `Q=1.8 V`、`QB=0 V`；`BL=0 V`、`BLB=1.8 V`。`WL` 在 `50 ps` 开始由 `0 V` 上升至 `1.8 V`，上升时间为 `5 ps`。因此本次写入的预期终态是：

```text
Q  -> 0 V
QB -> 1.8 V
```

网表使用了 `TOX=20n`、`CGSO/CGDO/CGBO` 以及结电容参数；因此会启用当前 MOS1 的非线性端口电荷瞬态模型。瞬态分析为 `.TRAN 1p 400p UIC`，并观察 `V(wl)`、`V(bl)`、`V(blb)`、`V(q)`、`V(qb)`。

### 修改 Newton 前的表现

旧的仅更新量判据配合可缩小至 `alpha=1e-14` 的 damped Newton 可以让仿真跑到 `400 ps`，但得到的末点为：

```text
V(wl) = 1.8 V
V(bl) = 0 V
V(blb) = 1.8 V
V(q) = 0.0002255 V
V(qb) = 1.2925094 V
```

`Q` 已经被位线拉低，此时 `MP2`（交叉耦合 PMOS）和 `MAX2`（连接 `BLB` 的 access NMOS）都应把 `QB` 拉向 `VDD=1.8 V`。`QB=1.2925 V` 是受 NMOS 阈值限制的高电平量级（还包含体效应），不是合理的 6T SRAM 写入终态，也不是由 cell ratio 导致的常规写失败；它表明求解停在 MOS 分段边界附近的伪稳态。

### 本轮 Newton 修改与结果

本轮在 `transient_solver.cpp` 中同时做了两项修改：

1. 收敛必须同时满足更新量容差和 residual L2 容差：

   \[
   \mathrm{updateRatio}\le1,\qquad \lVert r(x_{k+1})\rVert_2\le\mathrm{residualTol}
   \]

2. Armijo 回溯的最小阻尼从 `alpha=1e-14` 提高为 `alpha=1e-6`。若到该下限仍无法使 merit function 下降，当前 Newton attempt 失败，外层将 transient 时间步减半后重试。

在保持 `alpha_min=1e-6` 的前提下，依次测试：

| residualTol | 结果 |
| --- | --- |
| `1e-4` | 30 秒内未完成；最后进度日志为 `10%`、`t=40 ps`，未越过 WL 的 `50 ps` 边沿。 |
| `1e-3` | 结果相同：30 秒内未完成，最后进度日志仍为 `10%`、`t=40 ps`。 |

所以这些 Newton 改动没有让 SRAM 得到正确写入终态；它们只是把原先被“极小阻尼 + 仅更新量”掩盖的残差问题暴露为不收敛/反复缩步。把 residualTol 再放宽会重新允许伪稳态，并不是修复。

## 后续改进

因此，长期修复不应依赖放宽容差、调整 Newton 收敛阈值或继续压低阻尼下限；必须改 MOS1 模型：先构造连续的 `Qgs/Qgd/Qgb`，再由其导出电容和 Jacobian，而不是直接用分段 `C(V)` 乘电压构造电荷。该模型改造留待后续实现；完成后应重新收紧容差并检查环振和 SRAM 波形与收敛性。
