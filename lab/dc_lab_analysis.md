# DC Lab Analysis: 常见模拟电路和多稳态电路的dc实验

对于单工作点电路，主要看普通 DC operating point 的收敛路径：

```text
NR -> damped NR -> source stepping -> junction gmin stepping -> homotopy（单解，到第一个t=1就结束）
```

对于多稳态电路，问题不只是“能不能收敛”，还包括“沿哪条分支找到哪个平衡点”。这里使用多解 homotopy：

```text
lspice_nonlinear_dc --multi homotopy
-> solveNonlinearDcMultiStable()
-> traceHomotopyArclengthSolutions()
```


## 总览

### 单工作点 / 普通 DC 收敛 / 常见模拟电路单元

| 电路 | 主题 | 原始收敛方式 | 后来的关键想法 |
|---|---|---:|---|
| stress01 | 正向二极管硬导通 | damped NR | 初始斜率太小，Newton 一步会飞太远 |
| stress02 | Zener 击穿膝点 | damped NR | zener区斜率很大，默认流程会被 damped NR 接住 |
| stress03 | MOS cascode 无中间泄放 | junction gmin stepping | 高阻内部节点需要小信号锚点 |
| stress03b | MOS cascode 加中间泄放 | NR | 一个很弱的物理 DC 路径也能显著改善矩阵 |
| stress04 | CMOS inverter trip point | NR | 饱和区附近小信号模型一旦对上，收敛会很快（很模拟电路的直觉） |
| stress05 | cascoded differential pair | junction gmin stepping | 电流源先到，电流路径还没建立 |
| stress05b | MOS tail current source | junction gmin stepping | 真实 MOS tail 比理想尾电流源更接近器件语义，但仍需要建立 stack 工作区 |
| stress05c | semantic weak ties | damped NR | 用 `TAIL-TAILG`、`MID-TAIL`、`PCAS-VDD` 这些弱连接把结构语义写进辅助电路 |
| stress05d | semantic weak ties + `OUTP-OUTN` | damped NR | 输出差模弱锚点不改最终对称解，但会改变普通 NR 的失败路径 |
| stress06 | 简单反馈 CS 放大器 | NR | 反馈不一定难，关键看是否有明确 DC 锚点 |
| stress01 source-only | 正向二极管硬导通 | source stepping, 11 iterations | `lambda: 0 -> 0.1 -> 1.0`，可作为强制 source stepping 的基础对照 |
| stress02 source-only | Zener 击穿膝点 | source stepping, 10 iterations | source stepping 能解到同一工作点，但 auto 里 damped NR 先成功 |
| stress05c source-only | semantic weak ties | source stepping, 15 iterations | source stepping 能走通；语义弱连接已经让问题主要由 damped NR 接住 |
| stress05d source-only | semantic weak ties + `OUTP-OUTN` | source stepping, 15 iterations | `OUTP-OUTN` 弱 tie 不改变 source stepping 的最终对称工作点 |

### 多稳态 / 多解 homotopy

从 stress07 开始，问题不再只是“普通 DC 能不能收敛”，而是“同一个电路方程有几个平衡点，以及 homotopy 追到的是哪条分支”。这里按照多稳态图景重新整理为六个主 case：

| 顺序 | 电路 | 主题 | 多解 homotopy 现象 | 后来的关键想法 |
|---:|---|---|---:|---|
| 1 | stress07 latch family | CMOS latch | 对称版只到 `Q=QB`；07b/07c 分别到两边稳定态 | 强正反馈 + 对称性会把路径锁在亚稳分支；极弱不对称能选分支 |
| 2 | sfu_schmitt1_bjt | SFU BJT Schmitt 1 | 3 个 DC 解 | 两个稳定态 + 一个中间亚稳态；阈值直觉来自 `V_BE≈0.7+V_E` |
| 3 | sfu_schmitt2_bjt | SFU BJT Schmitt 2 | 3 个 DC 解 | 同样是 Schmitt 三根，但节点约束和反馈位置不同 |
| 4 | cmos_schmitt_mos_feedback | MOS feedback CMOS Schmitt | 3 个 DC 解 | 第二级 inverter 输出驱动 MOS feedback，把中间节点拉向当前状态 |
| 5 | cmos_schmitt_cascode_feedback | cascode CMOS Schmitt | 3 个 DC 解 | cascode midpoint feedback 的 CMOS Schmitt 测试，同样看到两稳态 + 一亚稳态 |
| 6 | sfu_chua_bjt | SFU Chua BJT | 当前只记录 1 个解 | Chua 暴露的是路径追踪/corrector 能力；当前 continuation 还没复现 SFU 多解 |

---

## 一、单工作点 / 普通 DC 收敛

### 1. stress01: 正向二极管硬导通

网表：

```text
component/dc/test/netlists/stress_01_forward_diode_hard.sp
```

这个电路是一个大电压源、小串联电阻、正向二极管。当前版本把电压源加到 30V：

```text
V1 vdd 0 30
```

它看起来简单，但对 Newton 来说很典型：二极管从 0V 初值开始，指数曲线在一开始的斜率很小。

#### auto 模式

默认 auto 流程下，普通 NR 没能在 100 次内收敛。随后 damped NR 收敛：

```text
strategy: damped NR
iterations: 9
V(OUT) = 0.8789218634
I(V1)  = -5.824215627
```

#### 看到的现象


初始点在 0V 附近时，二极管切线太缓。

也就是说，在当前 stamp 点，二极管伴随模型给出的导数 `gd` 很小。MNA 矩阵会认为二极管几乎不导通，于是第一步 Newton 会把节点推得很远。推到另一边以后，指数电流突然变大，下一次线性化又完全变样。

实际 trace 也证明了这一点。带 `OUT` trace 跑普通 NR，第一步就直接把 `OUT` 推到了电源端：

```text
[NR] iter   1  max_update/tol = 999966.67  residual_l2 = inf
         trace  V(OUT)=30
[NR] iter   2  max_update/tol = 999806.63  residual_l2 = inf
         trace  V(OUT)=29.974148
[NR] iter   3  max_update/tol = 499951.65  residual_l2 = inf
         trace  V(OUT)=29.948296
[NR] iter   4  max_update/tol = 333311.84  residual_l2 = inf
         trace  V(OUT)=29.922444
```

到第 100 次普通 NR，它仍然还在高压端附近：

```text
[NR] iter 100  max_update/tol = 10100.99  residual_l2 = inf
         trace  V(OUT)=27.44065202
```

所以这个 case 的普通 NR 不是“完全不动”，而是第一步跑到接近 `VCC`，随后沿着很差的线性化路径一点点往回挪。真正的解在：

```text
V(OUT)=0.8789218634
```

这也解释了为什么 damped NR 一开始把步长压得很小，反而能直接留在合理的二极管导通区附近。

#### 电路直觉

所谓的伴随模型其实就是对iv特性曲线求切线，从这点上讲，模拟电路的小信号模型很能助力分析收敛过程。



### 2. stress02: Zener 击穿膝点

网表：

```text
component/dc/test/netlists/stress_02_zener_breakdown_knee.sp
```

这个电路把工作点放在反向击穿 knee 附近：

```text
V1 vdd 0 20
R1 vdd out 2k
DZ 0 out DZMOD
.MODEL DZMOD D IS=1e-14 N=1 BV=5 GMIN=1e-14
```

这里 `DZ 0 out` 的阳极在地、阴极在 `out`。当 `out` 为正并超过大约 5V 时，二极管进入反向击穿区。最终工作点是：

```text
V(OUT) = 5.705634323
I(V1)  = -0.007147182839
```

也就是 20V 电源通过 2k 电阻给 Zener 提供大约 7.15mA 击穿电流。这个点不在普通反向漏电区，而是在 Zener knee 之后一点点。

这个电路和 stress01 的困难不完全一样。stress01 的核心是初始切线太缓；stress02 还多了一个 Zener knee：

```text
未击穿区：电流很小，局部导数很小；
击穿区：电流快速增加，局部导数很大；
knee 附近：导数从小到大剧烈变化。
```

所以 Newton 如果一步跨过 knee，就会突然从“几乎不开”的局部模型跳到“击穿导数很大”的局部模型。这也就是为什么依然要用damped NR。

#### auto 模式

普通 NR 失败，damped NR 收敛：

```text
strategy: damped NR
iterations: 8
V(OUT) = 5.705634323
I(V1)  = -0.007147182839
```

#### 看到的现象

普通 NR 的 trace 说明它也会第一步跑到电源端：

```text
[NR] iter   1  max_update/tol = 999950  residual_l2 = inf
         trace  V(OUT)=19.99999998
[NR] iter   2  max_update/tol = 928191.34  residual_l2 = inf
         trace  V(OUT)=19.97414798
[NR] iter   3  max_update/tol = 481379.27  residual_l2 = inf
         trace  V(OUT)=19.94829598
```

到第 100 次，它还在很高的电压：

```text
[NR] iter 100  max_update/tol = 10093.123  residual_l2 = inf
         trace  V(OUT)=17.44065201
```

但真实解在 5.7V 左右。这说明普通 NR 先把 `OUT` 推到远离 Zener knee 的深击穿区，然后每一步只很慢地往回走。深击穿区的指数/击穿模型导数很大，且 residual 已经溢出到 `inf`，所以这个路径对 Newton 来说非常差。

damped NR 的第一步则完全不同：

```text
[damped NR] iter   1  Armijo alpha = 0.25
         trace  V(OUT)=4.999999996
[damped NR] iter   2  Armijo alpha = 0.03125
         trace  V(OUT)=5.468749996
[damped NR] iter   3  Armijo alpha = 0.015625
         trace  V(OUT)=5.683338094
```

它一开始就把步长压下来，直接落在 Zener knee 附近，而不是冲到 20V 深击穿区。这就是 damped NR 在 stress02 上特别有效的原因。

trace 里有一个一开始让人困惑的现象：

```text
iter 2: max_update/tol = 85698.615
iter 3: max_update/tol = 861712.85
```

看上去第三次的 update 反而变大了。
后来我们加了 `residual_l2`，才看清楚：

```text
Armijo 控制的是 residual merit 的下降，
不是 max_update/tol 每一步单调下降。
```

所以 update 变大不一定代表算法“变坏”。在 nonlinear solve 里，`max_update/tol` 只是当前 Newton 修正量大小，`residual_l2` 才更接近“方程还不满足多少”。

这个例子还提醒了一点：trace 只看 `V(OUT)` 有时不够。`max_update/tol` 是所有 MNA unknown 的最大归一化更新，包括电压源支路电流 `I(V1)`。有时候节点电压看着没怎么动，但支路电流在动。



### 3. stress03: MOS cascode 无中间泄放

网表：

```text
component/dc/test/netlists/stress_03_mos_cascode_no_mid_leak.sp
```

这是第一个真正把电路语义和 MNA 矩阵连起来的例子。一个 NMOS cascode 结构，中间节点 `MID` 没有显式泄放电阻。

#### 一开始怎么收敛

冷启动时需要 junction gmin stepping：

```text
strategy: junction gmin stepping
iterations: 19
V(MID) = 0.297676352
V(OUT) = 0.9692570641
```

这个电路的关键不是“MOS 很非线性”这么泛泛一句，而是 `MID` 的拓扑身份很尴尬：

```text
M1: mid g1 0   0
M2: out g2 mid 0
```

`MID` 是下管 M1 的 drain，同时又是上管 M2 的 source。它没有一个显式的 `RLEAKM` 到地，也没有独立电压源直接定义它。冷启动全 0 时，MOS channel 和 bulk junction 的小信号路径很弱，`MID` 在第一轮 Jacobian 里接近高阻内部节点。这个时候普通 NR/damped NR 不是缺一个“好一点的数字”，而是缺一个可靠的局部小信号通路。

一开始 `gmin` 很大时，MOS 的 bulk-source / bulk-drain junction 被临时加强。对这个电路来说，`MID` 会通过 M1/M2 的 junction gmin 被锚到 body 参考；随着 `gmin` 降低，路径逐渐接近原电路：

```text
gmin path:
1e-3 -> 5e-6 -> 2.5e-8 -> 1.25e-10 -> 1e-12

final:
V(MID)=0.297676352
V(OUT)=0.9692570641
```

这里后来经过多次测试后，决定把 `junctionGminReduction` 从保守的 `0.1` 改到 `0.005`，这样可以加速收敛。这不是改变最终电路，只是让 gmin 从强锚点更快降到目标值；在 stress03 上，迭代数从原来的三十多次降到 19 次。

#### 初值对 gmin 基本没用

我们尝试了更有语义的初值：

```text
VDD = 1.2
OUT = 1.2
MID = 0.2
```

这个初值来自 cascode 的电路语义：

```text
OUT 先靠近电源；
MID 不是 0，而是给下管留一个合理的 VDS；
```

但重新跑 current solver 后，结论很明确：这个初值对 junction gmin stepping 基本没有帮助。

```text
零初值 + forced gmin:
iterations = 19

语义初值 + forced gmin:
iterations = 19
```

trace 也几乎一样。零初值第一层 `gmin=1e-3` 的第一步是：

```text
V(MID)=0
V(OUT)=0.1333333333
```

语义初值第一层 `gmin=1e-3` 的第一步是：

```text
V(MID)=-1.000000083e-11
V(OUT)=0.1333333333
```

也就是说，虽然我们给了 `OUT=1.2, MID=0.2`，但是强 `gmin` 辅助电路第一下就把状态拉回它自己的辅助解。后面每一层又都以上一层 gmin 的解为初值，而不是回到我们手写的 `x0`。所以这里的主导因素不是初值，而是：

```text
gmin path:
1e-3 -> 5e-6 -> 2.5e-8 -> 1.25e-10 -> 1e-12
```

这说明 gmin stepping 的本质是“改电路再退火”，不是“给 Newton 一个更聪明的初值”。它能救 stress03，是因为它临时补上了 `MID` 的小信号锚点；但一旦这个辅助电路足够强，手写初值很快会被洗掉。

#### 但初值会加速 homotopy

homotopy 就不一样了。这里的 modified FP homotopy 不是只把 `x0` 当成 Newton 初始猜测，而是直接把它写进辅助方程：

```text
h(x,t) = t f(x) + (1-t) A (x - x0)
```

所以 `x0` 是 `t=0` 的起点。改 `x0` 不是只改第一步 Newton，而是改变整条 homotopy 曲线从哪里出发。

```text
零初值 + forced homotopy:
iterations = 34
arclength steps = 7
final t=1 Newton = 7

语义初值 + forced homotopy:
iterations = 28
arclength steps = 6
final t=1 Newton = 5
```

**零初值** homotopy 在最后 `t=1` polish 阶段还出现了一次$\alpha$很小的 damping：

```text
Armijo alpha = 0.001953125
```

**语义初值**版本没有这一下大幅退步，最后 polishing 也更短。这说明这个 cascode 的语义初值对 homotopy 是真的有用的：它让辅助路径从一个更像真实工作点的地方出发，少绕一段路。

#### 电路直觉

对 stress03，最准确的总结是：

```text
gmin:
    救的是拓扑小信号锚点。
    它通过临时 junction conductance 改了辅助电路。
    初值很快被第一层强 gmin 洗掉。

homotopy:
    救的是路径。
    x0 是 homotopy 曲线的起点。
    语义初值会让路径更短、更少需要 damping。
```

这个例子真正有意思的地方就在这里：同一个语义初值，对 gmin 和 homotopy 的作用完全不一样。gmin 更像把缺失的小信号通路临时补上；homotopy 才真正把初值当成路径起点。这也给了我们一个启发，就是利用电路语义的dc收敛可以更多地利用homotopy（**虽然homotopy在几种收敛办法里我觉得电路语义是最不明确的（）**），此外还有一种办法会在stress05里面提供。从这个例子中，至少知道了cascode提供初值的话，可以让中间节点和tail cascode管的source等电势，这一点在stress05中将会以一种更普适，个人认为也更优雅的一种方式出现。

---

### 3b. stress03b: MOS cascode 加中间泄放

网表：

```text
component/dc/test/netlists/stress_03b_mos_cascode_with_mid_leak.sp
```

这是 stress03 的对照组：给 `MID` 加一个很弱的显式泄放电阻。

#### 一开始怎么收敛

普通 NR 就收敛了：

```text
strategy: NR
iterations: 7
V(MID) = 0.2976707264
V(OUT) = 0.9692332693
```

第一步 trace 很有代表性：

```text
iter 1: V(MID)=0, V(OUT)=1.199999996
iter 2: V(MID)=0.1618684997, V(OUT)=0.5784120103
iter 3: V(MID)=0.2597483977, V(OUT)=0.9692799896
```

`MID` 没有遇到真正的 floating 失败，因为它有一个明确的 DC 路径。

#### 启发

这说明：

```text
1G 电阻虽然很弱，
但它给 MNA 矩阵提供了确定的电导项。
```

它不一定显著改变最终工作点，却能让 Jacobian 在冷启动时不那么脆弱。

这里我们也区分了两件事：

```text
弱泄放电阻：改变电路，但影响可能很小；
初值：不改变电路，但只影响迭代起点。
```

### 4. stress04: CMOS inverter trip point

网表：

```text
component/dc/test/netlists/stress_04_cmos_inverter_trip.sp
```

这是 CMOS inverter 输入放在翻转点附近。它不像 cascode 那样有明显 floating internal node，但有高增益、强非线性。

#### 一开始怎么收敛

普通 NR 收敛：

```text
strategy: NR
iterations: 7
V(IN)  = 0.9
V(OUT) = 0.899629782
I(VDD) = -61.84394983uA
```




#### 初值



trace 里很明显：

```
iter 1: V(OUT)=0.0007137
iter 2: V(OUT)=0.2324
iter 3: V(OUT)=0.3516
iter 4: V(OUT)=0.4205
iter 5: V(OUT)=0.4909
iter 6: V(OUT)=0.8996
iter 7: converged
```

从trace中可以看出，一旦迭代进入 MOS 的合理工作区，尤其是饱和区附近，level1 小信号模型就很快对上。前面慢，是因为当前 stamp 点还不像最终工作点。`OUT` 很低时，PMOS/NMOS 的工作区组合和目标 trip point 附近不一样，Newton 每一步看到的是“错误工作区的小信号电路”。它当然能往正确方向走，但局部线性模型对目标点的代表性不强。后面进入饱和区后很明显两个ro都比较大，所以更快地收敛了。这也很符合iv曲线。


所以一个很自然的想法是如果一开始把 `OUT` 放在 0.9 附近，应该会好很多。简单跑了一下，2步就收敛了。

这其实符合很模拟电路：放大器/反相器在工作点附近，本质上就是 gm、gds、ro 这些小信号量。Newton 迭代的 Jacobian 正是在每一步生成这些小信号量。

#### 电路直觉

stress04 让我们把“收敛快慢”翻译成了小信号语言：

```text
如果当前 stamp 点的 gm/gds 能代表目标工作区，
Newton 会很快。

如果当前 stamp 点完全不在目标工作区，
Newton 就是在拿错误的小信号电路解大信号问题。
```

### 5. stress05: cascoded differential pair with ideal tail current source

网表：

```text
component/dc/test/netlists/stress_05_cascoded_diff_pair.sp
```

这是一个我觉得很有意思也很有代表性的例子：双端 NMOS differential pair，输入支路和 PMOS load 都用了二级 cascode，底部是理想尾电流源。结合了模拟电路最常用的三个unit：电流镜、差分对、cascode。

#### 一开始怎么收敛

冷启动需要 junction gmin stepping：

```text
strategy: junction gmin stepping
iterations: 20
V(TAIL) = 0.2540290093
V(MIDP) = V(MIDN) = 0.5907078221
V(OUTP) = V(OUTN) = 2.405999709
I(VDD) = -80.00600118uA
```
仔细分析电路，可以发现用gmin stepping的原因：

```text
理想电流源在 MNA 里从第一轮就要求抽电流；
但 MOS 堆叠在全 0 初值下还没有建立真实电流路径。
```

也就是：

```text
电流源先到位，
电流通路还没到位。
```

在全 0 初值下，很多 MOS 被 stamp 在关断/错误区域。上面的 cascode、load、内部节点还没有合理 gm/gds。于是 KCL 要求和小信号路径不匹配。

这里容易误解的一点是：junction gmin 并不是直接提供 drain-source channel 电流。它加的是 MOS 的 bulk-source / bulk-drain junction conductance：

```text
NMOS drain/source -> bulk=0
PMOS drain/source -> bulk=VDD
```

也就是说，它等于给内部节点临时多加了一些到 rail 的电流释放路径。理想尾电流源从 `TAIL` 抽电流时，早期辅助电路可以先通过这些 bulk junction gmin 让 KCL 闭合，而不是立刻要求还没建立起来的 MOS channel 承担全部电流。

随着 gmin 一步步降回目标值，这些临时释放路径变弱；节点电压被带到合理区域后，真正的 drain-source channel 电流才逐渐接管。最终解里主要满足电流源的仍然是 MOS 堆叠的真实 channel 路径。

所以这个问题不是 gate 没有更新。`VINP/VINN/VBN/VBP1/VBP2` 这些 gate 从第一轮开始就已经被电压源固定了。真正没定的是 MOS 堆叠里的 drain/source 内部节点：

```text
TAIL
MIDP / MIDN
OUTP / OUTN
PCASP / PCASN
```

MOS 的线性化不只看 gate，还要看 `VGS/VDS/VBS`。也就是说，source、drain、body 的当前电压同样决定它会被 stamp 成哪个工作区、有什么 `gm/gds`。

以左半边为例：

```text
MNINP  midp inp tail 0
MNCASP outp vbn midp 0
```

如果 `MIDP` 先被定在合理值，输入管的 drain 和 cascode 管的 source 就都有了比较合理的参考，Newton 会好办很多。可是在原始 stress05 里，`TAIL`、`MIDP`、`OUTP`、`PCASP` 都是未知量，而且一级接一级互相依赖：

```text
TAIL 是输入管 source；
MIDP 是输入管 drain，也是 cascode 管 source；
OUTP 是 cascode 管 drain，也是 PMOS load/cascode 的输出节点；
PCASP 是 PMOS load 的中间节点。
```

因此困难不是“gate 第二轮就有值了，channel 应该马上建立”，而是所有关键 drain/source 工作点都还没成形。junction gmin 和后面的 semantic weak ties，本质上都是给这些内部节点一些临时锚点，让第一轮、第二轮的伴随模型不要完全靠错误的 channel stamp 自己找路。



### 5b. stress05b: 把 ideal tail 换成 MOS tail

网表：

```text
component/dc/test/netlists/stress_05b_cascoded_diff_pair_mos_tail.sp
```

我们把理想尾电流源换成 NMOS tail current source：

```text
VTAILG tailg 0 0.65
MTAIL tail tailg 0 0 NM W=20u L=1u
```
这个 `0.65V` 来自粗略 Sah/level1 饱和电流估算：

```math
I_D \approx {1 \over 2} K_P {W \over L} V_{ov}^2
```

带入：

```math
80\mu A \approx {1 \over 2}\cdot 200\mu \cdot 20 \cdot V_{ov}^2
```

得到：

```math
V_{ov} \approx 0.2V,\qquad V_{GS}\approx V_{TO}+V_{ov}\approx 0.65V
```
一开始这个想法是：既然 stress05 的困难来自“理想尾电流源先要求电流，但 MOS 堆叠还没建立电流路径”，那把理想电流源换成一个真实 MOS tail，也许能利用 tail 器件自己的 gmin、bulk junction让电流流向更自然一点。

但后来结果说明，这个方向只能解决很小一部分问题。`MTAIL` 确实比理想电流源更像真实偏置器件，但上面的中间节点仍然没被定住:
```text
MIDP / MIDN
OUTP / OUTN
PCASP / PCASN
```


#### 收敛算法依然是gmin stepping

冷启动仍然需要 gmin stepping。也就是说，只把理想电流源换成 MOS tail，并没有自动解决问题。

当前默认 gmin stepping 参数下，冷启动结果是：

```text
strategy: junction gmin stepping
iterations: 20
V(TAIL) = 0.2535906031
V(MIDP) = V(MIDN) = 0.5902725578
V(OUTP) = V(OUTN) = 2.405453246
I(VDD) = -80.41174444uA
```

原因是：

```text
VTAILG 从第一轮被电压源固定到 0.65V；
但 tail/source/drain 周围的节点仍然从 0 开始。
```


这些点还是 cascoded differential pair 的高阻内部节点。只要它们还从全 0 初值开始一起漂，输入管、cascode 管、PMOS load 的 `VDS/VBS` 就仍然不对，真实 channel 路径还是不能在第一轮自然建立。所以 stress05b 的结果是一个负结论：tail 的器件语义有帮助，但不足以替代对中间节点的锚定。


#### 加一些电路直觉的初值

由上述讨论知道，不能只给 gate 初值。
mirror 输入管的 drain 也应该有一个合理的初值。因为current mirror工作在饱和区，我们不妨让mirror管的drain和gate保持一致。

于是我们给：

```text
TAIL  = TAILG
```

结合stress03里面的想法，再进一步，把 cascode 也加进来：

```text
MIDP  = TAIL
MIDN  = TAIL
PCASP = VDD
PCASN = VDD
```

这就是“mirror + cascode semantic x0”：

```text
current mirror / diode-connected: drain ~= gate
NMOS cascode lower internal node: mid ~= local common source
PMOS cascoded load source-side node: pcas ~= vdd
```

#### 结果

这个语义初值不再配合gmin stepping，而是配合 damped NR 收敛，而且速度有了很大提升：

```text
strategy: forced damped NR cascode/mirror semantic x0
iterations: 11
V(TAIL) = 0.2535906039
V(MIDP) = V(MIDN) = 0.5902725611
V(OUTP) = V(OUTN) = 2.405453256
I(VDD) = -80.41173659uA
```

但初值是一次性的。如果猜得不够准，纯 NR 仍然可能跳出吸引域。所以它需要 damping 保护。

### 5c. stress05c: semantic weak ties

网表：

```text
component/dc/test/netlists/stress_05c_cascoded_diff_pair_mos_tail_semantic_leaks.sp
```

这是整个dc收敛里最有趣的实验之一。

相比于stress05b，我们没有直接把语义值硬塞给 `x0`，而是把“应该相近”的节点用 1G 电阻弱弱连起来：

```text
RXT  tail  tailg 1gig
RXMP midp  tail  1gig
RXMN midn  tail  1gig
RXPP pcasp vdd   1gig
RXPN pcasn vdd   1gig
```

#### 一开始怎么收敛

`05c` 自己用 damped NR 收敛，这点和前面的初值很像，这很自然：

```text
strategy: damped NR
iterations: 11
V(TAIL) = 0.2535917551
V(MIDP) = V(MIDN) = 0.590272984
V(OUTP) = V(OUTN) = 2.405453904
I(VDD) = -80.41134202uA
```

但同时我也开始担心起来：加 1G 电阻是不是改了电路，可能影响解的准确性？05c 严格说不是原电路。于是我们做了严谨验证：

```text
先用 05c 弱扰动电路求一个工作点；
再把这个工作点拿去作为 05b 原电路的初值；
然后去掉所有 weak ties，跑原始 05b。
```

结果原始 05b 用纯 NR 两步收敛到原本的解：

```text
05c 引路 11 次 + 05b 原电路 polish 2 次 = 13 次
```

从原来的：

```text
20 次 gmin stepping
```

变成：

```text
13 次 topology-aware auxiliary circuit + final Newton polish
```

而且最终校正的是原始 05b，不是 05c，所以答案没有被 weak ties 污染。

#### 结论

这个实验比“直接给初值”更优雅：

```text
直接给初值：
    离散、一次性、猜错可能会有很大的副作用。

semantic weak ties：
    把电路语义变成连续弱约束；
    solver 仍然要自己满足 KCL/KVL 和器件方程；
    最后还能回到原电路 polish。
```

它和普通 gmin 的区别很关键：

```text
gmin: 所有节点往地拉，语义粗。
weak ties: 按 mirror/cascode 结构，把应该相近的节点弱连接。
```

这不是万能方法，但对 current mirror、cascode、bias stack 这一类模拟电路非常有意义。 **我的想法是，如果确实有办法可以识别出模拟电路里常用的一些unit，比如说cascode，电流镜，那么我是不是可以用类似的办法先求一个好求的初值，然后直接收敛呢？** 这和stress03里的homotopy+初值有点类似，不过不太一样的办法。在这里我们对cascode和电流镜都加了一些更符合电路语义的处理，事实证明确实加速了求解。

### 5d. stress05d: semantic weak ties + OUTP-OUTN weak tie

网表：

```text
component/dc/test/netlists/stress_05d_cascoded_diff_pair_mos_tail_semantic_leaks_out_tie.sp
```

这个版本是在 05c 的基础上，再加一根 1G 的输出差模弱连接：

```text
ROUT outp outn 1gig
```

#### 一开始怎么收敛

最终仍然是 damped NR 收敛，迭代数和工作点基本不变：

```text
strategy: damped NR
iterations: 11
V(OUTP) = V(OUTN) = 2.405453904
V(MIDP) = V(MIDN) = 0.590272984
V(TAIL) = 0.2535917551
I(VDD) = -80.41134202uA
```

相比 05c，**真正变化的是普通 NR 的失败路径：05c 会打印满 100 步发散轨迹，而 05d 在第 3 步附近就更早暴露数值病态，然后进入 damped NR。**

#### 我的解释

`OUTP-OUTN` 的 1G 电阻约束的是差模方向。对完全对称输入来说，最终解满足 `OUTP=OUTN`，所以这根电阻在最终工作点没有电流，也不会改变对称解。

但在 Newton 中间过程里，它会改变差模自由度的 Jacobian 结构，使普通 NR 的错误路径更快露馅。它不是 05c 收敛改善的核心；真正关键的仍然是 `TAIL-TAILG`、`MID-TAIL`、`PCAS-VDD` 这些更贴近结构语义的 weak ties。

#### 想法

当时做05d是想引入一些差分对的电路语义，但效果不太好，而且更容易让NR崩溃在这里是好处，但是并不普适。所以我觉得我还是需要未来探索有没有更适合差分对的初值语义做法。

---

### 6. stress06: 简单反馈 common-source 放大器

网表：

```text
component/dc/test/netlists/stress_06_feedback_common_source.sp
```

这个电路是单端 common-source 放大器，带简单反馈网络。它不是多级复杂反馈，只是用来观察 gate/output 偏置互相耦合时 Newton 的表现。

#### 一开始怎么收敛

普通 NR 收敛：

```text
strategy: NR
iterations: 4
V(GATE) = 0.7508488632
V(OUT)  = 0.7536207073
I(VDD)  = -91.88348275uA
```

trace：

```text
iter 1: V(GATE)=0.749925, V(OUT)=0.749925
iter 2: V(GATE)=0.750850, V(OUT)=0.753626
iter 3: V(GATE)=0.750849, V(OUT)=0.753621
iter 4: converged
```

#### 想法

当时让gpt写这个网表我是想看反馈的影响，但很明显这里反馈不够复杂。我的想法是等下周我把razavi那本书里的反馈再复习一遍，然后写几个更复杂的反馈网络试试看。

---

### Source-only 对照实验

前面的 stress01 到 stress06 都按 auto/default 流程分析。有点令我惊讶地是，在这些电路里，没有主动用source stepping的。我目前的求解顺序是NR->damped NR->source stepping->gmin stepping->homotopy。 也就是说，要么全部被damped NR解决了，要么就是source stepping也解不了直接给了gmin stepping。这一度让我觉得source stepping有点没用。为了单独观察 source stepping，后来给 nonlinear solver 加了强制策略模式：

```bash
component/dc/bin/nonlinear_solver.out <netlist> --only-source
```

当前 source stepping 参数是：

```text
sourceStepInitial = 0.1
sourceStepGrowth = 10.0
sourceStepGrowthIterationLimit = 10
```

`lambda` 步长不是每次机械增长，而是看当前这个 source level 的 Newton 收敛代价。

```text
先解 lambda = 0 的零源问题；
然后从 lambda = 0.1 开始；

如果本轮 Newton 收敛：
    若本轮 iterations <= sourceStepGrowthIterationLimit，
    说明这一级 source 对当前解来说不难，
    下一步 step *= sourceStepGrowth；

    若本轮 iterations 更大，
    说明这一级已经有点吃力，
    下一步不继续激进增大 step；

如果本轮 Newton 失败：
    step *= 0.5。
```

所以现在的 `sourceStepGrowthIterationLimit = 10` 是一个“根据 NR 收敛次数判断能不能加速”的阈值。比如 stress01/stress02 里，`lambda=0.1` 这一级收敛不难，于是下一步直接把 step 从 `0.1` 放大到 `1.0`，路径就变成：

```text
lambda: 0 -> 0.1 -> 1.0
```

这比固定小步长 source stepping 少很多中间问题；但它仍然保留了失败减半的保护。

这组 source-only 实验不改变电路，只改变 solver mode。它们的作用是把“source stepping 能不能解这个电路”和“auto 流程会不会走到 source stepping”分开。

不过我个人感觉source stepping对于电路的自适应能力确实小于damped NR，主要还是参数的调整。从上面看我选的参比较激进，个人觉得是测试电路太简单的原因。等电路复杂肯定就需要做一些调整，参数肯定不会这么激进。相对来说damped NR调整的就少很多，更多是armijo条件自己就做好了限定。

#### stress01 source-only

```text
strategy: source stepping
iterations: 11
lambda: 0 -> 0.1 -> 1.0
V(OUT) = 0.8789218634
I(V1)  = -5.824215627
```

stress01 的 source stepping 能解到和 auto 一样的工作点。但 auto 中 damped NR 9 次就收敛，所以不会实际进入 source stepping。

#### stress02 source-only

```text
strategy: source stepping
iterations: 10
lambda: 0 -> 0.1 -> 1.0
V(OUT) = 5.705634323
I(V1)  = -0.007147182839
```

stress02 也是同样结论：source stepping 能走通，但默认流程中 damped NR 8 次已经成功。

#### stress05c / stress05d source-only

```text
stress05c:
strategy: source stepping
iterations: 15
V(TAIL) = 0.2535917551
V(OUTP) = V(OUTN) = 2.405453904

stress05d:
strategy: source stepping
iterations: 15
V(TAIL) = 0.2535917551
V(OUTP) = V(OUTN) = 2.405453904
```

05c/05d 的 source-only 也能收敛，但不比 damped NR 更有优势。这里的关键已经不是 source path，而是 semantic weak ties 把模拟结构语义写进了辅助电路；auto 中 damped NR 会先接住。

#### 小结

source stepping 是有用的路径工具，但在这几个 case 上，它主要用于对照：

```text
source stepping 能解；
但 auto 默认流程更常被 damped NR 提前接住。
```

还有一个就是从结果上看source stepping普遍迭代次数更多，在目前dense求解的前提下，这个是很致命的。但是我想如果到了sparse求解，这个劣势会减小很多，一次矩阵乘法的求解时间和一次LU分解的求解时间的差距会变小，这个时候，dampedNR的花费时间未必更短，因为armijo条件的计算本身依赖多次矩阵乘法求残差。

尽管如此，目前用iteration的次数判断计算花费时间依然具有参考价值。

---

## 二、多稳态 / 多解 homotopy

单工作点实验主要看“哪一种收敛策略更容易到达同一个 operating point”。多稳态实验不一样。这里真正要看的不是一个 solver 成功或失败，而是：

```text
1. 电路本身有几个 DC 平衡点；
2. dc会落到哪几个；
3. homotopy 追的是哪条解曲线；
4. 轻微电路扰动会不会改变分支选择。
```

这一组的主线是强正反馈。Schmitt trigger 和 latch 都有清楚的电路图景：两个稳定状态之间夹着一个中间亚稳态。Chua 电路更复杂，它不是简单的三根图像，而是高维非线性电路里的多工作点路径追踪问题。

从这里开始，求解模式不再是 auto，而是：

```text
lspice_nonlinear_dc <netlist> --multi homotopy
```

也就是强制用 homotopy 的多解求法。求得不同的工作点是 homotopy 的优势。
### 7. CMOS latch: 对称、亚稳态和分支选择

网表：

```text
component/dc/test/netlists/stress_07_cmos_latch_symmetric.sp
component/dc/test/netlists/stress_07b_cmos_latch_asymmetric_leak.sp
component/dc/test/netlists/stress_07c_cmos_latch_asymmetric_leak_mirror.sp
```

这是最经典的双稳态电路的例子。两个 CMOS inverter 交叉耦合：

```text
Q  -> inverter -> QB
QB -> inverter -> Q
```

真实电路直觉很明确：

```text
稳定态 A: Q  ≈ 0,   QB ≈ 1.8
稳定态 B: Q  ≈ 1.8, QB ≈ 0
亚稳态 : Q  ≈ QB ≈ 0.9
```

#### 对称版本：只看到亚稳态

对称版本的泄放电阻是：

```text
RQ  q  0 1gig
RQB qb 0 1gig
```

用 homotopy multi 跑：

```text
component/dc/test/output/stress_07_cmos_latch_symmetric_homotopy_multi_output.txt
```

结果只记录到中间对称点：

```text
solutions: 1
V(Q)  = 0.8999987775
V(QB) = 0.8999987775
```

这不是电路没有稳定态，而是当前 homotopy 从对称起点出发，路径被锁在对称子空间：

```text
Q = QB
```

对这个电路来说，对称性本身就是一个强约束。普通 NR 从全零冷启动也会收敛到中间点，因为 Newton 只求代数方程 `F(x)=0`，不判断这个点在 transient 意义下是否稳定。

从电路上讲，这个电路从全0初值开始的收敛轨迹是这样的：两个inverter都有同样的变化趋势（因为初始给的是对称的），随着迭代上去，两个inverter的nmos越来越来强，PMOS越来越弱，导致不断地趋向最后的解——两个inverter的上下两管均达到电路平衡，电路维持在Q和QB均为inverter的Vm。

这里multi solver并没有体现出homotopy的优势，个人认为是电路对称性实在太好了。接下来加一点点不对称进去。

#### 07b/07c：用极弱泄放打破对称

07b 把泄放改成：

```text
RQ  q  0 1gig
RQB qb 0 1tera
```

小步长 homotopy multi 记录到稳定分支：

```text
component/dc/test/output/stress_07b_cmos_latch_asymmetric_leak_homotopy_multi_output.txt

V(Q)  ≈ 0
V(QB) ≈ 1.8
```

这很符合直觉，RQ相对小，Q更容易被拉到0.

07c 是镜像版本：

```text
RQ  q  0 1tera
RQB qb 0 1gig
```

对应输出：

```text
component/dc/test/output/stress_07c_cmos_latch_asymmetric_leak_mirror_homotopy_multi_output.txt

V(Q)  ≈ 1.8
V(QB) ≈ 0
```

这个实验说明：对极致正反馈电路来说，多稳态求解不是“把一个算法调稳”这么简单。解集可能有对称分支和两个非对称稳定分支。对称 homotopy 只会沿对称分支走；弱不对称相当于把路径推向其中一个稳定分支。

普通 NR 跑 07b/07c 时也很有意思。两者的迭代轨迹基本互为镜像，但最后还是回到中间亚稳点：

```text
07b:
iter1  Q=0.0007137   QB=0.3982255
iter2  Q=0.6691915   QB=0.8679705
iter3  Q=0.8999256   QB=0.8999888

07c:
iter1  Q=0.3982255   QB=0.0007137
iter2  Q=0.8679705   QB=0.6691915
iter3  Q=0.8999888   QB=0.8999256
```

也就是说，弱泄放足够改变 homotopy 的分支选择，但默认 NR 的局部线性化仍然会被中间根吸回去。homotopy受微小扰动的影响更大。

#### 启发

这个 case 是数字多稳态的核心图景：

```text
强正反馈 -> 多个平衡点
完全对称 -> 容易停在亚稳分支
微小不对称 -> 决定落到哪一个稳定分支
```

所以 latch/SRAM 这类电路不能只看一次 DC OP。这也就是说，这种对称型极强的多稳态电路对于dc求解难度很大。

---

### 8. SFU Schmitt 1: BJT Schmitt trigger 的三根

网表：

```text
component/dc/test/netlists/sfu_schmitt1_bjt.sp
```

SFU 原网页的电路图如下，原图来自 [SFU Homotopy Algorithms for Solving Equations Emanating from Electronic Circuits](https://www.sfu.ca/~ljilja/cnl/projects/Homotopy/)。

![SFU Schmitt Trigger circuit no. 1](assets/sfu_schmitt1_circuit.jpg)

这个电路是一个典型 BJT Schmitt trigger。`B1` 是输入，`C1` 通过 `R3` 反馈到 `B2`，两个 BJT 共用 emitter 电阻 `Re`。所以它不是一个普通单调反相器，而是带再生反馈的双状态电路。

#### 1. 电路工作图像

先看电路工作原理：

```text
Q1 导通 -> C1 被拉低 -> B2 被拉低 -> Q2 更关
Q1关断 -> Q2 导通 -> C2 被拉低，同时公共 emitter 电位改变 -> Q1 更难开启
```

这个反馈会制造 hysteresis。输入上扫和下扫时，电路沿的不是同一条稳定分支，因此切换阈值也不是同一个数。

手算求解VT+和VT-大致有：

```text
V_T ≈ V_E + V_BE,on
```

但关键在于 `V_E` 不是常数。哪一只管子导通、公共 emitter 电流多大，会改变 `Re` 上的压降，所以：

```text
V_T- 来自 Q1-on branch 接近失稳时的 emitter 电位；
V_T+ 来自 Q2-on branch 接近失稳时的 emitter 电位。
```

这就是为什么 Schmitt 有两个阈值。两个管子各自导通时VE不一样。

#### 2. 固定 VIN=1.5V 的 homotopy 多解

SFU 这个例子固定：

```text
VIN B1 0 1.5
VCC VCC 0 10
```

多解 homotopy 输出：

```text
component/dc/test/output/sfu_schmitt1_bjt_multi_output.txt
```

结果是：

```text
solutions: 3
```

三个解可以这样对应：

```text
solution #1:
Q1 强导通，Q2 关断/很弱
E  ≈ 0.6725
C1 ≈ B2 ≈ 0.7103
C2 ≈ 10

solution #2:
中间亚稳态
B1 ≈ 1.5, B2 ≈ 1.49
E  ≈ 0.6918

solution #3:
Q2 强导通，Q1 关断/很弱
E  ≈ 0.9646
C2 较低，B2 较高
```

这三个解和电路图像能对上：

```text
两个稳定态：Q1 接管 / Q2 接管
一个亚稳态：两个管子处在再生切换的分水岭附近
```

普通 NR 或普通 DC sweep 往往只会显示某一条稳定分支；多解 homotopy 在t=1后仍然会沿着解曲线继续往前找，所以它会把中间亚稳根也列出来。

#### 3. 用多解扫描粗估 VT- 和 VT+

根据 hysteresis 图像，很容易让人产生一个想法：Vin < VT-或 > VT+时，按照曲线应该只有一个解；而在hysteresis的中间，应该和前面Vin=1.5那样有三个解。所以如果做dc sweep，可以通过这个解的个数变化来判断VT+和VT-的区间。我于是做了一个粗略的 `VIN` 扫描。这里不是继承初值的 DC sweep，而是每次求解从0开始。

输出文件：

```text
component/dc/test/output/sfu_schmitt1_bjt_vin_multisolution_sweep_output.txt
```

这次是这样：1-2.5V扫描，1.2-1.3step0.02；1.9-2.1step0.02,别的地方step0.1（预先做了次粗扫描，大概知道了区间）
```text
1.00 -> 2.50 V
1.20 -> 1.30 V 附近用 0.02V step
1.90 -> 2.10 V 附近用 0.02V step
其余地方约 0.10V step
```

输出文件里把每个 `VIN` 下找到的所有解都列出来了。摘要是：

```text
VIN=1.00 ~ 1.26: 1 root
VIN=1.28 ~ 2.00: 3 roots
VIN=2.02 ~ 2.50: 1 root
```

因此从“固定 VIN 时解个数”的角度，可以得到一个 rough estimate：

```text
V_T- 落在 1.26V 和 1.28V 之间
V_T+ 落在 2.00V 和 2.02V 之间
```

看上去这是个不错的结果。

### 9. SFU Schmitt 2: 输入节点也被 BJT 状态拖动

网表：

```text
component/dc/test/netlists/sfu_schmitt2_bjt.sp
```

这个电路同样来自 SFU 参考，但它和 Schmitt1 有一个很有意思的区别：这里没有外部 `VIN` 电压源。`B1` 看起来像输入节点，但它其实是一个分压节点：

```text
R2  B1  VCC  5k
R3  B1  0    1250
Q1  C1  B1   E QSFU
```

如果 Q1 base 不吃电流，那么 `B1` 会被电阻分压固定在：

```text
B1 = 10V * 1.25k / (5k + 1.25k) = 2V
```

但 BJT 的 base 不是 MOS gate。（这也是我讨厌三极管，但又觉得他很好玩的地方）base 本身有电流，所以 `B1` 不会被理想地钉死在 2V，而是会被 Q1 的导通状态反过来加载。这个现象从多解 homotopy 的输出里直接能看出来：

```text
component/dc/test/output/sfu_schmitt2_bjt_multi_output.txt
```

结果是 3 个 DC 解，完整输出如下：

```text
solution #1:
E  ≈ 0.6682
C1 ≈ 0.7399
B2 ≈ 0.7325
B1 ≈ 1.4905
C2 ≈ 10

solution #2:
E  ≈ 1.1384
C1 ≈ 2.6265
B2 ≈ 1.9583
B1 ≈ 1.9510
C2 ≈ 3.5784

solution #3:
E  ≈ 1.1761
C1 ≈ 5.4926
B2 ≈ 2.0053
B1 ≈ 1.9732
C2 ≈ 1.2688
```

这说明这个所谓“输入节点”本身也参与了非线性求解。

#### 1. 三个解怎么读

第一个解：

```text
E  ≈ 0.6682
B1 ≈ 1.4905
B2 ≈ 0.7325
C1 ≈ 0.7399
C2 ≈ 10
```

这里 `B1` 明显低于理想分压 2V，说明 Q1 base 电流把 `B1` 拉低了。同时：

```text
B1 - E ≈ 0.822V
```

所以 Q1 明显导通。Q1 导通后 `C1` 被拉低，`C1` 又通过 `R1` 把 `B2` 拉低，于是 Q2 关断，`C2` 接近 10V。这个解可以理解成：

```text
solution #1: Q1-dominant，Q2 weak/off
```

第二个解：

```text
E  ≈ 1.1384
B1 ≈ 1.9510
B2 ≈ 1.9583
C1 ≈ 2.6265
C2 ≈ 3.5784
```

这里 `B1` 和 `B2` 都在 1.95V 附近，两个 B-E junction 都处在比较敏感的位置。它不像一个清楚的单边稳定态，更像两个 transistor 争夺接管权的分水岭，这也对应了中间过渡态的解：

```text
solution #2: transition / unstable equilibrium
```

第三个解：

```text
E  ≈ 1.1761
B1 ≈ 1.9732
B2 ≈ 2.0053
C1 ≈ 5.4926
C2 ≈ 1.2688
```

这里 `C2` 已经被 Q2 明显拉低，说明电路越过了中间解，进入 Q2-dominant 一侧。不过这个状态没有 Schmitt1 里那么“经典”：因为 `R2/R3` 分压本来就把 `B1` 推得比较高，所以 Q1 不一定是完全关断的干净状态，只是相对更弱。从分压的VB1更高也能看出，这个时候IB1已经比较小了。更准确的说法是：

```text
solution #3: Q2-dominant stable branch，Q1 weaker but not completely irrelevant
```

#### 2. 和 MOS 图像的区别

这个例子最有意思的地方不是“又有 3 个解”，而是这 3 个解里 `B1` 本身都不一样。对 MOS 电路来说，如果把同样的位置换成 gate，DC gate 电流近似为 0，那么分压节点基本就会停在 2V 附近；状态主要由后面的受控电流决定，输入节点本身不会这么明显地跟着工作点漂。

BJT 不一样。base 是控制端，但也是电流通道的一部分。于是这里的 DC 解不是：

```text
固定输入电压 -> 两个 transistor 竞争
```

而更像是：

```text
分压网络 + base 电流 + emitter feedback + collector feedback
一起决定 B1、B2、E、C1、C2
```

这也解释了为什么 `solution #2` 和 `solution #3` 数值上比较接近分压结果VB=2。它们不是理想数字门里的两个干净逻辑态，而是同一个强反馈模拟电路里的两个相邻平衡点：一个是中间分水岭，另一个已经越过分水岭、落到 Q2-dominant 的稳定分支。

### 10. CMOS Schmitt 1: inverter 输出节点上的 MOS feedback

![CMOS Schmitt Trigger with feedback around the first inverter](assets/cmos_schmitt_trigger_1.jpg)

网表：

```text
component/dc/test/netlists/cmos_schmitt_mos_feedback.sp
```

这个 CMOS Schmitt 的工作图像很简单：第一级 inverter 产生内部节点 `X`，第二级 inverter 产生 `OUT`，然后 `OUT` 反过来控制一组 MOS feedback 管去拉 `X`。

```text
IN -> inverter -> X -> inverter -> OUT
```

所以 feedback 不是直接改最终输出，而是改第一级 inverter 的等效翻转条件：

```text
OUT high -> NMOS feedback 拉低 X -> 继续让 OUT high
OUT low  -> PMOS feedback 拉高 X -> 继续让 OUT low
```

这就是 Schmitt 的 hysteresis 来源：当前输出状态会改变下一次输入翻转所需的条件。

多解 homotopy 输出：

```text
component/dc/test/output/cmos_schmitt_mos_feedback_homotopy_multi_output.txt
```

结果是 3 个 DC 解：

```text
solution #1:
X   ≈ 1.776
OUT ≈ 0

solution #2:
X   ≈ 0.900
OUT ≈ 0.900

solution #3:
X   ≈ 0.0235
OUT ≈ 1.800
```

这个 output 很好读：

```text
solution #1: X high, OUT low
solution #2: X 和 OUT 都在中间，亚稳态
solution #3: X low, OUT high
```

这个 case 对我们来说主要是一个 CMOS Schmitt 测试：多解 homotopy 能把两个稳定逻辑态和中间亚稳态都找出来。

---

### 11. CMOS Schmitt 2: cascode inverter + midpoint feedback

![CMOS Schmitt Trigger (2)](assets/cmos_schmitt_trigger_2.jpg)

网表：

```text
component/dc/test/netlists/cmos_schmitt_cascode_feedback.sp
```

这个版本也是 CMOS Schmitt，只是 feedback 位置不同。它不是两个 inverter 串起来再反馈，而是把 MOS feedback 放到 stacked/cascode inverter 的内部节点上。

```text
VDD -> PMID -> OUT -> NMID -> GND
```

输入控制主 pull-up/pull-down，输出再通过额外 MOS 改变 `PMID/NMID` 这些内部节点。它的直觉和第 10 节一样：输出状态会改变下一次翻转条件，只是这里被改变的是 cascode midpoint。

多解 homotopy 输出：

```text
component/dc/test/output/cmos_schmitt_cascode_feedback_homotopy_multi_output.txt
```

结果：

```text
solution #1:
OUT  ≈ 0
PMID ≈ 0.788
NMID ≈ 0

solution #2:
OUT  ≈ 0.900
PMID ≈ 1.573
NMID ≈ 0.227

solution #3:
OUT  ≈ 1.800
PMID ≈ 1.800
NMID ≈ 1.012
```

这个 output 也能直接对应三根：

```text
solution #1: OUT low
solution #2: OUT 在中间，亚稳态
solution #3: OUT high
```

所以这两个 CMOS Schmitt 的重点不是研究具体拓扑细节，而是作为 CMOS 强反馈电路的测试样例：在 `VIN≈VDD/2` 附近，solver 应该能看到两个稳定态和一个中间亚稳态。

---

### 12. SFU Chua: 多解路径追踪还没真正解决

网表：

```text
component/dc/test/netlists/sfu_chua_bjt.sp
```
我没看懂这个电路的工作原理，就只是一个测试例子来说明。虽然这个测试失败了。

Chua 电路也是 SFU homotopy 参考里的例子，但它和 Schmitt/latch 不在一个难度层级。Schmitt 和 latch 的图像主要是强正反馈带来的三根；Chua 是更高维的非线性网络，解曲线可能绕得很长，也可能需要更接近 SFU 的 ODE/path integration 才能扫完整，目前实现的pseudo NR correction精确度不够。

当前多解 homotopy 输出：

```text
component/dc/test/output/sfu_chua_bjt_multi_output.txt
```

结果是：

```text
completed: yes
solutions: 1
message: homotopy 多解追踪达到最大 arclength 步数
```

当前记录到的一个解是：

```text
V(N1)  = 1.771841522
V(N2)  = -8.228158478
V(N11) = 0.8933802174
V(N3)  = -1.106619783
V(N13) = 12
V(N14) = 12
```

这不能解释为“Chua 只有一个 DC 解”。更准确地说：

```text
当前 modified FP homotopy + pseudo-arclength 策略，只在这条路径上记录到一个 t=1 crossing。
```

后面和 SFU MATLAB 代码做了对照，主要看到两个问题。

第一，homotopy 里的 `A` 不一样。我们现在用的是 Yamamura/Inoue 那篇 modified FP homotopy 里的结构：

```text
除了独立电压源对应的支路电流未知量之外，其余对角为 +1；
独立电压源支路电流对应的对角为 -1。
```

SFU MATLAB 代码里则更像：

```text
H = (1 - lambda) * 1e-3 * I * (X - a) + lambda * F(X)
```

也就是一个缩放过的单位矩阵辅助项。我们试过临时把 `A` 改成 MATLAB 里的这个形式，但还是不行：路径推进太慢，基本没有真正扫完整。

第二，更关键的问题应该是我们自己的 corrector/path tracing 还不够。Schmitt/latch 这种三根结构，当前 pseudo-arclength corrector 已经够用；但 Chua 的路径更长、更绕，可能需要 SFU 那种 ODE/path integration、event 检测、endgame/Hermite 插值一类的东西。这个之后等复习了数值微分方程，再回来实现会比较合适。


## 这组实验形成的主线

### 1. Newton 的矩阵就是小信号电路

每一次 Newton 迭代都在做：

```text
用当前 x_old 给 diode/MOS 线性化；
生成 gm/gds/gmb/gd/Ieq；
stamp 到 MNA；
解这个局部小信号电路得到 x_new。
```

所以收敛性可以直接从小信号电路看：

```text
二极管初始切线太缓 -> 一步飞远
MOS ro 很大、高阻节点弱锚定 -> 解容易在两边振荡
电流源先要求电流 -> MOS 通路还没建立
正反馈/多稳态 -> 初值决定解分支
```

### 2. Ieq 是偏置，Jacobian 才决定 LU 的骨架

我们后来形成了一个很重要的判断：

```text
小信号电导/受控源进入 A 矩阵；
Ieq 进入 RHS，是偏置项。
```

所以对 LU 分解、矩阵病态、pivot 来说，更关键的是：

```text
gd, gm, gds, gmb, gmin, 电阻电导
```

也就是当前小信号网络的连通性和条件数。

### 3. damping 和 homotopy 都是循迹

damped NR 和 homotopy 有异曲同工：

```text
damped NR:
    在原方程上限制每一步走多远。

homotopy:
    改变方程本身，从容易问题连续走到真实问题。
```

它们都承认：

```text
局部线性化只在局部可信。
```

不过从工程使用上看，damped NR 还有一个很大的优点：

```text
它基本不改变问题本身，
也不太依赖 continuation 参数。
```

source stepping 和 gmin stepping 都需要选择路径参数：

```text
sourceStepInitial / sourceStepGrowth / sourceStepGrowthIterationLimit
junctionGminInitial / junctionGminReduction / junctionGminTarget
```

这些参数会明显影响走多少个中间问题、会不会太保守、会不会一步跨太大。而 damped NR 主要还是在原始 `lambda=1` 电路上做 Newton，只是用 Armijo line search 控制步长。只要 residual merit 合理，它的收敛过程通常不太依赖某个电路特定的 continuation schedule。

所以这组实验里的一个实际结论是：

```text
damped NR 是最稳的默认 fallback；
source/gmin 更像可调的路径工具；
semantic weak ties 则是把电路知识写进路径。
```

### 4. iteration count 是路径复杂度，不是完整 runtime

这组实验里我们主要用 iteration count 做一阶比较。它有意义，因为一次 Newton iteration 代表一次重新线性化：

```text
device stamp -> Jacobian/MNA -> linear solve -> new operating point
```

所以 iteration count 能反映：

```text
算法路径绕不绕；
有没有频繁跨越错误工作区；
source/gmin/homotopy 的 continuation 是否太保守。
```

但它不是严格 runtime。尤其 damped NR 和 source stepping 里面，Armijo line search 会额外做 residual evaluation。现在 dense LU 下，residual evaluation 比一次线性求解便宜很多；以后换成 sparse solver 后，这个差距可能缩小。

因此后续如果要认真做性能比较，最好把统计拆开：

```text
Newton linear solves
residual evaluations
Armijo backtracks
accepted source/gmin steps
rejected source/gmin steps
```

现在的结论可以先这样读：

```text
iteration count 是非线性路径复杂度指标；
不是最终 runtime 指标。
```

### 5. gmin 是粗语义，weak ties 是细语义

gmin stepping 的电路意义是：

```text
给所有 junction/high-Z 路径加临时小信号电导。
```

它很通用，但语义粗。

后来把 `junctionGminReduction` 调到 `0.005` 后，gmin stepping 明显不再那么保守：

```text
stress03: 19 iterations
stress05: 20 iterations
stress05b: 20 iterations
```

但它仍然比带电路语义的 weak ties 更“钝”。gmin 只知道往 junction/high-Z 路径加电导，不知道 `TAIL` 应该靠近 `TAILG`，也不知道 `PCAS` 这类 cascode/load 节点应该靠近 `VDD`。

05c 让我们看到另一种路线：

```text
按结构识别，把应该相近的节点弱连接；
先求 relaxed circuit；
再回到原电路 polish。
```

这比直接给初值更可靠，因为辅助电路自己也要满足电路方程。

本次lab下来形成了初步方案：cascode里连大电阻在mid和tail source上；current mirror连大电阻在mirror管的gate和drain上，然后解，解出来的作为初值再带入没有被污染的电路。

## P.S.

我个人其实不太理解homotopy这个办法，电路上在做什么，主要还是那个hemotopy引入的A，说实话我不太能把和电路语义对应上，还有就是在找解的时候，很多时候t增大到>1然后又回来。不过从跑的几个实验例子来看，感觉也有点像电路演化，因为中间过渡态一般都是在中间出现，但我不明白为什么会有这个效果。这也是为什么整个analysis前半部分好像更侧重于对NR演化过程的说明，而后半部分更像是在解释solver的输出结果，而并没有对求解过程有太多的说明。
