这是一个简陋的spice demo，仅供学习用，未来会不断往上加功能。目前只实现了一个很简单的dc求解。

parser 支持 R/I/V/C/L/G/E/F/H/D/M 元件和 .MODEL 行，MNA 矩阵以行单链表稀疏存储，求解时转 dense 后用 Gauss 行主元 LU 分解。

非线性部分用 Newton-Raphson 迭代，二极管和 MOSFET Level 1 经 companion model 线性化后叠加到线性 MNA。初值全零冷启动，带简单电压步长阻尼，收敛看每步更新量是否落入组合容差。

目前功能：仅 DC、每轮重建整个 A/b、dense LU、无 BJT、无 AC/TRAN。

计划：
1. 学习并初步实现瞬态分析（TRAN）。
2. 学习不动点同伦（homotopy）、arclength 等方法，改善 DC 收敛性，集中攻关初值问题。
3. 扩展 DC 求解以适配更高级的 SPICE 模型（Level 2+）。
4. 从电路拓扑和语义角度探索 MNA 迭代降维，加速求解过程。（可以看一下idea里的东西，里面有一些奇怪的想法）
