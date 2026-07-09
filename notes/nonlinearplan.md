# 非线性求解器计划（Nonlinear Plan）

目标
- 在现有 MNA/线性求解器基础上实现一个基于牛顿法的非线性求解器（Newton-Raphson），以支持二极管与 MOS Level‑1 器件的 DC/静态工作点分析。

设计原则（高层）
- 设备（device）负责：给出在当前节点电压下的线性化参数（小信号导纳、等效电流、结电流等），以及是否需要创建内部 MNA 节点（若存在寄生电阻/额外节点）。
- 求解器（solver）负责：收集所有器件的线性化输出，组装雅可比矩阵（G）和右端向量（I），求解线性系统得到电压修正，执行牛顿迭代与收敛检查。
- 保持与 ngspice Level‑1 在公式层面的一致性（Shockley、Shichman‑Hodges、体效应、λ 项与结二极管近似），同时增加数值保护（gmin、exp 限幅、sqrt 下界）。

关键接口（建议）
- Device API（已在 `component/device` 中实现原型）：
  - `DiodeLinearization linearizeDiode(vp, vm, params, T)` -> 返回 `vd,id,gd,ieq`。
  - `Mos1Linearization linearizeMos1(vd,vg,vs,vb, params, T)` -> 返回 `id,gm,gds,gmb,gbs,gbd,ibs,ibd,ieq`。
  - 附加：设备可返回一个标志与额外节点名/索引列表，指示是否需要创建内部节点（当 Rseries != 0 或需分离内部节点时）。

求解流程（概览）
1. 初始化节点电压估计（例如：所有电压 = 0 或从上一工况热启动）。
2. 循环（牛顿迭代）直到收敛或超出步数限制：
   - 对每个非线性器件调用 `linearize*`，收集小信号量（导纳/跨导等）和等效电流。
   - 将导纳（gds/gm/gmb/gd/结导纳等）按 MNA 规则 stamp 到全局导纳矩阵；把等效电流累加到 RHS。
   - 求解线性系统 G·ΔV = RHS（利用已有线性求解器）得到 ΔV。
   - 更新节点电压 V += ΔV；检查 |ΔV| 与器件电流残差收敛标准。
   - 若需要，调整步长或使用 damping（减步）以改善收敛。
3. 收敛后，输出最终节点电压与器件工作点信息。

雅可比/Stamp 规则要点
- 二极管：stamp 为一条两端导纳 `gd` 并在 RHS 加上等效电流 `ieq`（保持 i = gd·v + ieq）。
- MOS（四端设备）：常见做法是把 gm、gmb 作为控制跨导（stamp 到 G matrix 的相应非对角处），gds 加到漏-源对角与交叉处；ieq 作为等效电流源。详细 stamping 请参考 `component/dc/linear/mna` 现有线性 stamp 的实现风格。
- 内部节点：当模型参数（如 source/drain series resistance）要求内部节点时，device 应返回节点创建请求；solver 负责分配节点索引并在后续 stamp 中包含这些节点。

数值健壮性
- 指数项限制：在指数计算前对 arg 限幅（例如 ±40）。
- 导纳地板：在所有导纳上添加 `gmin`，防止矩阵奇异。
- sqrt/除零保护：对 phi、length、vd 等做下界限制并避免除零分支。
- 收敛策略：若牛顿发散，采用步长缩减（damping）或切换到弧长法/线搜索。

测试与验证
- 单元测试：对 `linearizeDiode` 与 `linearizeMos1` 做数值微分验证（用小扰动检查 gm/gds 与差分近似的吻合）。
- 回归测试：用一组 netlist（包含 PN 二极管、MOS、含寄生电阻等）对比 ngspice Level‑1 结果（Id, Vth, node voltages）确认一致性。
- 敏感性测试：扫 Vgs/Vds/Vbs 并检查在线性/饱和区过渡处的连续性与雅可比合理性。

分阶段实现建议（里程碑）
1. 基础 companion‑model：实现 `linearize*`，并在 solver 中完成 stamp→牛顿→收敛流程（不创建内部节点）。
2. 单元测试与数值微分验证。 
3. 可选：增加内部节点支持与寄生电阻的 stamp（device 返回节点需求）。
4. 集成更多器件（BJT、MOS 更高阶模型）与更完善的收敛策略。

下一步（你可选）
- 我可以把上述计划拆成更细的实现任务并写入 TODO（包括文件/函数级的任务）。
- 现在开始把 `component/device` 的线性化结果集成到 `component/dc/nonlinear` 求解器中。

参考代码位置
- 二极管：component/device/diode_model.*
- MOS1：component/device/mos1_model.*
- 线性 MNA：component/dc/linear/


---
更新时间：2026-07-09
作者：整理自本次会话（含 ngspice Level‑1 参考实现对照）
