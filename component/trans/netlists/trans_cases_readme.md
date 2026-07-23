# Transient / PTA stress netlists

这些网表从 `component/dc` 分出来，主要用来研究 transient、pseudo-transient analysis 和状态选择。

它们仍然可以暂时用现有 DC solver 跑一遍观察 operating point，但电路意义上更接近：

```text
初始条件
历史电荷
动态节点
正反馈状态演化
振荡
```

## 文件说明

8. `stress_08_cmos_latch_weak_bias.sp`
   在对称 latch 上加很弱偏置。适合观察微小不对称如何被正反馈放大，并最终选到某个稳定态。

9. `stress_09_sram_6t_hold.sp`
   6T SRAM hold 状态。DC 能看到保持点，但读写、翻转、保持裕量更适合 transient/PTA。

10. `stress_10_floating_dynamic_node_bad.sp`
    电容隔直后的 floating dynamic node。DC 下电容开路，所以节点没有定义良好的 operating point；transient 中应由电容初值/历史项决定。

11. `stress_11_cmos_ring_oscillator_dc.sp`
    三级 CMOS ring oscillator。DC 只会寻找亚稳 operating point；真实行为需要 transient 才能看到振荡。

12. `stress_12_floating_mos_gate_bad.sp`
    MOS gate / dynamic input floating。DC 下电容开路且理想 MOS gate 无 DC 电流；transient 中 gate 电荷和初始条件才有意义。
