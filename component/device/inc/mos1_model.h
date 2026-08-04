#ifndef LSPICE_MOS1_MODEL_H
#define LSPICE_MOS1_MODEL_H

#include "diode_model.h"

#include <array>

namespace device {

// MOS1 .MODEL 参数。
// 这里保留的是当前 DC operating point 需要的 Level-1 参数子集。
// parser 会先用 .MODEL 填这些默认值，再用 instance 的 W/L/M 等参数覆盖。
struct Mos1ModelParams {
    int type = 1;             // 1 = NMOS, -1 = PMOS
    double kp = 2e-5;         // transconductance parameter
    double vto = 0.0;         // threshold voltage
    double lambda = 0.0;      // channel-length modulation
    double gamma = 0.0;       // body effect coefficient
    double phi = 0.6;         // surface potential
    double gmin = 1e-12;      // numerical conductance floor
    double sourceSatCur = 1e-14; // source-bulk junction saturation current
    double drainSatCur = 1e-14;  // drain-bulk junction saturation current
    double n = 1.0;              // junction emission/ideality factor (default 1)
    double width = 1.0;
    double length = 1.0;
    double sourceJunctionCap = 0.0;  // total source-bulk zero-bias cap, CBS or CJ*AS
    double drainJunctionCap = 0.0;   // total drain-bulk zero-bias cap, CBD or CJ*AD
    double sourceSidewallCap = 0.0;  // CJSW*PS
    double drainSidewallCap = 0.0;   // CJSW*PD
    double bulkJunctionCapDensity = 0.0; // CJ per area
    double sidewallJunctionCapDensity = 0.0; // CJSW per perimeter
    double bulkJunctionPot = 0.8;    // PB/VJ
    double bulkJunctionBotGradingCoeff = 0.5; // MJ
    double bulkJunctionSideGradingCoeff = 0.5; // MJSW
    double depletionCapCoeff = 0.5;  // FC
    double gateSourceOverlapCapFactor = 0.0; // CGSO per width
    double gateDrainOverlapCapFactor = 0.0;  // CGDO per width
    double gateBulkOverlapCapFactor = 0.0;   // CGBO per effective length
    double oxideCapFactor = 0.0;     // COX per area
    double oxideThickness = 0.0;     // TOX; used to derive COX when COX absent
    double drainResistance = 0.0;    // RD
    double sourceResistance = 0.0;   // RS
    double sheetResistance = 0.0;    // RSH
    double drainSquares = 0.0;       // instance NRD
    double sourceSquares = 0.0;      // instance NRS
};

// 当前工作点下的 MOS1 companion model 数据。
//
// 命名尽量贴近 ngspice MOS1：
//   gm/gds/gmb: channel 小信号导数
//   gbs/gbd: bulk-source / bulk-drain PN 结小信号电导
//   ceqbs/ceqbd: bulk PN 结等效电流源
//   cdreq: channel 等效电流源
//
// nonlinear_mna.cpp 会把这些量拆成多个等效线性元件逐个 stamp。
struct Mos1Linearization {
    double vd = 0.0;
    double vg = 0.0;
    double vs = 0.0;
    double vb = 0.0;
    int mode = 1;      // 1 = normal, -1 = inverse, matching ngspice MOS1mode
    double vds = 0.0;  // type-normalized drain-source voltage
    double vgs = 0.0;  // type-normalized gate-source voltage
    double vbs = 0.0;  // type-normalized bulk-source voltage
    double vbd = 0.0;  // type-normalized bulk-drain voltage
    double vgd = 0.0;  // type-normalized gate-drain voltage
    double von = 0.0;
    double vdsat = 0.0;
    double id = 0.0;   // signed channel drain current, drain to source
    double cd = 0.0;   // ngspice name: signed total drain current, not capacitance
    double cdrain = 0.0; // ngspice name: positive channel current in the active mode
    double gm = 0.0;
    double gds = 0.0;
    double gmb = 0.0;
    double gbs = 0.0;
    double gbd = 0.0;
    double ibs = 0.0;  // bulk-source junction current cbs
    double ibd = 0.0;  // bulk-drain junction current cbd
    double ceqbs = 0.0; // ngspice name: bulk-source equivalent current source
    double ceqbd = 0.0; // ngspice name: bulk-drain equivalent current source
    double cdreq = 0.0; // ngspice name: channel equivalent drain current source
    double ieq = 0.0;   // clearer alias for cdreq, kept for companion stamp users
};

struct Mos1Charge {
    // Terminal order: drain, gate, source, bulk. 当前只包含两个 bulk PN
    // 结的真实电荷；Meyer gate capacitance 不是全局 Q(x)，单独走
    // Mos1MeyerCapacitances 接口。
    std::array<double, 4> terminalCharge{{0.0, 0.0, 0.0, 0.0}};
    double chargeJacobian[4][4] = {{0.0, 0.0, 0.0, 0.0},
                                   {0.0, 0.0, 0.0, 0.0},
                                   {0.0, 0.0, 0.0, 0.0},
                                   {0.0, 0.0, 0.0, 0.0}};
};

// ngspice DEVqmeyer 的直接输出：本轮半个非恒定电容，不是 Q/V。暂态层会
// 加上上一 accepted step 的半值和 overlap 电容，形成真正 stamp 的 C。
struct Mos1MeyerCapacitances {
    double cgs = 0.0;
    double cgd = 0.0;
    double cgb = 0.0;
};

// MOS1load 在 device 状态中保存的 Meyer 暂态量。q* 是沿已接受时间步
// 递推出的累计电荷，不是 C(V)*V；cq* 由积分器写入，供 TR 的历史项使用。
struct Mos1MeyerTransientState {
    double vgs = 0.0;
    double vgd = 0.0;
    double vgb = 0.0;
    double capgsHalf = 0.0;
    double capgdHalf = 0.0;
    double capgbHalf = 0.0;
    double qgs = 0.0;
    double qgd = 0.0;
    double qgb = 0.0;
    double cqgs = 0.0;
    double cqgd = 0.0;
    double cqgb = 0.0;
};

// 本轮 device load 的结果：组合后的 C 用来 stamp，state 则含
// Q_{n+1}=Q_n+C_{n+1/2}(V_{n+1}-V_n)。
struct Mos1MeyerTransientStep {
    Mos1MeyerTransientState state;
    double capgs = 0.0;
    double capgd = 0.0;
    double capgb = 0.0;
};

// 在给定四端电压和温度下计算 MOS1 DC 线性化结果。
// 传入的是外部节点电压 vd/vg/vs/vb，函数内部会根据 NMOS/PMOS 和
// normal/reverse mode 做 ngspice MOS1 风格的归一化。
Mos1Linearization linearizeMos1(double vd,
                                double vg,
                                double vs,
                                double vb,
                                const Mos1ModelParams& model,
                                double temperature = 300.0);

// MOS1 的真实 PN 结端口电荷及其 Jacobian。栅的 Meyer 电容不在这里。
Mos1Charge evaluateMos1Charge(double vd,
                              double vg,
                              double vs,
                              double vb,
                              const Mos1ModelParams& model,
                              double temperature = 300.0);

Mos1MeyerCapacitances evaluateMos1MeyerCapacitances(
    double vd, double vg, double vs, double vb,
    const Mos1ModelParams& model, double temperature = 300.0);

Mos1MeyerTransientState initializeMos1MeyerTransientState(
    double vd, double vg, double vs, double vb,
    const Mos1ModelParams& model, double temperature = 300.0);
Mos1MeyerTransientStep evaluateMos1MeyerTransientStep(
    double vd, double vg, double vs, double vb,
    const Mos1ModelParams& model,
    const Mos1MeyerTransientState& previous,
    double temperature = 300.0);

double mos1DrainSeriesResistance(const Mos1ModelParams& model);
double mos1SourceSeriesResistance(const Mos1ModelParams& model);

} // namespace device

#endif // LSPICE_MOS1_MODEL_H
