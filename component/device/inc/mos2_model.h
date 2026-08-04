#ifndef LSPICE_MOS2_MODEL_H
#define LSPICE_MOS2_MODEL_H

#include <array>

namespace device {

// 独立的 ngspice MOS2 model/instance 参数。它不继承 MOS1，也不把
// LEVEL=2 降级为 LEVEL=1；parser 只在 .MODEL ... LEVEL=2/MOS2 时构造它。
struct Mos2ModelParams {
    int type = 1;
    double kp = 0.0;
    double vto = 0.0;
    double lambda = 0.0;
    double gamma = 0.0;
    double phi = 0.6;
    double gmin = 1e-12;
    double sourceSatCur = 1e-14;
    double drainSatCur = 1e-14;
    double n = 1.0;
    double width = 1.0;
    double length = 1.0;
    double sourceJunctionCap = 0.0;
    double drainJunctionCap = 0.0;
    double sourceSidewallCap = 0.0;
    double drainSidewallCap = 0.0;
    double bulkJunctionCapDensity = 0.0;
    double sidewallJunctionCapDensity = 0.0;
    double bulkJunctionPot = 0.8;
    double bulkJunctionBotGradingCoeff = 0.5;
    double bulkJunctionSideGradingCoeff = 0.5;
    double depletionCapCoeff = 0.5;
    double gateSourceOverlapCapFactor = 0.0;
    double gateDrainOverlapCapFactor = 0.0;
    double gateBulkOverlapCapFactor = 0.0;
    double oxideCapFactor = 0.0;
    double oxideThickness = 0.0;

    double drainResistance = 0.0;
    double sourceResistance = 0.0;
    double sheetResistance = 0.0;
    double drainSquares = 0.0;
    double sourceSquares = 0.0;
    double lateralDiffusion = 0.0;
    double surfaceMobility = 0.0;
    double substrateDoping = 0.0;
    double surfaceStateDensity = 0.0;
    double fastSurfaceStateDensity = 0.0;
    double narrowFactor = 0.0;
    double criticalFieldExponent = 0.0;
    double criticalField = 0.0;
    double maxDriftVelocity = 0.0;
    double junctionDepth = 0.0;
    double channelCharge = 0.0;
    bool transconductanceGiven = false;
};

struct Mos2Linearization {
    double vd = 0.0, vg = 0.0, vs = 0.0, vb = 0.0;
    int mode = 1;
    double vds = 0.0, vgs = 0.0, vbs = 0.0, vbd = 0.0, vgd = 0.0;
    double von = 0.0, vdsat = 0.0;
    double id = 0.0, cd = 0.0, cdrain = 0.0;
    double gm = 0.0, gds = 0.0, gmb = 0.0;
    double gbs = 0.0, gbd = 0.0;
    double ibs = 0.0, ibd = 0.0;
    double ceqbs = 0.0, ceqbd = 0.0, cdreq = 0.0, ieq = 0.0;
};

struct Mos2Charge {
    std::array<double, 4> terminalCharge{{0.0, 0.0, 0.0, 0.0}};
    double chargeJacobian[4][4] = {{0.0, 0.0, 0.0, 0.0},
                                   {0.0, 0.0, 0.0, 0.0},
                                   {0.0, 0.0, 0.0, 0.0},
                                   {0.0, 0.0, 0.0, 0.0}};
};

struct Mos2MeyerCapacitances {
    double cgs = 0.0;
    double cgd = 0.0;
    double cgb = 0.0;
};

struct Mos2MeyerTransientState {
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

struct Mos2MeyerTransientStep {
    Mos2MeyerTransientState state;
    double capgs = 0.0;
    double capgd = 0.0;
    double capgb = 0.0;
};

Mos2Linearization linearizeMos2(double vd, double vg, double vs, double vb,
                                const Mos2ModelParams& model,
                                double temperature = 300.0);
Mos2Charge evaluateMos2Charge(double vd, double vg, double vs, double vb,
                              const Mos2ModelParams& model,
                              double temperature = 300.0);
Mos2MeyerCapacitances evaluateMos2MeyerCapacitances(
    double vd, double vg, double vs, double vb,
    const Mos2ModelParams& model, double temperature = 300.0);
Mos2MeyerTransientState initializeMos2MeyerTransientState(
    double vd, double vg, double vs, double vb,
    const Mos2ModelParams& model, double temperature = 300.0);
Mos2MeyerTransientStep evaluateMos2MeyerTransientStep(
    double vd, double vg, double vs, double vb,
    const Mos2ModelParams& model,
    const Mos2MeyerTransientState& previous,
    double temperature = 300.0);
double mos2DrainSeriesResistance(const Mos2ModelParams& model);
double mos2SourceSeriesResistance(const Mos2ModelParams& model);

} // namespace device

#endif
