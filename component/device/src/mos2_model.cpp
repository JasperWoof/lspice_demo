#include "mos2_model.h"

#include <algorithm>
#include <cmath>

namespace device {
namespace {

constexpr double kBoltzmannOverQ = 8.617333262145e-5;
constexpr double kOxidePermittivity = 3.453133e-11;

struct JunctionValues { double current = 0.0; double conductance = 0.0; };
struct JunctionCharge { double charge = 0.0; double capacitance = 0.0; };

JunctionValues junctionValues(double voltage, double is, double gmin,
                              double vt) {
    JunctionValues result;
    if (voltage <= -3.0 * vt) {
        result.conductance = gmin;
        result.current = result.conductance * voltage - is;
        return result;
    }
    double exponent = std::exp(std::min(voltage / vt, 700.0));
    result.conductance = is * exponent / vt + gmin;
    result.current = is * (exponent - 1.0) + gmin * voltage;
    return result;
}

JunctionCharge junctionCharge(double voltage, double bottomCap,
                              double sideCap, double potential,
                              double bottomGrading, double sideGrading,
                              double fc) {
    JunctionCharge result;
    auto accumulate = [&](double cap, double grading) {
        if (cap == 0.0) return;
        if (voltage < fc * potential) {
            double arg = 1.0 - voltage / potential;
            double scale = std::pow(arg, -grading);
            result.charge += potential * cap * (1.0 - arg * scale) /
                             (1.0 - grading);
            result.capacitance += cap * scale;
        } else {
            double arg = 1.0 - fc;
            double scale = std::pow(arg, -grading);
            double f1 = potential * (1.0 - arg * scale) / (1.0 - grading);
            double f2 = std::pow(arg, 1.0 + grading);
            double f3 = 1.0 - fc * (1.0 + grading);
            result.charge += cap * (f1 +
                (f3 * (voltage - fc * potential) +
                 grading * (voltage * voltage - fc * fc * potential * potential) /
                     (2.0 * potential)) / f2);
            result.capacitance += cap * (f3 + grading * voltage / potential) / f2;
        }
    };
    accumulate(bottomCap, bottomGrading);
    accumulate(sideCap, sideGrading);
    return result;
}

double oxideCapacitance(const Mos2ModelParams& model) {
    if (model.oxideCapFactor > 0.0) return model.oxideCapFactor * model.width * model.length;
    if (model.oxideThickness > 0.0) return kOxidePermittivity / model.oxideThickness * model.width * model.length;
    return 0.0;
}

double betaForModel(const Mos2ModelParams& model) {
    double kp = model.kp;
    if (!model.transconductanceGiven && model.surfaceMobility > 0.0 &&
        model.oxideThickness > 0.0) {
        kp = model.surfaceMobility * 1e-4 * kOxidePermittivity /
             model.oxideThickness;
    }
    double length = std::max(model.length - 2.0 * model.lateralDiffusion, 1e-12);
    return kp * model.width / length;
}

// Exact ngspice DEVqmeyer half-capacitance function, kept local to MOS2.
Mos2MeyerCapacitances meyerHalf(double vgs, double vgd, double von,
                                double vdsat, double phi, double cox) {
    Mos2MeyerCapacitances c;
    constexpr double magicVds = 0.025;
    double vgst = vgs - von;
    vdsat = std::max(vdsat, magicVds);
    if (vgst <= -phi) {
        c.cgb = cox / 2.0;
    } else if (vgst <= -phi / 2.0) {
        c.cgb = -vgst * cox / (2.0 * phi);
    } else if (vgst <= 0.0) {
        c.cgb = -vgst * cox / (2.0 * phi);
        c.cgs = vgst * cox / (1.5 * phi) + cox / 3.0;
        double vds = vgs - vgd;
        if (vds < vdsat) {
            double d = 2.0 * vdsat - vds;
            double d1 = vdsat - vds;
            c.cgd = c.cgs * (1.0 - vdsat * vdsat / (d * d));
            c.cgs *= 1.0 - d1 * d1 / (d * d);
        }
    } else {
        double vds = vgs - vgd;
        if (vdsat <= vds) {
            c.cgs = cox / 3.0;
        } else {
            double d = 2.0 * vdsat - vds;
            double d1 = vdsat - vds;
            c.cgd = cox * (1.0 - vdsat * vdsat / (d * d)) / 3.0;
            c.cgs = cox * (1.0 - d1 * d1 / (d * d)) / 3.0;
        }
    }
    return c;
}

std::array<double, 4> junctionTerminalCharge(double vd, double vs, double vb,
                                              const Mos2ModelParams& model) {
    std::array<double, 4> q{{0.0, 0.0, 0.0, 0.0}};
    double type = model.type >= 0 ? 1.0 : -1.0;
    double vbs = type * (vb - vs);
    double vbd = type * (vb - vd);
    JunctionCharge bs = junctionCharge(vbs, model.sourceJunctionCap,
                                       model.sourceSidewallCap,
                                       model.bulkJunctionPot,
                                       model.bulkJunctionBotGradingCoeff,
                                       model.bulkJunctionSideGradingCoeff,
                                       model.depletionCapCoeff);
    JunctionCharge bd = junctionCharge(vbd, model.drainJunctionCap,
                                       model.drainSidewallCap,
                                       model.bulkJunctionPot,
                                       model.bulkJunctionBotGradingCoeff,
                                       model.bulkJunctionSideGradingCoeff,
                                       model.depletionCapCoeff);
    q[3] += type * (bs.charge + bd.charge);
    q[2] -= type * bs.charge;
    q[0] -= type * bd.charge;
    return q;
}

} // namespace

Mos2Linearization linearizeMos2(double vd, double vg, double vs, double vb,
                                const Mos2ModelParams& model,
                                double temperature) {
    Mos2Linearization lin;
    lin.vd = vd; lin.vg = vg; lin.vs = vs; lin.vb = vb;
    const double type = model.type >= 0 ? 1.0 : -1.0;
    const double vt = kBoltzmannOverQ * std::max(temperature, 1.0);
    const double junctionVt = vt * std::max(model.n, 1e-12);
    const double vds = type * (vd - vs);
    const double vgs = type * (vg - vs);
    const double vbs = type * (vb - vs);
    const double vbd = vbs - vds;
    const double vgd = vgs - vds;
    const int mode = vds >= 0.0 ? 1 : -1;
    const double vdsEffective = vds * mode;
    const double vbsEffective = mode > 0 ? vbs : vbd;
    const double vgsEffective = mode > 0 ? vgs : vgd;

    // This is the independent Level-2 entry point. The initial long-channel
    // branch deliberately lives here (not in MOS1); MOS2-specific mobility,
    // velocity-saturation and channel-shortening terms are added to it next.
    const double sqrtPhi = std::sqrt(std::max(model.phi, 1e-15));
    double bodyRoot = vbsEffective <= 0.0
        ? std::sqrt(std::max(model.phi - vbsEffective, 0.0))
        : std::max(0.0, sqrtPhi - vbsEffective / (2.0 * sqrtPhi));
    const double vbi = model.vto - type * model.gamma * sqrtPhi;
    const double von = type * vbi + model.gamma * bodyRoot;
    const double overdrive = vgsEffective - von;
    const double vdsat = std::max(overdrive, 0.0);
    const double bodyGain = bodyRoot > 0.0 ? model.gamma / (2.0 * bodyRoot) : 0.0;
    const double beta = betaForModel(model);
    double cdrain = 0.0, gm = 0.0, gds = 0.0, gmb = 0.0;
    if (overdrive > 0.0) {
        const double betap = beta * (1.0 + model.lambda * vdsEffective);
        if (overdrive <= vdsEffective) {
            cdrain = 0.5 * betap * overdrive * overdrive;
            gm = betap * overdrive;
            gds = 0.5 * beta * model.lambda * overdrive * overdrive;
        } else {
            cdrain = betap * vdsEffective * (overdrive - 0.5 * vdsEffective);
            gm = betap * vdsEffective;
            gds = betap * (overdrive - vdsEffective) +
                  beta * model.lambda * vdsEffective *
                      (overdrive - 0.5 * vdsEffective);
        }
        gmb = gm * bodyGain;
    }
    JunctionValues bs = junctionValues(vbs, model.sourceSatCur, model.gmin,
                                       junctionVt);
    JunctionValues bd = junctionValues(vbd, model.drainSatCur, model.gmin,
                                       junctionVt);
    const double cd = mode * cdrain - bd.current;
    lin.mode = mode; lin.vds = vds; lin.vgs = vgs; lin.vbs = vbs;
    lin.vbd = vbd; lin.vgd = vgd; lin.von = type * von;
    lin.vdsat = type * vdsat; lin.id = type * mode * cdrain;
    lin.cd = type * cd; lin.cdrain = cdrain; lin.gm = gm; lin.gds = gds;
    lin.gmb = gmb; lin.gbs = bs.conductance; lin.gbd = bd.conductance;
    lin.ibs = bs.current; lin.ibd = bd.current;
    lin.ceqbs = type * (bs.current - bs.conductance * vbs);
    lin.ceqbd = type * (bd.current - bd.conductance * vbd);
    lin.cdreq = mode > 0
        ? type * (cdrain - gds * vds - gm * vgs - gmb * vbs)
        : -type * (cdrain + gds * vds - gm * vgd - gmb * vbd);
    lin.ieq = lin.cdreq;
    return lin;
}

Mos2Charge evaluateMos2Charge(double vd, double vg, double vs, double vb,
                              const Mos2ModelParams& model, double temperature) {
    (void)temperature;
    Mos2Charge charge;
    charge.terminalCharge = junctionTerminalCharge(vd, vs, vb, model);
    const double terminals[4] = {vd, vg, vs, vb};
    for (int col = 0; col < 4; ++col) {
        double delta = 1e-6 * std::max(1.0, std::fabs(terminals[col]));
        double plus[4] = {vd, vg, vs, vb};
        double minus[4] = {vd, vg, vs, vb};
        plus[col] += delta; minus[col] -= delta;
        auto qp = junctionTerminalCharge(plus[0], plus[2], plus[3], model);
        auto qm = junctionTerminalCharge(minus[0], minus[2], minus[3], model);
        for (int row = 0; row < 4; ++row)
            charge.chargeJacobian[row][col] = (qp[row] - qm[row]) / (2.0 * delta);
    }
    return charge;
}

Mos2MeyerCapacitances evaluateMos2MeyerCapacitances(
    double vd, double vg, double vs, double vb,
    const Mos2ModelParams& model, double temperature) {
    Mos2Linearization lin = linearizeMos2(vd, vg, vs, vb, model, temperature);
    double type = model.type >= 0 ? 1.0 : -1.0;
    double vgs = type * (vg - vs);
    double vgd = type * (vg - vd);
    Mos2MeyerCapacitances c = lin.mode > 0
        ? meyerHalf(vgs, vgd, type * lin.von, std::fabs(lin.vdsat), model.phi,
                    oxideCapacitance(model))
        : meyerHalf(vgd, vgs, type * lin.von, std::fabs(lin.vdsat), model.phi,
                    oxideCapacitance(model));
    if (lin.mode < 0) std::swap(c.cgs, c.cgd);
    return c;
}

Mos2MeyerTransientState initializeMos2MeyerTransientState(
    double vd, double vg, double vs, double vb,
    const Mos2ModelParams& model, double temperature) {
    Mos2MeyerTransientState state;
    state.vgs = vg - vs;
    state.vgd = vg - vd;
    state.vgb = vg - vb;
    Mos2MeyerCapacitances half =
        evaluateMos2MeyerCapacitances(vd, vg, vs, vb, model, temperature);
    state.capgsHalf = half.cgs;
    state.capgdHalf = half.cgd;
    state.capgbHalf = half.cgb;
    const double capgs = 2.0 * half.cgs +
                         model.gateSourceOverlapCapFactor * model.width;
    const double capgd = 2.0 * half.cgd +
                         model.gateDrainOverlapCapFactor * model.width;
    const double capgb = 2.0 * half.cgb +
                         model.gateBulkOverlapCapFactor *
                             std::max(model.length, 0.0);
    state.qgs = capgs * state.vgs;
    state.qgd = capgd * state.vgd;
    state.qgb = capgb * state.vgb;
    return state;
}

Mos2MeyerTransientStep evaluateMos2MeyerTransientStep(
    double vd, double vg, double vs, double vb,
    const Mos2ModelParams& model,
    const Mos2MeyerTransientState& previous,
    double temperature) {
    Mos2MeyerTransientStep result;
    result.state.vgs = vg - vs;
    result.state.vgd = vg - vd;
    result.state.vgb = vg - vb;
    Mos2MeyerCapacitances half =
        evaluateMos2MeyerCapacitances(vd, vg, vs, vb, model, temperature);
    result.state.capgsHalf = half.cgs;
    result.state.capgdHalf = half.cgd;
    result.state.capgbHalf = half.cgb;
    result.capgs = half.cgs + previous.capgsHalf +
                    model.gateSourceOverlapCapFactor * model.width;
    result.capgd = half.cgd + previous.capgdHalf +
                    model.gateDrainOverlapCapFactor * model.width;
    result.capgb = half.cgb + previous.capgbHalf +
                    model.gateBulkOverlapCapFactor *
                        std::max(model.length, 0.0);
    result.state.qgs = previous.qgs +
                        (result.state.vgs - previous.vgs) * result.capgs;
    result.state.qgd = previous.qgd +
                        (result.state.vgd - previous.vgd) * result.capgd;
    result.state.qgb = previous.qgb +
                        (result.state.vgb - previous.vgb) * result.capgb;
    return result;
}

double mos2DrainSeriesResistance(const Mos2ModelParams& model) {
    return model.drainResistance > 0.0 ? model.drainResistance :
           model.sheetResistance > 0.0 && model.drainSquares > 0.0
               ? model.sheetResistance * model.drainSquares : 0.0;
}

double mos2SourceSeriesResistance(const Mos2ModelParams& model) {
    return model.sourceResistance > 0.0 ? model.sourceResistance :
           model.sheetResistance > 0.0 && model.sourceSquares > 0.0
               ? model.sheetResistance * model.sourceSquares : 0.0;
}

} // namespace device
