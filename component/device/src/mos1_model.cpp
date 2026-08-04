#include "mos1_model.h"
#include <algorithm>
#include <cmath>

namespace device {

namespace {

constexpr double kBoltzmannOverQ = 8.617333262145e-5; // eV/K
constexpr double kMaxExpArg = 700.0;
constexpr double kSiliconDioxidePermittivity = 3.9 * 8.854214871e-12;

inline double clampExpArg(double x) {
    // exp(700) is an overflow guard for double. MOS1load normally relies on
    // pn-junction/device voltage limiting before this point; the compact
    // device API only clamps the final exponential argument.
    if (x > kMaxExpArg) {
        return kMaxExpArg;
    }
    if (x < -kMaxExpArg) {
        return -kMaxExpArg;
    }
    return x;
}

struct JunctionValues {
    double current = 0.0;
    double conductance = 0.0;
};

struct JunctionChargeValues {
    double charge = 0.0;
    double capacitance = 0.0;
};

inline JunctionValues computeJunctionValues(double vd,
                                            double is,
                                            double gmin,
                                            double vt) {
    JunctionValues values;
    if (vd >= -3.0 * vt) {
        // MOS1 bulk junction diode, forward / near-zero branch:
        //
        //   evd = exp(vd / vt)
        //   c   = Is * (evd - 1) + gmin * vd
        //   g   = Is * evd / vt + gmin
        //
        // This matches MOS1load's cbs/cbd and gbs/gbd equations.
        double evd = std::exp(clampExpArg(vd / vt));
        values.current = is * (evd - 1.0) + gmin * vd;
        values.conductance = is * evd / vt + gmin;
    } else {
        // MOS1load does not use the DIO cubic reverse smoothing for these
        // bulk junctions. For vd <= -3*vt it uses:
        //
        //   g = gmin
        //   c = gmin * vd - Is
        //
        // This keeps a small leakage path and avoids the near-zero derivative
        // becoming a completely open junction in DC operating point solves.
        values.conductance = gmin;
        values.current = values.conductance * vd - is;
    }
    return values;
}

JunctionChargeValues computeJunctionCharge(double v,
                                           double bottomCap,
                                           double sidewallCap,
                                           double potential,
                                           double bottomGradingCoeff,
                                           double sidewallGradingCoeff,
                                           double fc) {
    auto singleCharge = [](double voltage,
                           double cap0,
                           double vj,
                           double m,
                           double depFc,
                           double& charge,
                           double& capacitance) {
        charge = 0.0;
        capacitance = 0.0;
        if (cap0 <= 0.0) {
            return;
        }
        double safeVj = vj > 0.0 ? vj : 0.8;
        double safeM = m >= 0.0 ? m : 0.5;
        if (safeM >= 0.999) {
            safeM = 0.999;
        }
        double safeFc = depFc > 0.0 ? depFc : 0.5;
        if (safeFc >= 0.95) {
            safeFc = 0.95;
        }

        double depCapVoltage = safeFc * safeVj;
        if (voltage < depCapVoltage) {
            double arg = std::max(1.0 - voltage / safeVj, 1e-15);
            double sarg = std::pow(arg, -safeM);
            charge = safeVj * cap0 * (1.0 - arg * sarg) /
                     (1.0 - safeM);
            capacitance = cap0 * sarg;
            return;
        }

        double arg = 1.0 - safeFc;
        double sarg = std::pow(arg, -safeM);
        double f1 = safeVj * (1.0 - arg * sarg) / (1.0 - safeM);
        double f2 = std::pow(arg, 1.0 + safeM);
        double f3 = 1.0 - safeFc * (1.0 + safeM);
        double invF2 = 1.0 / f2;
        charge = cap0 * (f1 + invF2 *
            (f3 * (voltage - depCapVoltage) +
             (safeM / (2.0 * safeVj)) *
                 (voltage * voltage -
                  depCapVoltage * depCapVoltage)));
        capacitance = cap0 * invF2 * (f3 + safeM * voltage / safeVj);
    };

    JunctionChargeValues total;
    double q = 0.0;
    double c = 0.0;
    singleCharge(v, bottomCap, potential, bottomGradingCoeff, fc, q, c);
    total.charge += q;
    total.capacitance += c;
    singleCharge(v, sidewallCap, potential, sidewallGradingCoeff, fc, q, c);
    total.charge += q;
    total.capacitance += c;
    return total;
}

double oxideCapacitance(const Mos1ModelParams& model) {
    if (model.oxideCapFactor > 0.0) {
        return model.oxideCapFactor * model.width *
               std::max(model.length, 0.0);
    }
    if (model.oxideThickness > 0.0) {
        return kSiliconDioxidePermittivity / model.oxideThickness *
               model.width * std::max(model.length, 0.0);
    }
    return 0.0;
}

void meyerCapacitances(double vgs,
                       double vgd,
                       double vgb,
                       double von,
                       double vdsat,
                       double phi,
                       double cox,
                       double& cgs,
                       double& cgd,
                       double& cgb) {
    // Direct transcription of ngspice DEVqmeyer. Its three outputs are the
    // *half* non-constant capacitances. The transient layer combines this
    // Newton/step value with the previous accepted value and overlap terms.
    (void)vgb;
    constexpr double magicVds = 0.025;
    const double vgst = vgs - von;
    vdsat = std::max(vdsat, magicVds);
    if (vgst <= -phi) {
        cgb = cox / 2.0;
        cgs = 0.0;
        cgd = 0.0;
    } else if (vgst <= -phi / 2.0) {
        cgb = -vgst * cox / (2.0 * phi);
        cgs = 0.0;
        cgd = 0.0;
    } else if (vgst <= 0.0) {
        cgb = -vgst * cox / (2.0 * phi);
        cgs = vgst * cox / (1.5 * phi) + cox / 3.0;
        const double vds = vgs - vgd;
        if (vds >= vdsat) {
            cgd = 0.0;
        } else {
            const double vddif = 2.0 * vdsat - vds;
            const double vddif1 = vdsat - vds;
            const double vddif2 = vddif * vddif;
            cgd = cgs * (1.0 - vdsat * vdsat / vddif2);
            cgs *= 1.0 - vddif1 * vddif1 / vddif2;
        }
    } else {
        const double vds = vgs - vgd;
        if (vdsat <= vds) {
            cgs = cox / 3.0;
            cgd = 0.0;
            cgb = 0.0;
        } else {
            const double vddif = 2.0 * vdsat - vds;
            const double vddif1 = vdsat - vds;
            const double vddif2 = vddif * vddif;
            cgd = cox * (1.0 - vdsat * vdsat / vddif2) / 3.0;
            cgs = cox * (1.0 - vddif1 * vddif1 / vddif2) / 3.0;
            cgb = 0.0;
        }
    }
}

std::array<double, 4> mosTerminalChargeOnly(double vd,
                                            double vg,
                                            double vs,
                                            double vb,
                                            const Mos1ModelParams& model,
                                            double temperature) {
    (void)vg;
    (void)temperature;
    std::array<double, 4> q{{0.0, 0.0, 0.0, 0.0}};

    double type = model.type >= 0 ? 1.0 : -1.0;
    double vdsNorm = type * (vd - vs);
    double vbsNorm = type * (vb - vs);
    double vbdNorm = vbsNorm - vdsNorm;

    JunctionChargeValues qbs = computeJunctionCharge(
        vbsNorm, model.sourceJunctionCap, model.sourceSidewallCap,
        model.bulkJunctionPot, model.bulkJunctionBotGradingCoeff,
        model.bulkJunctionSideGradingCoeff, model.depletionCapCoeff);
    JunctionChargeValues qbd = computeJunctionCharge(
        vbdNorm, model.drainJunctionCap, model.drainSidewallCap,
        model.bulkJunctionPot, model.bulkJunctionBotGradingCoeff,
        model.bulkJunctionSideGradingCoeff, model.depletionCapCoeff);

    q[3] += type * (qbs.charge + qbd.charge);
    q[2] -= type * qbs.charge;
    q[0] -= type * qbd.charge;

    return q;
}

} // namespace

double mos1DrainSeriesResistance(const Mos1ModelParams& model) {
    if (model.drainResistance > 0.0) {
        return model.drainResistance;
    }
    return model.sheetResistance > 0.0 && model.drainSquares > 0.0
               ? model.sheetResistance * model.drainSquares
               : 0.0;
}

double mos1SourceSeriesResistance(const Mos1ModelParams& model) {
    if (model.sourceResistance > 0.0) {
        return model.sourceResistance;
    }
    return model.sheetResistance > 0.0 && model.sourceSquares > 0.0
               ? model.sheetResistance * model.sourceSquares
               : 0.0;
}

Mos1Linearization linearizeMos1(double vd,
                                double vg,
                                double vs,
                                double vb,
                                const Mos1ModelParams& model,
                                double temperature) {
    Mos1Linearization lin;
    // Store the raw external terminal voltages. The equations below use
    // type-normalized voltages, but retaining raw voltages makes debugging and
    // later stamp code easier.
    lin.vd = vd;
    lin.vg = vg;
    lin.vs = vs;
    lin.vb = vb;

    // Thermal voltage:
    //
    //   vt = kT/q
    //
    // MOS1 bulk junctions in ngspice use this vt directly. `model.n` is kept
    // as an optional compact-interface emission factor and forms:
    //
    //   junctionVt = n * vt
    //
    // for this standalone model.
    double safeTemperature = temperature > 0.0 ? temperature : 300.0;
    double safeEmissionCoeff = model.n > 0.0 ? model.n : 1.0;
    double vt = kBoltzmannOverQ * safeTemperature;
    double junctionVt = vt * safeEmissionCoeff;

    // MOS1 model type:
    //
    //   type = +1 for NMOS
    //   type = -1 for PMOS
    //
    // ngspice multiplies terminal voltages by `type` first, so the channel
    // equations can be written once in normalized NMOS-like coordinates.
    double type = model.type >= 0 ? 1.0 : -1.0;

    // Type-normalized terminal voltage combinations:
    //
    //   vds = type * (Vd - Vs)
    //   vgs = type * (Vg - Vs)
    //   vbs = type * (Vb - Vs)
    //
    // Then:
    //
    //   vbd = Vb - Vd in normalized coordinates = vbs - vds
    //   vgd = Vg - Vd in normalized coordinates = vgs - vds
    double vds = type * (vd - vs);
    double vgs = type * (vg - vs);
    double vbs = type * (vb - vs);
    double vbd = vbs - vds;
    double vgd = vgs - vds;

    // MOS1 automatically swaps the effective source/drain for the channel
    // equations. `mode` follows ngspice:
    //
    //   mode = +1: normal mode, drain is the effective drain
    //   mode = -1: inverse mode, source/drain are reversed
    //
    // `effectiveVds = vds * mode` is always non-negative.
    int mode = (vds >= 0.0) ? 1 : -1;
    double effectiveVds = vds * mode;

    // Body effect and overdrive are referenced to the effective source:
    //
    //   normal:  source-bulk voltage is vbs, gate-source is vgs
    //   inverse: source-bulk voltage is vbd, gate-source is vgd
    double sourceBulkVoltage = (mode == 1) ? vbs : vbd;
    double gateSourceVoltage = (mode == 1) ? vgs : vgd;

    // Surface potential helper:
    //
    //   sqrtPhi = sqrt(phi)
    //
    // ngspice uses:
    //
    //   if vbs_eff <= 0:
    //       sarg = sqrt(phi - vbs_eff)
    //   else:
    //       sarg = sqrt(phi) - vbs_eff / (2*sqrt(phi))
    //       sarg = max(0, sarg)
    //
    // The positive-vbs branch is the same linear continuation MOS1load uses
    // to avoid sqrt of a negative value.
    double sqrtPhi = std::sqrt(std::max(model.phi, 1e-15));
    double sarg;
    if (sourceBulkVoltage <= 0.0) {
        sarg = std::sqrt(std::max(model.phi - sourceBulkVoltage, 0.0));
    } else {
        sarg = sqrtPhi - sourceBulkVoltage / (2.0 * sqrtPhi);
        if (sarg < 0.0) {
            sarg = 0.0;
        }
    }

    // Threshold decomposition matching MOS1load/MOS1temp:
    //
    //   tVto = tVbi + type * gamma * sqrt(tPhi)
    //
    // With this compact interface we are given `vto` and `phi` directly, so:
    //
    //   vbi = vto - type * gamma * sqrt(phi)
    //
    // MOS1load then evaluates, in normalized coordinates:
    //
    //   von  = type * vbi + gamma * sarg
    //   vgst = vgs_eff - von
    //
    // For NMOS this reduces to:
    //
    //   von = vto + gamma * (sqrt(phi - vbs_eff) - sqrt(phi))
    //
    // For PMOS, `vto` is normally negative and the type-normalized threshold
    // becomes positive in the same channel equations.
    double vbi = model.vto - type * model.gamma * sqrtPhi;
    double von = type * vbi + model.gamma * sarg;
    double vgst = gateSourceVoltage - von;

    // MOS1 stores vdsat as max(vgst, 0), then applies device type when
    // reporting it.
    double vdsat = std::max(vgst, 0.0);

    // Body transconductance multiplier:
    //
    //   arg = gamma / (2*sarg)
    //   gmb = gm * arg
    //
    // If sarg is zero the derivative is suppressed, matching ngspice's guard.
    double arg = 0.0;
    if (sarg > 0.0) {
        arg = model.gamma / (2.0 * sarg);
    }

    // MOS1 beta:
    //
    //   beta = KP * (W / L)
    //
    // Full ngspice uses temperature-corrected transconductance and effective
    // length `(L - 2*LD)`. This compact API has only kp/width/length, so the
    // DC load equation uses those directly.
    double beta = model.kp * (model.width / std::max(model.length, 1e-15));

    // Channel current and derivatives in the effective source/drain frame:
    //
    //   cdrain: positive channel current from effective drain to effective
    //           source
    //   gm:     d(cdrain)/d(vgs_eff)
    //   gds:    d(cdrain)/d(effectiveVds)
    //   gmb:    d(cdrain)/d(vbs_eff), through body effect
    double cdrain = 0.0;
    double gm = 0.0;
    double gds = 0.0;
    double gmb = 0.0;

    if (vgst > 0.0) {
        // Channel-length modulation:
        //
        //   betap = beta * (1 + lambda * effectiveVds)
        //
        // This is ngspice MOS1load's `betap`.
        double betap = beta * (1.0 + model.lambda * effectiveVds);
        if (vgst <= effectiveVds) {
            // Saturation region in MOS1load's branch naming:
            //
            //   cdrain = 0.5 * betap * vgst^2
            //   gm     = betap * vgst
            //   gds    = 0.5 * lambda * beta * vgst^2
            //   gmb    = gm * gamma / (2*sarg)
            cdrain = 0.5 * betap * vgst * vgst;
            gm = betap * vgst;
            gds = 0.5 * beta * vgst * vgst * model.lambda;
        } else {
            // Linear/triode region:
            //
            //   cdrain = betap * Vds * (vgst - 0.5*Vds)
            //   gm     = betap * Vds
            //
            // Differentiate cdrain with respect to Vds, including betap's
            // lambda dependence:
            //
            //   gds = betap * (vgst - Vds)
            //       + beta * lambda * Vds * (vgst - 0.5*Vds)
            cdrain = betap * effectiveVds * (vgst - 0.5 * effectiveVds);
            gm = betap * effectiveVds;
            gds = betap * (vgst - effectiveVds)
                  + beta * model.lambda * effectiveVds
                        * (vgst - 0.5 * effectiveVds);
        }
        gmb = gm * arg;
    }

    // Bulk-source and bulk-drain junction currents:
    //
    //   cbs, gbs use vbs
    //   cbd, gbd use vbd
    //
    // These currents are in normalized SPICE MOS1 convention, before the
    // RHS type factor is applied.
    JunctionValues bs = computeJunctionValues(vbs, model.sourceSatCur,
                                              model.gmin, junctionVt);
    JunctionValues bd = computeJunctionValues(vbd, model.drainSatCur,
                                              model.gmin, junctionVt);

    double cbs = bs.current;
    double cbd = bd.current;

    // ngspice state current:
    //
    //   cd = mode * cdrain - cbd
    //
    // `cdrain` is channel current in the effective mode direction; `cbd` is
    // the bulk-drain diode current, so it enters the drain current with the
    // opposite sign.
    double cd = mode * cdrain - cbd;

    // Companion current sources for the junction diodes:
    //
    //   ceqbs = type * (cbs - gbs*vbs)
    //   ceqbd = type * (cbd - gbd*vbd)
    //
    // These are exactly the values MOS1load stamps into the RHS for DC.
    double ceqbs = type * (cbs - bs.conductance * vbs);
    double ceqbd = type * (cbd - bd.conductance * vbd);

    // Companion current source for the channel current. MOS1load calls this
    // `cdreq` and uses two formulas depending on normal/inverse mode:
    //
    // normal:
    //   cdreq = type * (cdrain - gds*vds - gm*vgs - gmb*vbs)
    //
    // inverse:
    //   cdreq = -type * (cdrain - gds*(-vds) - gm*vgd - gmb*vbd)
    //
    // This is the constant part of the linearized channel contribution in
    // direct companion form, i.e. the A^k x^(k+1) = b^k version.
    double cdreq;
    if (mode >= 0) {
        cdreq = type * (cdrain - gds * vds - gm * vgs - gmb * vbs);
    } else {
        cdreq = -type * (cdrain - gds * (-vds) - gm * vgd - gmb * vbd);
    }

    // Return both raw device operating-point values and companion-model
    // values. The stamp code should prefer mode/cdreq/ceqbs/ceqbd for a
    // MOS1load-compatible MNA stamp.
    lin.mode = mode;
    lin.vds = vds;
    lin.vgs = vgs;
    lin.vbs = vbs;
    lin.vbd = vbd;
    lin.vgd = vgd;

    // ngspice reports von/vdsat back in the external device polarity:
    //
    //   reportedVon   = type * normalizedVon
    //   reportedVdsat = type * normalizedVdsat
    lin.von = type * von;
    lin.vdsat = type * vdsat;

    // Signed channel current with the external drain-to-source orientation:
    //
    //   id = type * mode * cdrain
    //
    // For an NMOS in normal mode this is simply +cdrain.
    lin.id = type * mode * cdrain;

    // Signed total drain current, including the bulk-drain junction
    // convention inherited from MOS1load's `cd`.
    lin.cd = type * cd;

    // Positive channel current in the effective mode direction. This is useful
    // for validating the local Shichman-Hodges equations independent of type.
    lin.cdrain = cdrain;

    // Small-signal derivatives used in the MOS companion model.
    lin.gm = gm;
    lin.gds = gds;
    lin.gmb = gmb;

    // Junction conductances and evaluated junction currents.
    lin.gbs = bs.conductance;
    lin.gbd = bd.conductance;
    lin.ibs = cbs;
    lin.ibd = cbd;

    // Constant source terms for companion stamping.
    lin.ceqbs = ceqbs;
    lin.ceqbd = ceqbd;
    lin.cdreq = cdreq;

    // Backward-compatible alias for the channel equivalent current source.
    lin.ieq = cdreq;
    return lin;
}

Mos1Charge evaluateMos1Charge(double vd,
                              double vg,
                              double vs,
                              double vb,
                              const Mos1ModelParams& model,
                              double temperature) {
    Mos1Charge charge;
    charge.terminalCharge =
        mosTerminalChargeOnly(vd, vg, vs, vb, model, temperature);

    double terminals[4] = {vd, vg, vs, vb};
    for (int col = 0; col < 4; col++) {
        double base = std::max(1.0, std::fabs(terminals[col]));
        double delta = 1e-6 * base;
        double plus[4] = {vd, vg, vs, vb};
        double minus[4] = {vd, vg, vs, vb};
        plus[col] += delta;
        minus[col] -= delta;
        std::array<double, 4> qp =
            mosTerminalChargeOnly(plus[0], plus[1], plus[2], plus[3],
                                  model, temperature);
        std::array<double, 4> qm =
            mosTerminalChargeOnly(minus[0], minus[1], minus[2], minus[3],
                                  model, temperature);
        for (int row = 0; row < 4; row++) {
            charge.chargeJacobian[row][col] =
                (qp[row] - qm[row]) / (2.0 * delta);
        }
    }

    return charge;
}

Mos1MeyerCapacitances evaluateMos1MeyerCapacitances(
    double vd, double vg, double vs, double vb,
    const Mos1ModelParams& model, double temperature) {
    const double type = model.type >= 0 ? 1.0 : -1.0;
    const double vdsNorm = type * (vd - vs);
    const double vgsNorm = type * (vg - vs);
    const double vbsNorm = type * (vb - vs);
    const double vgdNorm = vgsNorm - vdsNorm;
    Mos1Linearization lin = linearizeMos1(vd, vg, vs, vb, model, temperature);

    Mos1MeyerCapacitances capacitances;
    double cgsMeyer = 0.0;
    double cgdMeyer = 0.0;
    double cgbMeyer = 0.0;
    const double vgsForMeyer = lin.mode >= 0 ? vgsNorm : vgdNorm;
    const double vgdForMeyer = lin.mode >= 0 ? vgdNorm : vgsNorm;
    meyerCapacitances(vgsForMeyer, vgdForMeyer, vgsNorm - vbsNorm,
                      type * lin.von, std::fabs(lin.vdsat), model.phi,
                      oxideCapacitance(model), cgsMeyer, cgdMeyer, cgbMeyer);
    if (lin.mode < 0) {
        std::swap(cgsMeyer, cgdMeyer);
    }
    capacitances.cgs = cgsMeyer;
    capacitances.cgd = cgdMeyer;
    capacitances.cgb = cgbMeyer;
    return capacitances;
}

Mos1MeyerTransientState initializeMos1MeyerTransientState(
    double vd, double vg, double vs, double vb,
    const Mos1ModelParams& model, double temperature) {
    Mos1MeyerTransientState state;
    state.vgs = vg - vs;
    state.vgd = vg - vd;
    state.vgb = vg - vb;
    Mos1MeyerCapacitances half =
        evaluateMos1MeyerCapacitances(vd, vg, vs, vb, model, temperature);
    state.capgsHalf = half.cgs;
    state.capgdHalf = half.cgd;
    state.capgbHalf = half.cgb;

    // 对应 ngspice MOS1load 的 TRANOP 初始化：同一工作点的两半相加，
    // 再以 Q=C*V 建立第一个历史电荷。之后的暂态步不再这样计算 Q。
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

//ngspice里是直接给的半电容，然后瞬态的部分就用两个半电容相加
Mos1MeyerTransientStep evaluateMos1MeyerTransientStep(
    double vd, double vg, double vs, double vb,
    const Mos1ModelParams& model,
    const Mos1MeyerTransientState& previous,
    double temperature) {
    Mos1MeyerTransientStep result;
    result.state.vgs = vg - vs;
    result.state.vgd = vg - vd;
    result.state.vgb = vg - vb;
    Mos1MeyerCapacitances half =
        evaluateMos1MeyerCapacitances(vd, vg, vs, vb, model, temperature);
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

    // ngspice MOS1load: q0 = q1 + (v0-v1) * cap.
    result.state.qgs = previous.qgs +
                        (result.state.vgs - previous.vgs) * result.capgs;
    result.state.qgd = previous.qgd +
                        (result.state.vgd - previous.vgd) * result.capgd;
    result.state.qgb = previous.qgb +
                        (result.state.vgb - previous.vgb) * result.capgb;
    return result;
}

} // namespace device
