#include "diode_model.h"

namespace device {

namespace {

constexpr double kBoltzmannOverQ = 8.617333262145e-5; // eV/K
constexpr double kMaxExpArg = 700.0;
constexpr double kEulersNumber = 2.71828182845904523536;

inline double clampExpArg(double x) {
    // exp(700) is close to the largest finite double-scale exponential.
    // This is only an overflow guard; Newton/device limiting should still
    // control large voltage steps at the solver level.
    if (x > kMaxExpArg) {
        return kMaxExpArg;
    }
    if (x < -kMaxExpArg) {
        return -kMaxExpArg;
    }
    return x;
}

void computeDiodeCurrentAndConductance(double vd,
                                       double is,
                                       double bv,
                                       double gmin,
                                       double vt,
                                       double& current,
                                       double& conductance) {
    // ngspice DIOload DC core, reduced to the bottom junction current:
    //
    //   cd = cdb + gmin * vd
    //   gd = gdb + gmin
    //
    // where cdb/gdb are the physical diode current and derivative.
    // `current` and `conductance` therefore already include the gmin branch,
    // so the companion source current can later be formed as:
    //
    //   ieq = cd - gd * vd
    //
    // This keeps the companion model tangent exactly equal to the evaluated
    // current at the present operating point.
    double junctionCurrent = 0.0;
    double junctionConductance = 0.0;

    if (vd >= -3.0 * vt) {
        // Forward and near-zero reverse region:
        //
        //   evd = exp(vd / vt)
        //   cdb = Is * (evd - 1)
        //   gdb = d(cdb)/d(vd) = Is * evd / vt
        //
        // This matches ngspice's `if (vd >= -3*vte)` branch.
        double evd = std::exp(clampExpArg(vd / vt));
        junctionCurrent = is * (evd - 1.0);
        junctionConductance = is * evd / vt;
    } else if (bv <= 0.0 || vd >= -bv) {
        // Reverse region before breakdown, same polynomial smoothing as
        // ngspice:
        //
        //   arg = (3 * vt / (vd * e))^3
        //   cdb = -Is * (1 + arg)
        //   gdb = Is * 3 * arg / vd
        //
        // Since vd < 0, gdb remains positive.
        double arg = 3.0 * vt / (vd * kEulersNumber);
        arg = arg * arg * arg;
        junctionCurrent = -is * (1.0 + arg);
        junctionConductance = is * 3.0 * arg / vd;
    } else {
        // Reverse breakdown branch:
        //
        //   evrev = exp(-(BV + vd) / vt)
        //   cdb = -Is * evrev
        //   gdb = Is * evrev / vt
        //
        // In full ngspice this branch can use a separate breakdown emission
        // coefficient; this compact model reuses `vt = n*kT/q`.
        double evrev = std::exp(clampExpArg(-(bv + vd) / vt));
        junctionCurrent = -is * evrev;
        junctionConductance = is * evrev / vt;
    }

    // Add the numerical leakage conductance exactly as ngspice does:
    //
    //   cd = cdb + gmin * vd
    //   gd = gdb + gmin
    //
    // Do not add gmin only to `conductance`; otherwise ieq would not describe
    // a line passing through the evaluated current point.
    current = junctionCurrent + gmin * vd;
    conductance = junctionConductance + gmin;
}

void computeDepletionChargeAndCapacitance(double vd,
                                          double cj0,
                                          double vj,
                                          double gradingCoeff,
                                          double fc,
                                          double& charge,
                                          double& capacitance) {
    charge = 0.0;
    capacitance = 0.0;
    if (cj0 <= 0.0) {
        return;
    }

    double safeVj = vj > 0.0 ? vj : 1.0;
    double m = gradingCoeff >= 0.0 ? gradingCoeff : 0.5;
    if (m >= 0.999) {
        m = 0.999;
    }
    double safeFc = fc > 0.0 ? fc : 0.5;
    if (safeFc >= 0.95) {
        safeFc = 0.95;
    }

    double depCapVoltage = safeFc * safeVj;
    if (vd < depCapVoltage) {
        double arg = std::max(1.0 - vd / safeVj, 1e-15);
        double sarg = std::pow(arg, -m);
        charge = safeVj * cj0 * (1.0 - arg * sarg) / (1.0 - m);
        capacitance = cj0 * sarg;
        return;
    }

    double arg = 1.0 - safeFc;
    double sarg = std::pow(arg, -m);
    double f1 = safeVj * (1.0 - arg * sarg) / (1.0 - m);
    double f2 = std::pow(arg, 1.0 + m);
    double f3 = 1.0 - safeFc * (1.0 + m);
    double invF2 = 1.0 / f2;

    charge = cj0 * (f1 + invF2 *
        (f3 * (vd - depCapVoltage) +
         (m / (2.0 * safeVj)) * (vd * vd -
                                 depCapVoltage * depCapVoltage)));
    capacitance = cj0 * invF2 * (f3 + m * vd / safeVj);
}

} // namespace

DiodeLinearization linearizeDiode(double vp, double vm,
                                  const DiodeModelParams& model,
                                  double temperature) {
    DiodeLinearization lin;
    // Device voltage convention:
    //
    //   vd = vp - vm
    //
    // Positive current flows from p to m.
    lin.vd = vp - vm;

    // Thermal voltage used by the diode equation:
    //
    //   Vt_base = kT/q
    //   vt_eff  = n * Vt_base
    //
    // ngspice calls this effective value `vte` for the main diode branch.
    double safeTemperature = temperature > 0.0 ? temperature : 300.0;
    double safeEmissionCoeff = model.n > 0.0 ? model.n : 1.0;
    double vt_eff = kBoltzmannOverQ * safeTemperature * safeEmissionCoeff;

    // Evaluate the nonlinear diode current and its local derivative:
    //
    //   id = f(vd)
    //   gd = df/dvd
    //
    // Both include the gmin branch.
    computeDiodeCurrentAndConductance(lin.vd,
                                      model.is,
                                      model.bv,
                                      model.gmin,
                                      vt_eff,
                                      lin.id,
                                      lin.gd);

    // Companion model at the current iteration point:
    //
    //   i_next ~= gd * vd_next + ieq
    //   ieq     = id - gd * vd
    //
    // The solver stamps `gd` as a conductance and `ieq` as a current source
    // from p to m.
    lin.ieq = lin.id - lin.gd * lin.vd;
    return lin;
}

DiodeCharge evaluateDiodeCharge(double vp, double vm,
                                const DiodeModelParams& model,
                                double temperature) {
    DiodeCharge charge;
    charge.vd = vp - vm;

    double safeTemperature = temperature > 0.0 ? temperature : 300.0;
    double safeEmissionCoeff = model.n > 0.0 ? model.n : 1.0;
    double vt_eff = kBoltzmannOverQ * safeTemperature * safeEmissionCoeff;

    double current = 0.0;
    double conductance = 0.0;
    computeDiodeCurrentAndConductance(charge.vd,
                                      model.is,
                                      model.bv,
                                      model.gmin,
                                      vt_eff,
                                      current,
                                      conductance);

    double depletionCharge = 0.0;
    double depletionCap = 0.0;
    computeDepletionChargeAndCapacitance(charge.vd,
                                         model.junctionCap,
                                         model.junctionPot,
                                         model.gradingCoeff,
                                         model.depletionCapCoeff,
                                         depletionCharge,
                                         depletionCap);

    charge.q = depletionCharge + model.transitTime * current;
    charge.dqDvd = depletionCap + model.transitTime * conductance;
    return charge;
}

} // namespace device
