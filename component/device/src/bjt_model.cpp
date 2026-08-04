#include "bjt_model.h"

#include <algorithm>
#include <cmath>

namespace device {

namespace {

constexpr double kBoltzmannOverQ = 8.617333262145e-5; // V/K
constexpr double kMaxExpArg = 700.0;

double clampExpArg(double x) {
    return std::max(-kMaxExpArg, std::min(kMaxExpArg, x));
}

void computeDepletionChargeAndCapacitance(double v,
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

    double safeVj = vj > 0.0 ? vj : 0.75;
    double m = gradingCoeff >= 0.0 ? gradingCoeff : 0.33;
    if (m >= 0.999) {
        m = 0.999;
    }
    double safeFc = fc > 0.0 ? fc : 0.5;
    if (safeFc >= 0.95) {
        safeFc = 0.95;
    }

    double depCapVoltage = safeFc * safeVj;
    if (v < depCapVoltage) {
        double arg = std::max(1.0 - v / safeVj, 1e-15);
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
        (f3 * (v - depCapVoltage) +
         (m / (2.0 * safeVj)) * (v * v -
                                 depCapVoltage * depCapVoltage)));
    capacitance = cj0 * invF2 * (f3 + m * v / safeVj);
}

} // namespace

BjtLinearization linearizeBjt(double vc,
                              double vb,
                              double ve,
                              const BjtModelParams& model,
                              double temperature) {
    BjtLinearization lin;
    lin.vc = vc;
    lin.vb = vb;
    lin.ve = ve;

    double safeTemperature = temperature > 0.0 ? temperature : 300.0;
    double inverseVt = model.n > 0.0 ?
        model.n : 1.0 / (kBoltzmannOverQ * safeTemperature);
    double alphaF = model.af > 0.0 ? model.af : 0.99;
    double alphaR = model.ar > 0.0 ? model.ar : 0.5;
    double is = model.is;
    int type = model.type >= 0 ? 1 : -1;

    // Type-normalized junction voltages:
    //   NPN: vbe = Vb - Ve, vbc = Vb - Vc
    //   PNP: vbe = Ve - Vb, vbc = Vc - Vb
    lin.vbe = type * (vb - ve);
    lin.vbc = type * (vb - vc);

    double ebe = std::exp(clampExpArg(inverseVt * lin.vbe));
    double ebc = std::exp(clampExpArg(inverseVt * lin.vbc));

    lin.fe = -is / alphaF * (ebe - 1.0);
    lin.fc = -is / alphaR * (ebc - 1.0);

    double dfeDvbe = -is / alphaF * inverseVt * ebe;
    double dfcDvbc = -is / alphaR * inverseVt * ebc;

    lin.alphaF = alphaF;
    lin.alphaR = alphaR;
    lin.ibe = -type * lin.fe;
    lin.ibc = -type * lin.fc;
    lin.gbe = -dfeDvbe;
    lin.gbc = -dfcDvbc;

    // Normalized NPN-style currents, then flip external current orientation
    // for PNP. This keeps one set of formulas for both polarities.
    lin.ic = alphaF * lin.ibe - lin.ibc;
    lin.ie = -lin.ibe + alphaR * lin.ibc;
    lin.ib = -lin.ic - lin.ie;

    double dicDvc = -dfcDvbc;
    double dicDvb = dfcDvbc - alphaF * dfeDvbe;
    double dicDve = alphaF * dfeDvbe;

    double dieDvc = alphaR * dfcDvbc;
    double dieDvb = dfeDvbe - alphaR * dfcDvbc;
    double dieDve = -dfeDvbe;

    lin.jacobian[0][0] = dicDvc;
    lin.jacobian[0][1] = dicDvb;
    lin.jacobian[0][2] = dicDve;

    lin.jacobian[2][0] = dieDvc;
    lin.jacobian[2][1] = dieDvb;
    lin.jacobian[2][2] = dieDve;

    for (int col = 0; col < 3; col++) {
        lin.jacobian[1][col] =
            -lin.jacobian[0][col] - lin.jacobian[2][col];
    }

    return lin;
}

BjtCharge evaluateBjtCharge(double vc,
                            double vb,
                            double ve,
                            const BjtModelParams& model,
                            double temperature) {
    BjtCharge charge;

    double safeTemperature = temperature > 0.0 ? temperature : 300.0;
    double inverseVt = model.n > 0.0 ?
        model.n : 1.0 / (kBoltzmannOverQ * safeTemperature);
    double alphaF = model.af > 0.0 ? model.af : 0.99;
    double alphaR = model.ar > 0.0 ? model.ar : 0.5;
    int type = model.type >= 0 ? 1 : -1;

    charge.vbe = type * (vb - ve);
    charge.vbc = type * (vb - vc);

    double qbeDepl = 0.0;
    double cbeDepl = 0.0;
    computeDepletionChargeAndCapacitance(charge.vbe, model.cje,
                                         model.vje, model.mje, model.fc,
                                         qbeDepl, cbeDepl);

    double qbcDepl = 0.0;
    double cbcDepl = 0.0;
    computeDepletionChargeAndCapacitance(charge.vbc, model.cjc,
                                         model.vjc, model.mjc, model.fc,
                                         qbcDepl, cbcDepl);

    double ebe = std::exp(clampExpArg(inverseVt * charge.vbe));
    double ebc = std::exp(clampExpArg(inverseVt * charge.vbc));
    double ibe = model.is / alphaF * (ebe - 1.0);
    double ibc = model.is / alphaR * (ebc - 1.0);
    double gbe = model.is / alphaF * inverseVt * ebe;
    double gbc = model.is / alphaR * inverseVt * ebc;

    charge.qbe = qbeDepl + model.tf * ibe;
    charge.qbc = qbcDepl + model.tr * ibc;
    charge.dqbeDvbe = cbeDepl + model.tf * gbe;
    charge.dqbcDvbc = cbcDepl + model.tr * gbc;
    return charge;
}

} // namespace device
