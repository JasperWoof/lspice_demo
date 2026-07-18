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

    // Normalized NPN-style currents, then flip external current orientation
    // for PNP. This keeps one set of formulas for both polarities.
    double icNormalized = lin.fc - alphaF * lin.fe;
    double ieNormalized = lin.fe - alphaR * lin.fc;
    lin.ic = type * icNormalized;
    lin.ie = type * ieNormalized;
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

} // namespace device
