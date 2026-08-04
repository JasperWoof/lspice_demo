#ifndef LSPICE_BJT_MODEL_H
#define LSPICE_BJT_MODEL_H

namespace device {

// Simple Ebers-Moll BJT model, matching the SFU homotopy examples:
//
//   fe = -Is/af * (exp(n * Vbe) - 1)
//   fc = -Is/ar * (exp(n * Vbc) - 1)
//   Ie = fe - ar * fc
//   Ic = fc - af * fe
//
// Here n is the inverse thermal voltage coefficient used directly in the
// exponential. SFU uses n=38.78, roughly 1/Vt at room temperature. If n <= 0,
// linearizeBjt computes n from temperature as 1/(kT/q).
struct BjtModelParams {
    int type = 1;        // 1 = NPN, -1 = PNP
    double is = 1e-16;   // transport saturation current
    double af = 0.99;    // forward common-base current gain alpha_F
    double ar = 0.5;     // reverse common-base current gain alpha_R
    double n = 0.0;      // inverse thermal voltage coefficient, 0 = compute
    double gmin = 0.0;   // reserved for later junction leakage support
    double cje = 0.0;    // BE zero-bias depletion capacitance
    double cjc = 0.0;    // BC zero-bias depletion capacitance
    double vje = 0.75;   // BE junction potential
    double vjc = 0.75;   // BC junction potential
    double mje = 0.33;   // BE grading coefficient
    double mjc = 0.33;   // BC grading coefficient
    double fc = 0.5;     // depletion-capacitance forward-bias splice
    double tf = 0.0;     // forward transit time, BE diffusion charge
    double tr = 0.0;     // reverse transit time, BC diffusion charge
};

// Current convention:
//   ic is current leaving the collector node into the transistor.
//   ie is current leaving the emitter node into the transistor.
//   ib is current leaving the base node into the transistor.
//
// Therefore ic + ib + ie = 0.
struct BjtLinearization {
    double vc = 0.0;
    double vb = 0.0;
    double ve = 0.0;
    double vbe = 0.0;
    double vbc = 0.0;
    double alphaF = 0.99;
    double alphaR = 0.5;
    double fe = 0.0;
    double fc = 0.0;

    // 两个 PN 结的外部电流约定：
    //   ibe: base -> emitter
    //   ibc: base -> collector
    // 对 PNP，正向偏置时这两个电流自然为负；因此仍能统一使用
    // 物理端点电压 Vb-Ve / Vb-Vc 来 stamp。
    double ibe = 0.0;
    double ibc = 0.0;
    double gbe = 0.0;  // d(ibe) / d(Vb - Ve)
    double gbc = 0.0;  // d(ibc) / d(Vb - Vc)

    double ic = 0.0;
    double ib = 0.0;
    double ie = 0.0;

    // Jacobian rows [ic, ib, ie] and columns [vc, vb, ve].
    double jacobian[3][3] = {{0.0, 0.0, 0.0},
                             {0.0, 0.0, 0.0},
                             {0.0, 0.0, 0.0}};
};

struct BjtCharge {
    double vbe = 0.0;
    double vbc = 0.0;
    double qbe = 0.0;
    double qbc = 0.0;
    double dqbeDvbe = 0.0;
    double dqbcDvbc = 0.0;
};

BjtLinearization linearizeBjt(double vc,
                              double vb,
                              double ve,
                              const BjtModelParams& model,
                              double temperature = 300.0);

BjtCharge evaluateBjtCharge(double vc,
                            double vb,
                            double ve,
                            const BjtModelParams& model,
                            double temperature = 300.0);

} // namespace device

#endif // LSPICE_BJT_MODEL_H
