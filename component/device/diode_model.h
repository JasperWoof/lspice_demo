#ifndef LSPICE_DIODE_MODEL_H
#define LSPICE_DIODE_MODEL_H

#include <cmath>

namespace device {

struct DiodeModelParams {
    double is = 1e-14;          // saturation current
    double n = 1.0;             // emission coefficient
    double bv = 0.0;            // breakdown voltage, 0 = no breakdown
    double gmin = 1e-12;        // numerical conductance floor
};

struct DiodeLinearization {
    double vd = 0.0;   // diode voltage Vp - Vm
    double id = 0.0;   // diode current (forward positive)
    double gd = 0.0;   // small-signal conductance
    double ieq = 0.0;  // equivalent current for linearized stamp
};

DiodeLinearization linearizeDiode(double vp, double vm,
                                  const DiodeModelParams& model,
                                  double temperature = 300.0);

} // namespace device

#endif // LSPICE_DIODE_MODEL_H
