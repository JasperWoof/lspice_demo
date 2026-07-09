#ifndef LSPICE_MOS1_MODEL_H
#define LSPICE_MOS1_MODEL_H

#include "diode_model.h"

namespace device {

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
};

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

Mos1Linearization linearizeMos1(double vd,
                                double vg,
                                double vs,
                                double vb,
                                const Mos1ModelParams& model,
                                double temperature = 300.0);

} // namespace device

#endif // LSPICE_MOS1_MODEL_H
