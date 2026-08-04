#include <iostream>
#include "bjt_model.h"
#include "diode_model.h"
#include "mos1_model.h"

int main() {
    device::DiodeModelParams dmod;
    dmod.is = 1e-14;
    dmod.n = 1.0;
    dmod.bv = 20.0;

    auto dlin = device::linearizeDiode(0.7, 0.0, dmod);
    std::cout << "Diode: vd=" << dlin.vd
              << " id=" << dlin.id
              << " gd=" << dlin.gd
              << " ieq=" << dlin.ieq << "\n";

    device::Mos1ModelParams mosmod;
    mosmod.type = 1;
    mosmod.kp = 2e-5;
    mosmod.vto = 0.7;
    mosmod.lambda = 0.02;
    mosmod.gamma = 0.5;
    mosmod.phi = 0.7;
    mosmod.width = 10e-6;
    mosmod.length = 1e-6;

    auto mlin = device::linearizeMos1(2.5, 2.5, 0.0, 0.0, mosmod);
    std::cout << "MOS1: id=" << mlin.id
              << " gm=" << mlin.gm
              << " gds=" << mlin.gds
              << " gmb=" << mlin.gmb
              << " gbs=" << mlin.gbs
              << " gbd=" << mlin.gbd
              << " ieq=" << mlin.ieq << "\n";

    device::BjtModelParams bjtmod;
    bjtmod.type = 1;
    bjtmod.is = 1e-16;
    bjtmod.af = 0.99;
    bjtmod.ar = 0.5;
    bjtmod.n = 38.78;

    auto blin = device::linearizeBjt(0.2, 0.7, 0.0, bjtmod);
    std::cout << "BJT: ic=" << blin.ic
              << " ib=" << blin.ib
              << " ie=" << blin.ie
              << " vbe=" << blin.vbe
              << " vbc=" << blin.vbc << "\n";
    return 0;
}
