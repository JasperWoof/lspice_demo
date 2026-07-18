* Stress 05: cascoded NMOS differential pair with cascoded PMOS loads
* Expected: many stacked MOS devices and high-impedance internal nodes. The
* tail current is ideal; no current mirror is modeled here.
VDD vdd 0 2.5
VINP inp 0 0.9
VINN inn 0 0.9
VBN vbn 0 1.25
VBP1 vbp1 0 1.45
VBP2 vbp2 0 1.75
ITAIL tail 0 80u

* Left NMOS input/cascode branch.
MNINP midp inp tail 0 NM W=12u L=1u
MNCASP outp vbn midp 0 NM W=12u L=1u

* Right NMOS input/cascode branch.
MNINN midn inn tail 0 NM W=12u L=1u
MNCASN outn vbn midn 0 NM W=12u L=1u

* Left cascoded PMOS load.
MPLOADP pcasp vbp2 vdd vdd PM W=24u L=1u
MPCASP outp vbp1 pcasp vdd PM W=24u L=1u

* Right cascoded PMOS load.
MPLOADN pcasn vbp2 vdd vdd PM W=24u L=1u
MPCASN outn vbp1 pcasn vdd PM W=24u L=1u

RLEAKP outp 0 1gig
RLEAKN outn 0 1gig
RLEAKMP midp 0 1gig
RLEAKMN midn 0 1gig
.MODEL NM NMOS KP=200u VTO=0.45 LAMBDA=0.02 GAMMA=0.1 PHI=0.7 IS=1e-14 GMIN=1e-14
.MODEL PM PMOS KP=100u VTO=-0.45 LAMBDA=0.02 GAMMA=0.1 PHI=0.7 IS=1e-14 GMIN=1e-14
.END
