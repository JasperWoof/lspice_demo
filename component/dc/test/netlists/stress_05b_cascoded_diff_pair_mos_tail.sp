* Stress 05b: cascoded differential pair with an NMOS tail current source
* Expected: same stacked differential pair as stress_05, but the ideal tail
* current source is replaced by a biased NMOS device. For MTAIL W=20u/L=1u:
*
*   Id ~= 0.5 * KP * (W/L) * Vov^2
*   80u ~= 0.5 * 200u * 20 * Vov^2
*   Vov ~= 0.2V, so VGS ~= VTO + Vov ~= 0.65V
*
VDD vdd 0 2.5
VINP inp 0 0.9
VINN inn 0 0.9
VBN vbn 0 1.25
VBP1 vbp1 0 1.45
VBP2 vbp2 0 1.75
VTAILG tailg 0 0.65

* NMOS tail current source, replacing the ideal ITAIL source.
MTAIL tail tailg 0 0 NM W=20u L=1u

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
