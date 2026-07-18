* Stress 05d: stress 05c plus a weak OUTP-OUTN tie
* Expected: same semantic weak-tie idea as 05c, with one extra 1G resistor
* between the two symmetric output nodes. This tests whether a tiny
* differential-mode anchor helps the cold-start damped NR path.
*
* Semantic weak ties:
*   TAIL  ~= TAILG  for the biased NMOS tail source
*   MIDP  ~= TAIL   for the left NMOS input/cascode local stack
*   MIDN  ~= TAIL   for the right NMOS input/cascode local stack
*   PCASP ~= VDD    for the left PMOS cascoded load source-side node
*   PCASN ~= VDD    for the right PMOS cascoded load source-side node
*   OUTP  ~= OUTN   for the symmetric differential outputs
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

* Ordinary high-Z node leaks, same scale as stress_05b.
RLEAKP outp 0 1gig
RLEAKN outn 0 1gig
RLEAKMP midp 0 1gig
RLEAKMN midn 0 1gig

* Topology-aware weak ties that mirror the semantic initial guess experiment.
RXT tail tailg 1gig
RXMP midp tail 1gig
RXMN midn tail 1gig
RXPP pcasp vdd 1gig
RXPN pcasn vdd 1gig

* Extra weak differential-output tie.
ROUT outp outn 1gig

.MODEL NM NMOS KP=200u VTO=0.45 LAMBDA=0.02 GAMMA=0.1 PHI=0.7 IS=1e-14 GMIN=1e-14
.MODEL PM PMOS KP=100u VTO=-0.45 LAMBDA=0.02 GAMMA=0.1 PHI=0.7 IS=1e-14 GMIN=1e-14
.END
