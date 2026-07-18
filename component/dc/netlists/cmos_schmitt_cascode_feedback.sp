* CMOS Schmitt trigger using a stacked/cascode inverter and MOS feedback
*
* The core inverter is a four-device stacked/cascode inverter, creating
* internal nodes PMID and NMID. Two extra output-controlled feedback devices
* are connected from the rails to those midpoints:
*   MPFB: VDD -> PMID, gate = OUT.
*   MNFB: NMID -> GND, gate = OUT.
*
* This matches the "cascode inverter + output-controlled midpoint feedback"
* picture: the output does not feed back through a resistor; it gates MOS
* devices that change the effective pull-up/pull-down strength.

VDD vdd 0 1.8
VIN in 0 0.9

* Stacked pull-up core: VDD -> PMID -> OUT, both gates driven by IN.
MPU_TOP pmid in  vdd  vdd PM W=10u L=1u
MPU_BOT out  in  pmid vdd PM W=10u L=1u

* Stacked pull-down core: OUT -> NMID -> GND, both gates driven by IN.
MND_TOP out  in  nmid 0 NM W=5u  L=1u
MND_BOT nmid in  0    0 NM W=5u  L=1u

* Output-controlled feedback devices connected to the cascode midpoints.
* MOS order is drain gate source bulk.
MPFB 0   out pmid vdd PM W=24u L=1u
MNFB vdd out nmid 0   NM W=12u L=1u

RPMID pmid 0 10gig
RNMID nmid 0 10gig
ROUTL out  0 1gig

.MODEL NM NMOS KP=200u VTO=0.45 LAMBDA=0.02 GAMMA=0.1 PHI=0.7 IS=1e-14 GMIN=1e-14
.MODEL PM PMOS KP=100u VTO=-0.45 LAMBDA=0.02 GAMMA=0.1 PHI=0.7 IS=1e-14 GMIN=1e-14
.END
