* Stress 06: single-ended common-source amplifier with resistor feedback
* Expected: feedback makes the gate bias depend on the output. The MOS
* operating region and high gain near the bias point can stress plain NR.
VDD vdd 0 1.8
VIN vin 0 0.75
VBP vbp 0 1.05
RIN vin gate 100k
RFB out gate 300k
MPLOAD out vbp vdd vdd PM W=20u L=1u
MNCS out gate 0 0 NM W=10u L=1u
RLEAKG gate 0 1gig
.MODEL NM NMOS KP=200u VTO=0.45 LAMBDA=0.02 GAMMA=0.1 PHI=0.7 IS=1e-14 GMIN=1e-14
.MODEL PM PMOS KP=100u VTO=-0.45 LAMBDA=0.02 GAMMA=0.1 PHI=0.7 IS=1e-14 GMIN=1e-14
.END
