* Stress 04: CMOS inverter biased near switching point
* Expected: high local gain near trip point; useful trace variables are OUT.
VDD vdd 0 1.8
VIN in 0 0.9
MP out in vdd vdd PM W=6u L=1u
MN out in 0 0 NM W=3u L=1u
RLOAD out 0 1gig
.MODEL NM NMOS KP=200u VTO=0.45 LAMBDA=0.02 GAMMA=0.1 PHI=0.7 IS=1e-14 GMIN=1e-14
.MODEL PM PMOS KP=100u VTO=-0.45 LAMBDA=0.02 GAMMA=0.1 PHI=0.7 IS=1e-14 GMIN=1e-14
.END
