* Stress 12: floating MOS gate / dynamic input node
* Expected: structural DC failure. In DC, C1 is open and ideal MOS gates draw
* no current, so IN has no DC path even though it controls the inverter.
VDD vdd 0 1.8
VCLK clk 0 0
C1 clk in 10f
MP out in vdd vdd PM W=6u L=1u
MN out in 0 0 NM W=3u L=1u
RLOAD out 0 1gig
.MODEL NM NMOS KP=200u VTO=0.45 LAMBDA=0.02 GAMMA=0.1 PHI=0.7 IS=1e-14 GMIN=1e-14
.MODEL PM PMOS KP=100u VTO=-0.45 LAMBDA=0.02 GAMMA=0.1 PHI=0.7 IS=1e-14 GMIN=1e-14
.END
