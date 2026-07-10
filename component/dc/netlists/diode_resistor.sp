* Simple diode + resistor DC circuit
V1 vdd 0 2
R1 vdd out 1k
D1 out 0 dmod
.MODEL dmod D IS=1e-14 RS=0.5
.END
