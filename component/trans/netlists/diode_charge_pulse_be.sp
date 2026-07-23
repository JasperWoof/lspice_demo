* Diode nonlinear transient smoke test: BE charge companion
V1 in 0 PULSE(0 1 0 1n 1n 20n 40n)
R1 in out 1k
D1 out 0 DFAST
.MODEL DFAST D IS=1e-14 N=1 CJO=2p VJ=0.75 M=0.5 FC=0.5 TT=5n GMIN=1e-12
.TRAN 1n 80n UIC
.IC V(out)=0
.END
