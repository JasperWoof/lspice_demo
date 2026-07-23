* BJT nonlinear transient smoke test: BE/BC charge companions
VCC vcc 0 5
VIN in 0 PULSE(0 0.8 0 1n 1n 20n 40n)
RB in b 10k
RC vcc c 2k
RE e 0 100
Q1 c b e QN
.MODEL QN NPN IS=1e-15 AF=0.99 AR=0.5 CJE=2p CJC=1p VJE=0.75 VJC=0.75 MJE=0.33 MJC=0.33 TF=1n TR=5n
.TRAN 1n 80n UIC
.IC V(b)=0 V(c)=5 V(e)=0
.END
