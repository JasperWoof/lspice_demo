* Parser regression: .PARAM expression + hierarchical X expansion + PWL.
.PARAM amplitude=2 period='4n/2'

.SUBCKT SCALE in out PARAMS: resistance=1k
RLOCAL in out {resistance}
.ENDS SCALE

VSTEP in 0 PWL(0 0 1n {amplitude} {period} 0)
XBUF in out SCALE PARAMS: resistance='2*1k'
CLOAD out 0 1p
.TRAN 100p 2n
.PROBE V(in) V(out)
.END
