* ============================================================
* MNA examples for dc/mna.cpp
*
* This file intentionally contains several independent netlists.
* dc/mna.out parses one circuit at a time, so run each BEGIN/END block
* separately when testing.
* ============================================================

* BEGIN example1_resistor_divider
* Purpose:
*   Shows basic resistor stamp and one voltage-source branch current I(V1).
V1 in 0 10
R1 in out 1k
R2 out 0 2k
.END
* END example1_resistor_divider

* BEGIN example2_current_source_rhs
* Purpose:
*   Shows independent current source contribution to RHS b.
I1 in 0 2m
R1 in 0 1k
.END
* END example2_current_source_rhs

* BEGIN example3_vccs
* Purpose:
*   Shows G/VCCS stamp.
*   G1 outputs current from gout to 0, controlled by V(in)-V(out).
V1 in 0 5
R1 in out 1k
R2 out 0 1k
G1 gout 0 in out 2m
R3 gout 0 1k
.END
* END example3_vccs

* BEGIN example4_vcvs
* Purpose:
*   Shows E/VCVS stamp and its extra branch current variable I(E1).
V1 in 0 2
R1 in 0 1k
E1 eout 0 in 0 3
R2 eout 0 1k
.END
* END example4_vcvs

* BEGIN example5_current_controlled
* Purpose:
*   Shows F/CCCS and H/CCVS control handling.
*   Vsense is a 0V voltage source used to create measurable I(VSENSE).
V1 in 0 10
Vsense in sense 0
R1 sense 0 1k
F1 fout 0 Vsense 2
R2 fout 0 1k
H1 hout 0 Vsense 500
R3 hout 0 1k
.END
* END example5_current_controlled
