# Coverage of the finite examples

[Verification script](verify.py) · [Run output](verified.txt) · [Construction](proof.md)

The tests use Python 3.10 or later with the standard library. They were run remotely with Python 3.12.3. The proof does not require a computer search to certify its existence statement.

## High-distance inner example

Check the optional 15-cycle code in §2. The fourteen consecutive products commute and are independent by their X projections. Test all 990 phase-free nonidentity Paulis of weights one and two for a nonzero syndrome. A generator of the graph state has weight three and odd X parity. The script also checks the strict integer inequality behind the entropy estimate.

## Introducing an input

Write $E$ for the Steane encoder in §2, $D=SH$, and $U$ for one of four physical Clifford dressings $\bigotimes_i S^{r_i}X^{f_i}$. Test $V=UED^\dagger$. A pair of distinct Fano lines supplies weight-three logical X and Z operators of $E$ with one shared site. After conjugating by $U$ these are $P,Q$ in the proof. Signs and Y labels matter. The resource state has code half $VD=UE$.

The script tests all 42 ordered pairs of distinct lines, both basis inputs, the four choices of $U$, and every computational output $a,b$ of the source. It forms each output amplitude by summing the two possible input values of the CNOT control. The disjoint parts of the controlled Paulis act on their respective arcs. The terminal site receives both controls. Gaussian integer amplitudes omit a common known normalization. All 1,344 branches match the same target vector, including relative phase. Reversing the order on the shared site produces a mismatch in exactly the 336 branches with $a=b=1$. A test only of branch probabilities or projective fidelity would miss that sign.

## Intervals and synthesis

The schedule check uses artificial level endpoints $0,8,21,45,77,125,264$. It inspects the occupied interval after every individual addition and advance. It checks the exact multiplicities at every checkpoint. The matching test covers register sizes 2 through 1,024 and checks both the long cycle and its orientation. It also checks the single-qubit selective Hadamard identity with unnormalized matrices.

These diagnostics do not build an entire large hyperbolic disk, choose all the asymptotic inner codes, estimate a threshold by sampling or verify the earlier submissions independently. The corresponding arguments are in the proof.
