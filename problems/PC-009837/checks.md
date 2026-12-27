# Independent checks and limitations

* At conditional acceptance $2/3$, dilution gives $7/12$ and a pair difference $1/(6K)$. At $1/3$ the sign reverses. An adversary can drop whole addresses, but the sign bound charges each one to the full joint TV.
* The test separates $\epsilon/4+\epsilon/8$ from $\epsilon-\epsilon/4-\epsilon/8$. It uses classical outcomes only.
* The probability tilt cannot use the hidden answer. Removing its contribution changes log weight by at most $A/K=o(1)$. The entropy bound controls the hidden marginal, a separate issue from this pointwise estimate.
* The advice length for the worst-case conversion is polynomial for each fixed inverse-polynomial success exponent. One can pre-draw every slot of every trial and overwrite the challenge slot after fixing the advice.

The assumptions and length quantifiers are explicit. This is structured mixed-state sampling, with an unbounded classical tester. No hardness transfer to Haar or IQP circuits is claimed.
