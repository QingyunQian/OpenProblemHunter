# PC-1201 · Heisenberg cuts, conditional predictions and global records

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1201) · [Proof and references](proof.md) · [Work log](log.md) · [Selected command excerpts](trace/commands.jsonl)

The manuscript gives finite-dimensional tests for a fixed preparation and a full classification for arbitrary preparations. A conditional prediction can change even when all but four coordinates of a pure input are set to zero, and four is the optimal universal bound. The resource theory specifies what the user of a device can observe, including how evidence is handled. Section 3 also characterizes the single-trial wirings that preserve conditional independence for all heralded sources.

Sections 4–5 separate global probability laws from supported assignments. For two independently switchable records and one final Wigner measurement the smallest product of record alphabet sizes allowing no assignment is 12. The 3 by 4 experiment uses independent preparations and leaves Wigner's distribution invariant. With a binary friend one needs at least nine values for the other, together with a change of Wigner support. Both constructions retain every output. These are bounds for the stated architecture.

## Reproduce the examples

Run `python3 -O check.py` using Python 3.9 or later. Only standard library modules are used. Compare the result with [check_output.txt](check_output.txt). Checks raise an exception on failure, including under Python optimization.

- The four-coordinate example uses exact rational arithmetic on 624 nonzero real test vectors. The proof treats arbitrary complex inputs.
- For five alphabet pairs the code builds the embedded reflections, sums the effect matrices, computes all four tables and conditional probabilities, and counts common assignments.
- For the binary constructions at sizes 2 by 9 and 2 by 10 it clears the square roots in the outer products and checks the full Gram matrix, table normalizations, support change and lack of extensions using integers.

These are independent checks of the explicit examples. The general statements and exclusions of smaller sizes are analytic. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
