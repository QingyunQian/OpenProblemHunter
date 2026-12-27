# Checks

1. **Direction.** Periodization can only lower the value at zero and increase the integral objective after rescaling. Thus the discrete maximum is an upper bound for $`U`$, giving a lower bound for $`r_*`$. The lift and the dilation cost give the reverse bound.
2. **Sign.** At even side length the removed middle coordinate is at distance at least $`R`$. Every surviving lattice point is the shortest representative in its class. The window is nonnegative and at most one, so it costs mass only where the signed value is positive. The interpolation uses a tent with nonnegative values. The compact smoothing radius is taken to zero only after the sign radius has been enlarged.
3. **Fourier positivity.** The rational program permits a small negative slack. Adding the specified atom yields true nonnegativity before taking the trigonometric polynomial. The whole polynomial is nonnegative because the window is an autocorrelation and the group spectral weights are nonnegative. The smoothing kernel is also an autocorrelation.
4. **Scale.** The tent has integral one in lattice units, and interpolation divides its integral by $`R^d`$. A function of radius $`s`$ and central value one is rescaled by $`x\mapsto sx`$ to enforce radius one. The integral is then divided by $`s^d`$.
5. **Error.** The rate is for fixed $`d`$ and growing $`R,m/R`$. The proof controls the suprema without any compactness assumption on finite LP optimizers. The series tail follows by reciprocation using the positive cube trial.

## Rational code

Run `python3 cosine.py`. The sample cases use the symmetry under signed coordinate permutations. This is valid also for rounded cosines because the scalar coefficients depend only on the residue of the dot product and are even. Averaging over the group preserves feasibility and objective. Each Fourier row is evaluated once per orbit, with all elements of each variable orbit in its coefficient.

For general $`m`$ the program uses Machin's formula with alternating series bounds for the arctangents, taking absolute error at most one tenth of the indicated cosine tolerance for $`\pi`$. Arguments are reduced to $`[0,\pi]`$ up to this approximation, so that the input error in cosine is at most the same. The omitted Taylor tail is bounded by its first term once terms decrease, and dyadic rounding costs at most another quarter tolerance. These choices implement the allowed approximations in (1) and need not give the same coefficients as the optional nearest-multiple convention. For $`m=2,3,4,6`$ the table is rational exactly, so zero relaxation is allowed.

The example program recomputes primal feasibility, dual feasibility and equality of rational objective values from the original matrices. It adds a separate enclosure using the mass of the triangular-window lift and rounds $`\sqrt d`$ upwards. In particular the one-dimensional test gives $`U=1`$ exactly, and the $`d=4,R=3,m=6`$ exact group optimum in this normalization is $`80/123`$. The tests exercise the implementation. Equations (1)–(9) provide the proof independently of those tests.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
