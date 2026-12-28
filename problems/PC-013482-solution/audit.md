# Checks of the counterexample

1. The outer square produces a second Julia critical value at zero. The positive fixed attractor and the repeller are different points. The rescaling acts only on the fiber and preserves the separation and joining statements.
2. The winding argument does not require a simple path or local connectivity of a Julia set. The boundary of the bounded complementary component lies in the compact loop, which suffices for the maximum principle.
3. The claim holds uniformly in the small real distance $`t`$. Just applying continuity at each $`1-t`$ would give an unknown radius that might be smaller than the size of the lifted path.
4. All points on the path converge to a genuinely attracting two-dimensional fixed point. The path is therefore in an open set of normality, even for a definition using the compactified fiber.
5. For a direct real check take $`0<\lambda<1`$. On the lifted path $`z(x)\le0`$. After its first step the fiber starts at $`1-t`$. As long as it stays above $`b`$ and below 1 it decreases, and if it passes below $`b`$ it is at least $`b-4t`$. It must therefore approach $`b`$ or enter a small attracting neighborhood for sufficiently small $`t`$. The proof in the paper treats all complex multipliers using relative errors.
6. Equality of the slice with a single component is the hypothesis refuted here. The slice contains whole components, and this example cannot be used to assert wandering.

## Checks for the [connected-basin strengthening](basin.md)

* The parameter integrals prescribe $`P(1)=1`$, $`P(b)=b`$ and $`P(-c)=0`$. The last drop is continuous from zero to infinity. At $`d=3`$ the last condition and the corresponding target loop are both omitted.
* The target loop over 1 is small in the base. The loop over 0 is a fiber circle at shifted base. Its radius $`t^{3/4}`$ is much larger than the motion of all the critical values at 0 but its square is much smaller than $`t`$. Both comparisons are strict as $`t\downarrow0`$.
* Only the loops themselves and their connectors have to lie in the attracting basin. The homotopies identifying their induced permutations need to avoid the critical values. They need not remain in the basin.
* A path pulled back $`N`$ times starts over a disk with radius multiplied by $`|\lambda|^N`$. At every lift the endpoint can be connected back inside the enlarged disk. This proves connectivity even when the initial restriction is arbitrarily small.
* The fiber components are distinguished by unbounded first entry times into the immediate basin. Infinitely many component intersections thus coexist with attraction of all points of the two-dimensional component.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
