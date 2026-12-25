# PC-1789 · 25 December 2026 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/6666#issuecomment-8052196790) · [Revised proof](proof.md) · [New test](revision_check.py) · [Output](revision_output.txt)

Parity and the unbroken shifted reflection explain the termwise cancellations for the explicit profiles. The general existence question without a surviving selection rule, and the structural comparison with interacting examples, remain open.

### The parity counterexample

Use a ball centered on the parity origin. Choose a nonconstant smooth radial real bump $`g`$ of nonzero integral. Take $`B`$ from the normalized Laplacian of $`g`$, and $`C`$ from the normalized first spatial derivative of $`g`$. These have zero integral, opposite parity and nonzero finite covariance norms. The covariance is invariant under spatial inversion, so they are orthogonal. Take $`D`$ from $`g/\int g`$ after subtracting its projection onto the $`B`$ profile. It is even, has integral one and is orthogonal to $`B,C`$.

Both spatial inversion and the reflection about the mean field $`v`$ preserve $`\omega_v`$. With $`B,D`$ even and $`C`$ odd, spatial inversion forces the means of $`DB^kC`$ and $`bB^{k+1}C`$ to vanish. Shifted reflection sends $`B,C`$ to their negatives and forces the mean of $`cB^k C^2`$ to vanish for odd $`k`$. These termwise rules explain the zero mean fully. The third moment remains $`18vbc(3k)!!`$. This example, due to the reviewer, invalidates the inference from the third moment to the absence of selection rules.

### Even the entire hierarchy of higher odd moments is insufficient

Let $`p\ge3`$ be odd. Expand $`(D+bB+cC)^p B^{kp} C^p`$ in powers $`i,j,l`$ of $`D,bB,cC`$. Independence gives the exact expectation

```math
\sum_{i+j+l=p}\frac{p!}{i!\,j!\,l!}\,\mathbb E[D^i] b^j c^l\,\mathbb E[B^{kp+j}]\,\mathbb E[C^{p+l}].
```

Nonzero terms require $`j,l`$ odd and therefore $`i`$ odd. The odd moments of a Gaussian of mean $`v\ne0`$ have the sign of $`v`$ by expansion around its centered variable. Consequently every surviving term has the same sign, that of $`vbc`$, and $`(p-2,1,1)`$ always survives. For $`p=1`$ there is no such term. Hence even knowing the full higher odd hierarchy has one nonzero sign would not diagnose the absence of separate parity rules. This conclusion is restricted to the imposed Gaussian construction.
