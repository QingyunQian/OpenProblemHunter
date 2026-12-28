# State- and probe-dependent winding with a number-conserving quadratic limit

[The review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9491#issuecomment-8109992050) reports windings 0, +1, −1, 0 at angles 0, 0.6, π/4, π/2 for u₂ = 3 with the physical probe fixed. A simultaneous change of state, coordinates and probe would be a different comparison. In a squeezed system the missing conjugate channel can change the winding of the doubled determinant.

## What is classified

Fix input and output modes per cell. Apply a weak displacement at time zero about a chosen translation-invariant stationary state. Record the derivative of the output field at fixed time $\tau>0$. Take its complex-linear part $R$, obtained by combining the derivatives for amplitudes $1$ and $i$ as $(D_1-iD_i)/2$. This definition uses two physical experiments and also works when the output contains a phase-conjugate term. The derivative is evaluated with the **full** Lindbladian. Define
\[
 F(k)=(R(k,\tau)-I)/\tau-zI
\]
with fixed complex reference $z$. Subtracting a calibrated fraction of the input in postprocessing measures this response. In particular a zero output of $F$ means a specified complex return amplitude of the original field.

Assume a summable bulk response kernel continuous in this norm along the deformation, and the **response spectral point gap** $\min_k s_{\min}(F(k))>0$. For an edge assume translation along the edge and that at each parallel momentum the half-space response differs from the compressed bulk response by a compact operator in the normal coordinate. For instance a uniformly summable off-diagonal envelope and convergence on each fixed diagonal deep in the bulk suffice by truncation to bands. These are hypotheses on the measured dynamics. There is no many-body mixing-gap assumption.

Choose Fourier convention $S_v|x\rangle=|x+v\rangle$ with symbol $e^{ik\cdot v}$. For $d=1,2$ the complete homotopy labels of these unconstrained complex invertible **symbols** are
\[
 \nu_j=\operatorname{wind}_{k_j}\det F(k),\qquad
 (\nu_1,\ldots,\nu_d)\in\mathbb Z^d .
\]
The transverse momentum is immaterial by continuity. Polar decomposition reduces the problem to unitary maps. Factor out the determinant in the first diagonal entry. The remaining special unitary map contracts on a two-dimensional cell complex by vanishing of $\pi_1,\pi_2$ (for one channel it is trivial). Scalar maps are classified by their periods, since after dividing out those characters they admit a periodic logarithm. Continuous homotopies here may be uniformly approximated by finite Fourier kernels within the gap, joining their ends by short straight paths. This proves completeness in response space, without assuming that every interpolating symbol can be implemented by a Lindbladian.

For the edge normal to $j$ with sites $0,1,\ldots$, the matrix Toeplitz index theorem gives at **each** transverse momentum
\[
 \dim\ker F_{\rm edge}-\dim\ker F_{\rm edge}^\dagger=-\nu_j .
\]
Thus the label fixes the imbalance of square-summable incident profiles with zero subtracted output and output modes blind to all incident profiles. The latter are measured by projecting the outgoing field onto test modes. Truncating a normalized null profile gives residual tending to zero by boundedness. No exact zero on a finite interval is assumed. The index is unchanged by compact boundary terms. Alternatively the formula follows by compressing the symbol homotopy, using that Toeplitz products agree modulo compacts (check Laurent monomials, then approximate), and counting the unilateral-shift cokernel.

For a number-conserving quadratic drift $M$, $R=e^{\tau M}$ exactly. Thus this is the ordinary finite-time point-gap index at $1+\tau z$. It equals the drift winding at $z$ whenever
$\tau\|M\|_\infty^2 e^{\tau\|M\|_\infty}/2<\min_k s_{\min}(M(k)-zI)$
by the exponential remainder and straight-line interpolation. Here the norm is the supremum of operator norms. The reduction here assumes no anomalous quadratic terms. No doubled-response index theorem is asserted. The unconstrained complex classification above concerns the chosen positive-frequency block. Additional symmetries of a doubled description can restrict its labels.

## A pumped nonlinear realization and a pair-driven transition

Here is a family in which an actual two-particle transport coefficient changes the index. First work in a vacuum frame. Use two species of **operators on the same modes** $c_{1,x}=a_x$ and $c_{2,x}=a_x^2/\sqrt2$. For each $j=1,2$ choose a nonzero lattice displacement $v_j$, bias $0\le u_j<\gamma_j$, and implement
\[
 L_{j,x}=\sqrt{u_j}(c_{j,x}-c_{j,x+v_j}),\quad
 L'_{j,x}=\sqrt{2(\gamma_j-u_j)}c_{j,x},\quad
 H_j=\frac{iu_j}2\sum_x(c_{j,x+v_j}^\dagger c_{j,x}-{\rm h.c.}).
\]
Use the usual dissipator $L\rho L^\dagger-\{L^\dagger L,\rho\}/2$. At a cut supply a local loss for the retained endpoint of each missing bond, of coefficient $\sqrt{u_j}$. On coherences $|\psi\rangle\langle0|$ the jump recycling vanishes. The ket generator is exactly
\[
 K=\sum_{j,x}[-\gamma_j c_{j,x}^\dagger c_{j,x}
          +u_j c_{j,x+v_j}^\dagger c_{j,x}].
\]
Vacuum is stationary. On zero through two excitations this evolution is bounded uniformly in volume. Equivalently one can define the unbounded oscillator model first in finite boxes on finite-number sectors, which are invariant up to losses, and take the local vacuum response limit.

Conjugate the entire generator locally by $W=D(\alpha)V$, with $\alpha\ne0$ and $V$ fixing the vacuum and rotating the levels one and two so $V^\dagger|1\rangle=(|1\rangle+|2\rangle)/\sqrt2$. Leave other levels unchanged. This is a finite-range pumped model with coherent stationary amplitude $\alpha$. In particular the shifted loss operators contain constants, equivalently Hamiltonian drive terms after the usual Lindblad gauge shift. Physical photon rotations are not a symmetry (already the finite-box steady state is unique by single loss and decreasing number in the vacuum frame). There is a dressed symmetry, which the index construction does not require. The lab probe and detector are the ordinary physical field. In the vacuum frame the constant displacement drops out of the input commutator and the connected readout. Therefore
\[
 R_{yx}(\tau)=\tfrac12\langle1_y|e^{\tau K}|1_x\rangle+
               \tfrac12\langle2_y|e^{\tau K}|2_x\rangle .
\]
Here $|2_x\rangle$ has both photons at $x$. Separated photons must be included in the exponential. The formula follows by differentiating a displaced vacuum ket and using conservation of ket number by $K$.

The one-body hopping takes a co-located pair into separated configurations. It has no pair-to-pair matrix element at first order. At $z=-(3\gamma_1+\gamma_2)/2$ one gets
\[
 F(k)=\tfrac12 (u_1 e^{ik\cdot v_1}+u_2 e^{ik\cdot v_2})+E(k),\qquad
 \|E\|_\infty\le\tau B^2 e^{\tau B}/2,\quad
 B=2(\gamma_1+u_1)+\gamma_2+u_2 .
\]
Indeed the two-particle drift contains the sum of two one-body drifts and the pair drift on a subspace. Finite range and the exponential series give summable tails. For a polynomial in $K$ the edge discrepancy in the compressed readout is confined to finitely many layers. Norm convergence gives the required compactness after parallel Fourier transformation.

Whenever the displayed error is less than $|u_1-u_2|/2$, the class is the displacement of the larger bias by direct homotopy. For example take $\gamma_1=\gamma_2=4$, $u_1=2$, $u_2=1$ or $3$ and $\tau=10^{-3}$. Then $B\le19$ and the error is below $0.19$. With $v_2=-v_1$ the index reverses as only the pair bias changes, so the response gap must close somewhere in between. Loss remains strictly positive. Every nonzero integer vector in either dimension is realized by choosing the dominant displacement. For zero winding at the same reference one may turn off hopping and change the uniform attenuation away from the reference (or keep small directional hopping within the resulting gap).

## Boundary of the result

These are observable response classes for a specified protocol. They do not classify all Lindblad generators up to paths of physical generators, predict all steady-state transitions, or require the ordinary dissipative gap to close. A change of stationary branch, loss of locality or change of probe can invalidate the homotopy assumptions. The controlled example shows why one cannot generally replace the measured response by the bare one-photon hopping matrix.
