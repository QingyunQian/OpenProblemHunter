# Exact maximin information fraction for simultaneous three-axis homodyne collection

Sharing scattered-light modes between continuous displacement records of the same Lorenz–Mie sphere.

For any complex displacement derivative matrix and recoil metric I give an exact semidefinite program, a dual trace-norm formula and a passive mode construction attaining the optimum worst-direction homodyne information. Incompatible axes can cost a factor of two even at complete collection. Simultaneous ground-state cooling still requires optical data and a feedback experiment.

## Model

Whiten three real displacements by a positive reference Fisher matrix (e.g. the full scattering information used for recoil calibration). After optical collection and known losses let $D$ be the complex matrix of coherent-field derivatives in these coordinates. Only the span of the three columns is needed. Use vacuum quadrature variance $1/2$ and quadrature mean $\sqrt2\Re\alpha$. The design allows passive mixing, vacuum auxiliaries and a real homodyne record at each output. It covers coherent scattering linearized about equilibrium with arbitrary multipole amplitudes.

Let $U$ be the output isometry on the collected span. The real Fisher matrix is

$$F=4\Re(UD)^T\Re(UD)=2\Re(D^\dagger D+D^T S D),\qquad S=U^T U.$$

Here the first transpose acts on the real matrix. Exactly the complex symmetric contractions occur. Necessity follows from isometry. Conversely factor $S=V^T\operatorname{diag}(s_i)V$ by unitary Takagi factorization. Stack $\operatorname{diag}\sqrt{(1+s_i)/2}$ above $i\operatorname{diag}\sqrt{(1-s_i)/2}$ and multiply on the right by $V$. Completing these orthonormal columns to a unitary gives physical mixing. Local oscillator phases are absorbed into its rows.

## Exact joint optimum

Maximize $t$ subject to $F\succeq tI$, $S=S^T$ and the block matrix with identity diagonal and upper off-diagonal block $S$, lower block $S^\dagger$, positive semidefinite. These are real-linear matrix inequalities after realification. Equivalently,

$$t_*=\min_{Y=Y^T\succeq0,\ {\rm tr}Y=1}\left(2\,{\rm tr}(Y\Re D^\dagger D)+2\|D Y D^T\|_*\right),$$

where $Y$ is real and the star denotes sum of singular values. Indeed the smallest eigenvalue minimizes the trace pairing over this compact convex set. Exchange min and max by the bilinear minimax theorem. The inner pairing maximizes $\Re{\rm tr}(S D Y D^T)$ over symmetric contractions. The trace norm bounds it and the Takagi basis of the symmetric product gives an attaining symmetric unitary by conjugating the phases. This also supplies analytical upper certificates without optimizing physical beam splitters.

Choosing $S=0$ guarantees half the full collected Fisher matrix. In the two-complex-mode example $D=\tfrac12[(1,i,0),(0,0,1)]$ written by rows, each axis alone has unit information. For $Y=\operatorname{diag}(1/2,1/2,0)$ the symmetric product vanishes. Thus $t_*=1/2$ exactly. The single-axis efficiencies cannot all be used simultaneously.

## Interface to cooling

For a stipulated rotating-frame scalar quadrature model with diffusion $D_0(1+\xi)$ and observation gain $\sqrt{4D_0\eta}$ in unit white noise, the steady filtering variance solves $4D_0\eta P^2=D_0(1+\xi)$. For two equally controlled quadratures the occupation floor in the ideal zero-delay mean-cancellation limit is $P-1/2$. Sub-unity occupation then requires $\eta>(1+\xi)/9$. In this model with common normalized excess diffusion the joint information bound can be used as a design test after whitening the records. If recoil and imprecision are correlated, modes overlap dynamically or control power is finite, the full filtering and actuation model must replace that illustration. No radius interval is inferred without measuring or computing the actual complex scattering derivatives.

## Sources

[Physics Commons PC-7330](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7330) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/a851eff66c1b9560eb593a9d3864fe82782ea6aa/data/commons/p/366.json)

Background abstract — Quantum theory of light interaction with a Lorenz-Mie particle: Optical detection and three-dimensional ground-state cooling (https://arxiv.org/abs/2212.04838)
