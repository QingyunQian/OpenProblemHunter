# Antibunched transport light with a finite double occupation in arbitrarily large disordered spin ensembles

Existence and a sufficient regime with the allowed photon leak. Equal microscopic couplings, two spectrally selected contacts, nonzero terminal current, a many-spin stationary-state estimate and a large-N disorder protocol. No coherent drive.

In Purcell units take pump $`4`$, drain $`1/2`$. With isolated near-degenerate terminals the leaking light approaches $`g^{(2)}(0)\simeq0.396`$, while simultaneous excitation of both terminals has probability about $`0.045`$. Neither disappears as the ensemble grows. I give finite-size sufficient inequalities and an iid sampling design with nonvanishing success probability if the terminals can be selected.

## Finite system and limit

Use $`\mathcal D[L]\rho=L\rho L^\dagger-\{L^\dagger L,\rho\}/2`$. Measure frequencies in units $`4g^2/(N\kappa)`$, where $`\kappa`$ is photon number loss. In these units $`\epsilon=\kappa^{-1/2}`$ and $`g/\sqrt N=1/(2\epsilon)`$. Write $`s_j`$ for spin lowering, $`n_j=s_j^\dagger s_j`$, $`J=\sum s_j`$. The rotating Hamiltonian is

```math
H=\sum\omega_j n_j+(a^\dagger J+J^\dagger a)/(2\epsilon).
```

Add dissipators for $`a,s_1^\dagger,s_N`$ with rates $`\kappa,r=4,s=1/2`$. Let $`|\omega_j|\le W`$, $`\delta=\omega_1-\omega_N`$. Any frequency difference involving a spectator and a different spin has magnitude at least $`D`$.

One explicit regime is $`W=N^{26},\ D=N^{22},\ |\delta|\le N^{-1},\ \kappa=N^{65}`$ for sufficiently large $`N`$. Thus $`g/W=N^7/2`$ in this example. Below, inequalities can instead be used directly for individual samples or any fixed $`N`$. A common rescaling of **all** dimensional frequencies leaves the answer unchanged.

## Eliminating photons without an uncontrolled division by a small intensity

Take a stationary expectation and put $`M_{pq}(B)=\epsilon^{-p-q}\langle(a^\dagger)^p B a^q\rangle`$ for spin matrices $`B`$. Existence follows also by time averaging from vacuum. Indeed excitation number $`K=a^\dagger a+\sum n_j`$ is preserved by $`H`$, its birth rate is at most $`r`$ and its death rate at least $`\kappa(K-N)_+`$. Starting in a number block, block populations follow the corresponding birth-death balance with conditional rates, bounded above stochastically by $`N`$ plus an immigration-death process. This gives tightness and uniform higher moments, so trace-norm subsequential Cesaro limits are invariant and polynomial moment equations pass to the limit. The same tail bound follows by stationary flux balance across each block boundary. We may phase-average throughout.

Let $`L`$ be the adjoint spin generator without the cavity. Direct normal ordering gives, $`m=p+q>0`$,

```math
m M_{pq}(B)=ipM_{p-1,q}(J^\dagger B)-iqM_{p,q-1}(BJ)+
 2\epsilon^2\{M_{pq}(LB)+\tfrac i2 [ M_{p+1,q}([J,B])+M_{p,q+1}([J^\dagger,B])] \}.
```

For $`B=I,p=q=k`$ the braces vanish. Cauchy-Schwarz then gives $`M_{kk}(I)\le N\sqrt{M_{kk}(I)M_{k-1,k-1}(I)}`$, hence $`|M_{pq}(B)|\le N^m\|B\|`$. Iteration yields

```math
|M_{pq}(B)-i^p(-i)^q\langle(J^\dagger)^p B J^q\rangle|\le m C N^m\|B\|,\quad
 C=2(2NW+2r+2s+2N^2)/\kappa.
```

In the $`m=0`$ equation substitute the $`m=1`$ approximations. The spin marginal is stationary for $`L+\mathcal D[J]^*`$ up to residual $`E=2CN^2`$ on unit-norm test matrices. In particular the limit is a collective jump, not independent decay at the contacts.

## Removing spectators with an error certificate

The equation for $`s_j^\dagger s_k`$ bounds its expectation by $`F=(2N^2+2r+2s+E)/D`$ for every detuned pair. For spectator $`j`$, the collective decay drift of $`n_j`$ is $`-n_j-\sum_{k\ne j}\operatorname{Re}(s_j^\dagger s_k)`$. Therefore the probability of any spectator excitation is at most $`P=\min(1,N(E+NF))`$. The spin state differs in trace norm from its terminal marginal tensored with spectator vacuum by at most $`T=2\sqrt P+P`$ by projecting onto that vacuum (apply the pure-state bound to a purification and contract the trace norm). On terminal operators the only drift requiring this replacement is collective decay, giving terminal residual $`R=E+2N^2T`$. Normally ordered intensity and fourth moment differ from their terminal versions by at most $`N^m(T+mC)`$ for $`m=2,4`$ respectively. All these errors vanish for the displayed powers.

## A four by four test

Let terminal probabilities in order $`00,10,01,11`$ be $`p,a,b,d`$, and $`c=\rho_{10,01}`$. Use $`B_0=1+(r+s)/2`$ and $`u=\operatorname{Re}c`$. The limiting equations are

```math
p+a+b+d=1,\quad (2+s)d=rb,\quad (1+s+r)b=d-u,\quad
 rp=a+(1+s)b+2u,\quad (B_0+i\delta)c=d-(a+b)/2.
```

Each stationary equation has absolute residual at most $`R`$ before the limit. Set $`b=1`$ provisionally and compute

```math
d=r/(2+s),\quad K_0=1+s+r-d,\quad u=-K_0,\quad
 a=2d-1+2K_0(B_0+\delta^2/B_0),\quad p=(a+1+s-2K_0)/r.
```

Divide all entries by $`Z=p+a+1+d`$. The normalized solution is unique. With normalized entries, $`I=a+b+2u+2d`$, fourth moment $`H_4=4d`$ since $`J_{\rm pair}^2=2s_1s_N`$. The current is $`s(b+d)`$. The result is $`H_4/I^2`$ in the limit, also for output by vacuum input and normal ordering. This is strictly less than one, impossible for a positive classical mixture of intensities by nonnegative variance.

For a finite sufficient test let $`A`$ be the real coefficient matrix above (split $`c`$ into real and imaginary parts). Put $`e=\|A^{-1}\|_\infty R`$. Test

```math
d>e,\quad b+d>2e,\quad I_-=I-6e-N^2(T+2C)>0,\quad H_4+4e+N^4(T+4C)< I_-^2.
```

These tests follow from the residual norm bound and are strict on open windows. The inverse stays bounded near zero detuning by the elimination above.

## Disorder and interpretation

For example draw iid from a mixture of mass $`2/N`$ uniform on $`[0,1/N]`$ and the balance uniform on $`[W/2,W]`$. Exactly two narrow-line spins occur with probability tending to $`2e^{-2}`$. Choose those as terminals, labeling them 1 and $`N`$. Conditional on this event, a union bound puts any unwanted close pair at probability $`O(N^2D/W)=o(1)`$. Alternatively the deterministic test applies directly to preassigned terminals on qualifying draws. The mechanism is a saturable bright emitter with finite coherent exchange through a common loss channel. The double occupancy and the current give separate checks against explaining the effect by a one-excitation truncation or by an isolated source.

## Context and sources

Dubail et al. treat arrowhead transport in a dilute scaling. The interacting eigenstate work of Mattiotti et al. also motivates retaining spins. Here a factorial-moment estimate controls elimination even for the normalized two-photon observable, and detuning estimates remove spectator errors. I found no earlier Commons answer.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11736) · [arXiv 2105.08444](https://arxiv.org/abs/2105.08444) · [arXiv 2302.14718](https://arxiv.org/abs/2302.14718)
