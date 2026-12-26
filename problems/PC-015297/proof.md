# Counting a high-acceptance space compressible in an unknown circuit basis

Write $P_x=1_{[x,1]}(A)$ and $D_x=\mathrm{Tr}(P_x)$. Let $0<\epsilon\le 1/2$ and put $\theta=\epsilon/100$. Fix a polynomial description budget over a finite universal gate alphabet for $n$-qubit basis changes and a polynomial $L\ge1$. The following promise suffices for the requested approximation with just a **QCMA** decision oracle (hence a QMA oracle).

For some circuit $V$ within budget and some set $S$ of at most $L D_a$ strings,
\[
 \sum_{i\in S}\langle i| V^\dagger P_a V |i\rangle
       \ge (1-\theta)D_a. \tag{1}
\]
Neither $V$ nor $S$ is supplied. $S$ can lack an efficient membership test. The verifier can be noncommuting, $D_a$ can be exponential, and no basis vector need be an accepting eigenvector. The assumption concerns total captured mass and not a list of individual eigenvectors.

## A pair of ordinary sets for each basis

Use witness-preserving spectral amplification to form an acceptance operator $B$ satisfying
\[
 (1-\nu)P_a\preceq B\preceq P_b+\nu I,\qquad
 \nu=\theta/2^n .
\]
For example phase-detect the product of reflections about the initialized subspace and the pulled-back accepting subspace. On an eigenvector of eigenvalue $\lambda$ its two phases have cosines $2\lambda-1$ (using both positive-subspace reflections). Test the estimated cosine against $a+b-1$ and take a majority to exponential accuracy. The invariant two-plane decomposition makes the acceptance operator diagonal in the witness eigenbasis, including the one-dimensional endpoint cases. Inverse polynomial phase precision and polynomial repetitions suffice. Known gate approximation errors can be absorbed by first targeting half the slack.

Let $p_i=\langle i|V^\dagger B V|i\rangle$ and take integer $M\ge 4L/\theta$ of polynomial size. For $1\le j\le M$ define inner and outer sets of pairs by
\[
 Y_V:\ j\le Mp_i-\theta,\qquad Z_V:\ j\le Mp_i+\theta .
\]
For a good basis, $|Y_V|\ge (1-3\theta)M D_a$, since rounding on $S$ costs at most $(1+\theta)|S|$ and the captured amplified mass is at least $(1-\nu)(1-\theta)D_a$. For **every** basis
\[
 |Z_V|\le M(D_b+\theta)/(1-\theta).
\]
Indeed $j-\theta\ge(1-\theta)j$ for $j\ge1$. Thus a uniform additive tolerance on the membership test does not cause an additive counting error proportional to the ambient dimension.

## One oracle query per trial size

For $1\le K\le2^n$ distinguish $D_a\ge K$ from $D_b\le(1-10\theta)K$. Pick integer $l$ with $\mu=MK/2^l\in(\theta/2,\theta]$. Use independent random affine binary hashes into $l$ bits on fixed-length encodings of the pairs. For a fixed set of size $u$, with $x=u/2^l$, the probability of hitting the zero bucket lies between $x/(1+x)$ and $x$, by the second-moment inequality and pairwise independence.

In the first case the good inner set hits with probability at least $(1-4\theta)\mu$. In the second case every outer set hits with probability at most $(1-7\theta)\mu$ since $K\ge1$. Draw a batch of $T$ hashes. If circuit descriptions have at most $s$ bits, taking
\[
 T\ge 8(s+1+\log(8/\delta))/(\theta\mu)^2
\]
makes all inner and outer empirical hit frequencies simultaneously accurate to $\theta\mu/2$ with probability at least $1-\delta$ by Hoeffding and a union bound (pad to a fixed encoding). This includes a circuit selected after seeing the batch.

Ask the decision oracle for a **single** description $V$ and a list of distinct hit positions covering at least fraction $(1-5\theta)\mu$ of the batch, each with one pair hashing to zero. The verifier checks syntax and hashes and estimates each reported $p_i$ independently to error less than $\theta/(2M)$ with individual failure at most $1/(10T)$ by preparing $V|i\rangle$ and running the amplified test repeatedly. Accept if all estimated values pass $Mp_i\ge j$ with estimates substituted. A list of inner hits succeeds with probability at least $0.9$. In the second case any long enough list includes an entry outside its chosen outer set, so acceptance is at most $0.1$. Measuring the proof immediately enforces the classical format. No oracle calls are nested in this verifier.

## Output and scope

Use a geometric grid starting at one with ratio $1+\theta$ up to $2^n$. Allocate total batch failure below $1/10$ by a union bound. Return the largest accepted grid value, or zero if none. Even adversarial answers in promise gaps give a value at least $D_a/(1+\theta)$ when $D_a>0$, and at most $D_b/(1-10\theta)$, within the required interval. Rational grid values have polynomial bit length. If $D_b=0$ every trial is forced negative.

For example an unknown circuit block decomposition into blocks of size at most $L$ suffices: include all blocks meeting the high space. Even arbitrary rotations within an exponentially large support of size $O(D_a)$ are harmless. For $D_a=1$ the promise allows polynomially many coordinates carrying nearly all mass in one short basis. The argument does not provide such compression for general subspaces. In particular it does not evade the unrestricted reflection-oracle lower bound.
