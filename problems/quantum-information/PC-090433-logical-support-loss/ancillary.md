# Freezing logical qubits with auxiliary systems requires many large checks after decoding

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This argument addresses a possible way to use a restricted logical action in [PC-90433](https://github.com/OpenRSI-Foundation/physics-commons/issues/3548). The affine-support restriction in [#13542](https://github.com/OpenRSI-Foundation/physics-commons/issues/13542) and its [one-sixth strengthening](sixth.md) force a loss of a positive fraction of the original logical qubits in the indicated cubical construction. The [arbitrary-support theorem](cubic.md) also forces a positive fractional loss without that support restriction. One may ask whether a different stabilizer presentation with extra physical systems can realize such a restricted space while keeping the checks local. The following theorem applies to arbitrary old quantum codes and arbitrary unitary changes of representation, with an explicit condition on the old-site supports of the transformed checks.

## 1. Statement

Let $Q$ be an old distance-$d$ code on $n$ systems, and let $F\subset Q$ have dimension $2^{-c}\dim Q$, with $c\ge0$. Let $K$ be a new qubit stabilizer code of dimension $D$ with any independent generating list of signed Pauli checks. Let $U$ be a unitary from the whole new Hilbert space onto the old physical Hilbert space tensored with an arbitrary auxiliary space $\mathcal A$. No Clifford restriction is made on $U$. Write $P$ for the projector onto $UK$ and $R$ for the projector onto $F\otimes\mathcal A$. Set
$$
                     p=\frac{\operatorname{tr}(PR)}D .
$$
This is the average probability of projecting into the desired space for the maximally mixed encoded state. A transformed check $USU^\dagger$ can act arbitrarily on $\mathcal A$. Its old-site support counts the old systems on which it acts.

**Exact containment.** If $UK\subseteq F\otimes\mathcal A$, then at least $c$ members of **every** independent generating list have transformed old-site support of size at least $d$.

**Approximate containment.** Call the checks of transformed old-site support at most $s$ light, and let $m$ be their number. Let $b$ count the other checks. For $1\le\lambda\le m$ with $\lambda s<d$ and any $0\le h<m$,
$$
            p\ \le\
            \left(1-\frac{h+1}{m}\right)^\lambda+
            \sqrt{2^{b-c}\sum_{j=0}^h\binom mj}.                    \tag{1}
$$
In particular, if the number of checks is $O(n)$, $d=\Omega(n)$, $c=\Omega(n)$, and each transformed check touches only a bounded number of old systems, then $p$ is exponentially small in $n$. The auxiliary space can be arbitrarily entangled with the old systems.

## 2. Proof

It suffices to take $p>0$. Use the two states
$$
       \rho=\frac{RPR}{Dp},\qquad
       \sigma=\frac{P_Q}{\dim Q}\otimes\rho_{\mathcal A},
       \qquad \rho_{\mathcal A}=\operatorname{tr}_{\rm old}\rho.
$$
The first has acceptance probability at least $p$ on $P$, because
$$
       \operatorname{tr}(P\rho)=
         \frac{\operatorname{tr}((PRP)^2)}{Dp}\ge p
$$
by Cauchy–Schwarz on a space of dimension $D$. The second has
$$
               \|\sigma\|_\infty\le\frac{2^{-c}}{Dp},              \tag{2}
$$
since $RPR\le R$ and $\operatorname{tr}_{\rm old}R=(\dim F)I_{\mathcal A}$.

For every observable on fewer than $d$ old sites and arbitrary auxiliaries, the two states have the same expectation. Indeed both are supported on $Q\otimes\mathcal A$ and have the same reduced auxiliary state. Compression to that space sends each such observable to $I_Q\otimes B$ by detection of old-site errors, as follows by expanding the observable in elementary tensors.

Suppose first that $p=1$ and take $s=d-1$. Then $\rho$ passes every light check with certainty. Hence so does $\sigma$, which is supported on their common positive eigenspace. This has dimension $D2^b$, since dropping $b$ independent stabilizer generators increases dimension by that factor, unchanged by conjugating the code. By (2), $1\le2^{b-c}$, proving the exact statement even when the light list is empty.

For (1), choose a uniform subset of $\lambda$ light checks. Its joint acceptance projector acts on at most $\lambda s<d$ old sites. The two states therefore have identical probability of passing that whole subset. The probability for $\rho$ is at least $p$ because every such joint projector contains $P$.

The light checks commute and every assignment of their signs has eigenspace dimension $D2^b$. Indeed each sign assignment gives the same trace of the stabilizer projector by independence. Thus the probability for $\sigma$ of at most $h$ failed light checks is at most $2^{b-c}\sum_{j=0}^h\binom mj/p$ by (2). For any outcome with at least $h+1$ failures, the chosen subset avoids them all with probability at most $(1-(h+1)/m)^\lambda$, by sampling without replacement. Averaging over outcomes and the subset gives
$$
             p\le \left(1-\frac{h+1}{m}\right)^\lambda+
                        \frac{2^{b-c}}p\sum_{j=0}^h\binom mj.
$$
Solving the quadratic and using $\sqrt{u^2+4v}\le u+2\sqrt v$ for $u,v\ge0$ proves (1).

## 3. Consequences for local decoding

More generally let $m+b\le Cn$ and $c-b\ge\delta n$ for fixed positive $C,\delta$. When $m<\delta n/2$, the dimension of $R$ gives the direct bound
$$
                  p\le\frac{(\dim F)(\dim\mathcal A)}{D}
                         \le 2^{m+b-c}<2^{-\delta n/2}.
$$
Here $\dim Q$ is at most the dimension of the old physical Hilbert space, and that whole space with the auxiliaries has dimension $D2^{m+b}$. For $m\ge\delta n/2$, choose a fixed $0<\theta<1/2$ with $C h_2(\theta)<\delta/2$, where $h_2$ is binary entropy. Taking $h=\lfloor\theta m\rfloor$ gives $\sum_{j=0}^h\binom mj\le2^{m h_2(\theta)}$, by weighting the terms in the binomial expansion of $(\theta+(1-\theta))^m$. Hence
$$
           p\le (1-\theta)^\lambda+2^{-\delta n/4}.
$$
If $s$ is bounded and $d=\Omega(n)$, one can take $\lambda=\Omega(n)$. This proves the exponential estimate of Section 1.

For exact containment, let $\Gamma_j$ be the union of old-site supports of the conjugates by $U$ of the one-qubit Pauli operators on new site $j$. If each new site is used in at most $\Delta$ generators, then
$$
                   \Delta\sum_j|\Gamma_j|\ \ge\ cd .                \tag{3}
$$
This follows by summing the transformed support sizes of the independent checks, each at most the sum of $|\Gamma_j|$ over its new-site support. Thus even with arbitrary auxiliaries the aggregate support size must be quadratic when $c,d=\Omega(n)$ and $\Delta$ is bounded.

The quadratic conclusion persists up to a constant factor when $p$ is bounded below by a positive constant, $m+b=O(n)$ and $c,d=\Omega(n)$. Indeed take $s=\lfloor(d-1)/\lambda_0\rfloor$ with a sufficiently large fixed $\lambda_0$. If $b<c/2$, apply the preceding argument with $\delta n$ a lower bound for $c/2$ and choose $\lambda_0$ so $(1-\theta)^{\lambda_0}$ is below half the assumed lower bound on $p$. For large $n$ the case $m<\delta n/2$ is already excluded. Otherwise use $\lambda=\lambda_0$ to get a contradiction. Thus at least $c/2$ independent checks have transformed old-site support greater than $s$, giving $\Delta\sum_j|\Gamma_j|\ge(c/2)(s+1)$.

If a depth-$t$ circuit of disjoint gates of arity at most $a$ per layer implements $U$ and each check has weight at most $w$, each transformed support has size at most $wa^t$. Thus exact containment for $c>0$ needs $wa^t\ge d$. In particular local parity extensions whose parities read bounded numbers of original bits admit a decoding by controlled additions in which a single transformed Pauli involves only boundedly many old sites. The same applies to extra auxiliary-only gates that do not enlarge these supports.

## Scope

These bounds require a specified change of representation with the indicated support sizes and a containment or overlap with the restricted old code. They do not exclude a different code whose logical action is unrelated to the old code under such a map. Isometric encodings into a larger space can be handled when the range constraints are included as checks in the stated full-space description. For auxiliary qubits initialized to a fixed product of one-qubit stabilizer states one can simply include their individual fixing checks.

OpenAI Codex assisted with research, proof development and verification.
