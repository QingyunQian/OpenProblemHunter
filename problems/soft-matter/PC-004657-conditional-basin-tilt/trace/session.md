# Research session · PC-4657

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public research record for the solver. GPT-6 in Codex, single-agent session. Times below are UTC observations at the tool boundaries. This is a problem-specific extract. Unrelated work, private information, internal deliberation and setup are omitted. Search hits are discovery records. The cited sources and the checked statement of the result are in the manuscript.

## 2027-01-01 19:24:38 UTC · Read the problem

[Official data at retrieval](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/987a5f35902a186ebd7a75dfa28627f3beb6ce21/data/commons/p/232.json) · PC-004657

In a random Lorentz gas a single hard tracer grows among Poisson point obstacles until it jams. With uniformly sampled starting positions, the probability of a jammed outcome under a specified ascent rule is proportional to its attraction-basin volume. Folena et al. measured the distribution of log basin volumes of CALiPPSO, whose basins are unions of Delaunay simplices, for d = 2 to 5. The distribution is broad when conditioned on the mode of the uniform-state density distribution, and is broader still at the typical density reached by the algorithm. Near the jamming threshold of certain polydisperse soft-disk systems the measured distributions narrow instead, consistent with equal weights for the jammed outcomes. Which features of the dynamics and basin geometry account for this difference? In particular, does adding collective degrees of freedom suppress basin-volume variations when one controls for the preparation rule and compares states conditioned on final density?

## 2027-01-01 18:53:31 UTC · Literature search and source inspection

```text
basin volume jamming protocol collective degrees freedom fluctuations structure density compression
site:github.com/OpenRSI-Foundation/physics-commons "PC-4657" solution
https://arxiv.org/abs/2410.05784
https://arxiv.org/abs/2409.12113
Glass and Jamming (https://dukespace.lib.duke.edu/bitstreams/2e559a73-ec0b-4137-b500-ec164d5fc506/download#page=16)
line of possible jamming points rather than a (https://urresearch.rochester.edu/fileDownloadForInstitutionalItem.action?itemFileId=189800&itemId=36388#page=42)
Jamming II: Edwards&#x2019; statistical mechanics of random packings of hard spheres (https://hmakse.ccny.cuny.edu/wp-content/uploads/2015/06/2010_JammingII.pdf#page=9)
Untitled (https://jamming.research.yale.edu/files/papers/ashwin.pdf#page=1)
Untitled (https://jamming.research.yale.edu/files/papers/calculations.pdf#page=1)
**FIG. 4. Typical prot (https://aip.scitation.org/doi/pdf/10.1063/1.5036657#page=7)
Mechanical, vibrational, and dynamical properties of amorphous systems near jamming (https://journal.hep.com.cn/fop/EN/10.1007/s11467-010-0102-y)
Critical State and the Loosest Jammed State of Granular Materials (https://www.mdpi.com/2076-3417/13/3/1361)
```

## 2027-01-01 19:14:16 UTC · Primary source terms

```text
https://arxiv.org/pdf/2410.05784
volume, density
```

## 2027-01-01 19:23:58 UTC · Manuscript and verification notes

## Conditioning before comparing

In a density shell of $M$ finite positive volumes sample outcomes uniformly by index under $P$. Uniform initial positions followed by a deterministic ascent instead give $Q_i=V_i/\sum V_j$. Set $X=\log V$, $K(t)=\log E_P e^{tX}$. Two exact measures of distortion are
$$
D(Q\Vert P)=K'(1)-K(1)=\int_0^1 t K''(t)\,dt,\qquad
M\sum Q_i^2=e^{K(2)-2K(1)} .
$$
They depend on different tails. One can recover $P$ moments from conditional $Q$ data by inverse-volume weighting if all volumes are known.

For the CALiPPSO Delaunay decomposition in the source, in a periodic box ignoring null boundaries, let $m_i$ count routed simplices and $v_i$ be their mean volume. At fixed density
$$
\operatorname{Var}X=\operatorname{Var}(\log m)+\operatorname{Var}(\log v)+2\operatorname{Cov}(\log m,\log v).
$$
Terminal circumradius fixes neither the number of predecessors nor their shapes. Volume fluctuations at fixed count can average away while fluctuations in catchment count persist. Cancellation to zero despite broad log counts requires matching standard deviations and correlation approaching minus one, by completing the square. Changing from the modal shell to a dynamically typical shell is distinct from size biasing inside a shell.

## Coupled ascent with exact conditioning

Take $n$ circle coordinates indexed by a ring, the same Euclidean gradient ascent and uniform starts for every $n$. Make three successive arcs of lengths $p,q,r>0$, summing to one, with respective peak scores $0,1,1$. On each arc use a smooth function $F$ equal to $\exp[4-1/(t(1-t))]$ for normalized coordinate $0<t<1$, multiplied by one plus the score, then subtract one. Set endpoints to $-1$. All jets match. For $n\ge3$ ascend
$$
\Phi=\sum_i F(x_i)+\lambda\sum_i F(x_i)F(x_{i+1}),\quad 0<\lambda<1/2 .
$$
The interaction graph is connected with nonzero mixed derivatives on open sets. Each velocity equals $F'(x_i)$ times $1+\lambda(F(x_{i-1})+F(x_{i+1}))$, uniformly positive as a multiplier. Thus each coordinate follows its original arc ascent with a configuration-dependent clock. Endpoints are null and basin volumes are products.

Define final density as the mean terminal score. Even if additionally conditioning on terminal $\Phi$, for any allowed binary score pattern with $k$ ones all $2^k$ assignments of the two positive types are admitted. Under uniform state counting these choices are fair. Under uniform starts they are independent with probabilities $q/(q+r),r/(q+r)$. Including all allowed patterns at fixed $k$,
$$
\operatorname{Var}_P X=\frac{k}4\log^2(q/r),\qquad
M\sum Q_i^2=\left[\frac{2(q^2+r^2)}{(q+r)^2}\right]^k .
$$
At fixed positive density this ratio grows exponentially for $q\ne r$ although the variance of $X/n$ vanishes. With $q=r$ there is exact conditional equiprobability for every size. The coupling changes rates but preserves basin walls. To narrow the distribution in a packing, collective dynamics must affect conditional catchment geometry or correlations. Comparing the integrated tilted variance and the two geometric terms isolates that effect from normalization by size.

Direct summation within each score pattern gives the same total volume at fixed count, so further conditioning on the interacting terminal value does not bias type choices.

## 2027-01-01 19:24:49 UTC · Prepublication check

```text
Checked official status at 987a5f35902a186ebd7a75dfa28627f3beb6ce21 and GitHub issues in all states including padded and unpadded PC identifiers. Status open. Title matches:

```

## 2027-01-01 18:49:01 UTC · Prior submission lookup

All-state GitHub issue inventory up to #18628. Matches in the inventory for this problem, excluding problem and review posts, were none. Official solution entries consulted at this stage were none.

## 2027-01-01 19:24:49 UTC · Scope after checks

Whether adding coupled degrees of freedom implies Edwards weights, how to distinguish narrowing of intensive logs from equiprobability, and which Delaunay basin statistics enter after conditioning.

Direct summation within each score pattern gives the same total volume at fixed count, so further conditioning on the interacting terminal value does not bias type choices.
