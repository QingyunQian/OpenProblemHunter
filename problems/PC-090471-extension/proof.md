# Four-hop returns lower the sufficient monitoring ratio to 7.08023

[PC-90471](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90471) · [Prior result #4228](https://github.com/OpenRSI-Foundation/physics-commons/issues/4228) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/610963dbb28ee43cac2f3c23165feba5c4c56074/problems/PC-090471-monitored-fermions)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For gamma/J above 7.08023, every interval has uniformly bounded mean entropy at every time for every initial occupation vector in the specified even ring. This improves the sufficient ratio of about 7.13881 in #4251. No necessity or weak-monitoring area law is claimed.

## Argument

We use the marked expansion of #4228, §§1–2, and the two-hop test and exponential integration of [Denis Titov, #4251, §§1–2](https://github.com/DTitovAI/physics-commons-research/blob/7d4680a01c0878e8107f5ec1f7d69f772cc8a64a/pc-90471-marked-returns/proof.md). The additional test uses four-hop spatial returns. The main issue is to pay for overlapping tests simultaneously.

### Path variables

In the normalized occupation diffusion of PC-90471, for a trajectory Slater projector $P$ the entropy of an interval is at most $2\sum_{i\in A,j\notin A}|P_{ij}|$. The cited expansion bounds the expected coherence by a sum over open nonbranching disagreement paths between the two terminal points. For $k$ hops the absolute density is bounded by $J^k2^a\exp(-\gamma\sum_{i=0}^k l_i/2)$, with $l_i$ the lengths of the intervening vertical segments including the two ends, and $a$ the number of time maxima. Vertical interiors at a common site must be disjoint. The expansion sums all unmarked events before taking the absolute value.

Follow the path from segment 0 down to the first hop, ending upwards. Let $t_i$ record a time-direction switch between segments $i-1,i$, and $b_i$ a spatial reversal between hops $i,i+1$. There are $2a+1$ switches, so $2^a\le\prod_{i=1}^{k-1}(\sqrt2)^{t_i}$. Drop the last decay factor and integrate the first $k$ lengths on the orthant, keeping only necessary tests. The absolute Jacobian is one. After extracting $(2J/\gamma)^k$ and rescaling, these lengths start as independent unit exponentials. The first spatial sign and the two bit strings of length $k-1$ specify the choices in this bound.

Set $b_0=0$. For each selected vertex $i$ with $b_i=1$, retain Titov's test
$$l_i\ge t_i l_{i-1}+t_{i+1}l_{i+1}$$
with the final missing term dropped. Indeed segments $i-1,i+1$ lie on the same site and may extend towards each other. Consecutive selected vertices joined by a switch have zero integral. Otherwise the right sides only use free vertices. Subtract them from the selected lengths. The residuals at selected sites are independent unit exponentials, and each free length has independent exponential law of rate $1+m$, with $m$ the number of switched selected neighbors. The total mass factor is $\prod_{\rm free}1/(1+m)$.

### Additional tests and their common cost

Call a selected $i$ with $t_i=t_{i+1}=1$ a center, requiring both flags present. Its two neighbors are free. The four hops $i-1,i,i+1,i+2$, when available, have signs $++--$ or $--++$. The displacement in time from the end of segment $i-2$ to the start of segment $i+2$, oriented along segment $i$, is the nonnegative residual $R_i=l_i-l_{i-1}-l_{i+1}$. Impose a left demand if $i\ge2$ and $t_{i-1}=0$, and a right demand if $i+2\le k-1$ and $t_{i+2}=0$. A left demand requires the four hops to exist, which follows from $i+1\le k-1$. A right demand at $i=1$ lacks a preceding hop, so we **omit it at $i=1$**. For centers with $i\ge2$ we have
$$R_i\ \ge\ {\bf1}_{\rm left}\,l_{i-2}+{\bf1}_{\rm right}\,l_{i+2}.$$
On a demanded side the associated segment points opposite to segment $i$ and thus extends into the gap. One or both encroachments are bounded by the gap by disjointness, even if the other side points away. At the last possible center the right segment may be the discarded terminal length, in which case only its starting point is used. Ties are null.

Replace each demanded selected length by its smaller residual. A demanded vertex cannot itself be a center, since its edge toward the demanding center has switch zero. Thus all center residuals integrate independently given the target variables. A target of $h=1,2$ demands has rate $r\le3-h$ because each demand prevents a switched neighbor on the corresponding side, and a selected residual has rate one. The extra factor at the target is $r/(r+h)\le(2/3)^h$. Hence we may charge $2/3$ per demand even with overlaps.

### Transfer certificate

Use the three types of #4251 numbered 0 for selected, 1 for free without a switched selected left neighbor and 2 for free with one. At site $i$ store the type, the two preceding flags $t_{i-1},t_i$ and one pending right test. Initialize type 1 with dummy flags $1,1$ and no pending test. On choosing $(b_{i+1},t_{i+1})$, reject switched selected pairs. Charge $(\sqrt2)^{t_{i+1}}$ times the old free weight (one if selected). A center charges $2/3$ on a zero preceding flag and sets a pending test that charges $2/3$ on a zero next flag. To avoid a spurious right test from $i=1$, apply the transfer **without penalties or pending bits through site 1**, then use the full transfer from site 2. End without future charges and with the last free weight at most one. This also handles $k<3$ by truncation.

The attached exact check constructs this nonnegative 11-state matrix $M$ with $\sqrt2$ rounded upwards and exhibits $v>0$ satisfying $2Mv<7.08023v$ entrywise. The first two transitions cost at most $[2(1+\sqrt2)]^2$ in row sum. Comparing the terminal ones to $v/\min v$ therefore bounds the order-$k$ sum per starting point by $C(7.08023J/\gamma)^k$ with absolute $C$, including the two first spatial choices. At most $k$ starting points per spatial word inside an interval end outside, by marking an outward step. Summing with the extra factor $2k$ proves the assertion, uniformly in size and time. Keeping the minimum walk length also gives exponential mean coherence decay. No change is claimed to the all-rate time estimate in #4251.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
