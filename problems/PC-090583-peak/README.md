# PC-90583 | Exact peak space for two-flag parity measurement

For the exact budget in [the problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/3751),

$$
 \boxed{a_B(6)=3,\qquad a_B(w)=4\quad(w\ge7).}
$$

In particular $`a_B(16)=4`$ at 24 CX. The lower bounds hold even with no CX budget. The construction uses data-coupled flags as in the prior [QArena flagcheck](https://qarena.ai/b/flagcheck) work of lyratng (entries 19 and 20 in the problem calibration). We give a repeating schedule and a converse for **arbitrary** allowed circuits. The proof develops the formal label method we used for [PC-90529](https://github.com/QingyunQian/OpenProblemHunter/blob/19e1f50319fb336a88ec203deea32e72e65860bb/problems/PC-090529-color-bounds/README.md). Here an early syndrome measurement and changing live space require a cut argument.

## 1. A schedule at every weight

Put $m=\lceil w/6\rceil$. Use a zero-prepared collector S, ultimately measured in Z. Opening a flag means RX followed by CX from the flag to S. Closing it means CX from the flag to S followed by MX. A data slot on a wire is a CX from a fresh data qubit to that wire.

* Put the first data slot on S. Open F then B. Give F and B one slot each and S two.
* Repeat $m-1$ times. Open a fresh D, give S two slots, close F, rename D to F, then give F and S two slots each.
* Close F then B. Put the last slot on S and measure S.

For weight $6m$ this uses all slots. For smaller weights skip the last $6m-w$ **interior** slots while retaining both end slots and all flag operations. The peak is three if $m=1$ and four otherwise. There are $m+1$ flag lifetimes, hence exactly $w+2m+2$ CX. Each flag starts with an independent uniform bit and ends with that bit plus its assigned data parity. Its two controls contribute precisely the assigned parity to S. Thus on every computational input the flags factor as plus states, the data are unchanged and S records parity, which proves the instrument identity by linearity.

### Why every pair of faults is safe

Write computational values as linear forms in the data and independent RX bits. The coefficient vector of RX bits is called a color. A Z phase on a wire contributes its form. A sum of phases passes the MX tests exactly when the total color is zero, since every final flag contains just its own independent bit plus data. Then the data Z mask is the data part of that sum, up to a parity factor. X effects can touch data only at the data control of a faulty data CX. All other X effects can at most change the syndrome. An MX flip and an RX fault are included by using the phase at the corresponding end of the flag.

Here are all possible phases of a single faulty CX. At a flag interaction they are zero, the flag form or the collector form just before or just after the gate (the latter two differ by the flag). At a data interaction they are zero, the data unit, or the target form on either side. For these last two target choices the possible additional data X lies at that very slot. We can therefore group the nonzero colors as follows, writing $`b,f_1,\ldots,f_m`$ for the independent flag bits.

* The collector's interior colors with at least two bits are $`b+f_i`$ and $`b+f_i+f_{i+1}`$. Each occurs in one stretch with at most two slots. Any two phases of the same such color differ only on these slots, which also contain their possible data X errors.
* A singleton $`f_i`$ occurs on its flag, with at most two slots. For $i=1$ it also occurs on S just after opening the first flag, where the difference from the initial flag form is the first data unit. The first flag itself has at most one slot.
* The singleton $b$ occurs on B and on S between the last two closings. Modulo the total parity, this collector value equals the final B form plus the last data unit. B itself has at most one slot.

Thus a matching pair with nonzero color costs at most two data sites including X. A zero-color phase costs at most one site including X, since S is uncolored only at its two ends and each end has one slot. Two such faults obey the bound by addition. This covers the full Pauli alphabet, including simultaneous X and Z components.

## 2. Labels in an unrestricted circuit

For the converse unroll every lifetime onto its own wire. With no feedforward one can defer readouts on the retired wires. For a basis input $x$ the premeasurement state is a positive uniform superposition over the independent RX bits $r$. The deterministic pure outcomes on all measured wires and exact data output force a product of the data $x$, the syndrome bit $`P(x)=\sum_i x_i`$, zero flags and plus flags. The syndrome must be MZ, since a deterministic minus state is impossible with nonnegative amplitudes. Consequently the final MX values in the computational representation are independent uniform bits for fixed $x$, an invertible linear reparameterization of $r$ up to data shifts.

Each wire segment carries a label $`(u,h)`$ meaning $u\cdot x+h\cdot r$. We use $P$ also for the all-ones data mask. If one or two Z characters sum to color zero they leave all flags unchanged and act on the data by the sum of their data masks modulo $P$. A nonzero colored label is available as a Z fault at the operation that last wrote it, RX or CX. A zero-color label written by CX is available too. Untouched inputs already have weight one, and RZ is zero. If two insertions have the same producing location, multiply the Paulis at that location, obtaining identity or a permitted single fault. Thus

* an uncolored label has data weight at most one modulo $P$,
* two labels with the same nonzero color differ by at most two units modulo $P$.

Here and below the Pauli conclusions hold for arbitrary input coherences by linearity. A syndrome flip need not be detected.

At a time cut, let $`r_*`$ be the rank of the live colors and $a$ the live ancillary count. The live labels span dimension $`w+r_*`$. Indeed all $`x_i`$ remain recoverable by future CX and fresh independent preparations alone, since terminal data equal $x$ and there is no feedback. Thus their space contains the entire uncolored data space. Each retired MX bit is independent of all live colors modulo data, jointly with the other retired bits. To see this, complete to the final outputs. The final MX bits form a basis on the preparation variables and the final remaining labels are an invertible CX transform of the current live labels and future preparations. In particular RX raises $`r_*`$ by one, MX lowers it by one, and MZ leaves it unchanged. When $`a=r_*`$ the live labels are linearly independent.

## 3. Where to stop the circuit for the lower bound

Assume peak at most $`p_*=3`$ for $w\ge7$, or at most $`p_*=2`$ for $w=6$. We will use only cuts of rank at most $`p_*-1`$ to construct a relation. Just before the syndrome MZ the parity wire is redundant, since all data can still be recovered after that measurement. Hence the rank is at most $`p_*-1`$ there and immediately afterwards.

Stop at the end, unless the rank reaches $`p_*`$ **after** the syndrome. In that case stop immediately before the first RX causing this. At this cut $`a=r_*=p_*-1`$ by the peak bound, and the live register has full computational support as $x,r$ vary. Any single X on a live wire therefore flips no future deterministic MZ flag (the corresponding output form is identically zero) and no MX result. Its final data mask has weight at most one. Indeed insert X immediately after the last CX touching that wire before the cut (as control or target), or after its RZ if never touched by a CX. An untouched data input maps to itself in the data output, and an RX wire never touched by any CX before the cut carries an independent bit appearing on no other live wire and hence has zero X image on data.

It follows that the decoding XORs expressing the final $`x_i`$ on the live wires have **disjoint** supports. Each is nonempty and none uses fresh bits, by independence. With at most $`p_*-1`$ surplus wires, all groups are singletons, pairs or at most one triple. For peak two there is no triple. At an ordinary terminal cut use just the singleton data wires.

Form a formal binary relation from the stored syndrome label $P$ and all these decoding groups, whose evaluated sum is zero. Substitute the selected live wires backwards. At each CX use the relation control plus old target plus new target if its output target is selected. Add the syndrome wire at its measurement when encountered backwards. All other retired wires enter unselected. RZ labels vanish. At the inputs the selected data and RX variables cancel by independence. This expresses the starting relation as a sum of gate relations, identifying equal labels. Before syndrome, at any cut of rank $`p_*`$ the selected live subset evaluates to zero and therefore is **empty** by independence. Going further backwards it stays empty. Consequently all used gates lie in one interval of ranks at most $`p_*-1`$.

## 4. Lifting modulo parity gives a contradiction

For each nonzero color choose a reference data mask among its occurrences. Replace every label of that color by the unique weight-at-most-two representative of its difference from this reference modulo $P$. Replace each uncolored label by its weight-at-most-one representative modulo $P$. These replacements are called lifts. In particular the syndrome lifts to zero. All additions now use ordinary binary data masks.

In every CX relation the colors are all zero, a repeated nonzero color and zero, or three distinct nonzero colors adding to zero (a **line**). In the first two cases the lifts sum to zero since the sum is zero modulo $P$ and has weight at most five. The same argument works for a decoding singleton or pair with its output $`e_i`$ included. For a decoding triple with its output included, the non-line case has weight at most six and occurs only for $w\ge7$.

The remaining line occurrences consist of actual selected gates and possibly one decoding triple with its $`e_i`$ term. Each nonzero color occurs evenly on these lines by cancellation of the colored symbols. At peak two no line is possible. At peak three every line is the set of nonzero colors of a rank-two live space. Each distinct such plane when first entered after a rank rise has two new colors involving the fresh RX variable, since rank can rise only by RX. The initial plane, if present, also has all its colors new in the interval. In reverse order of introduction each plane must therefore occur evenly, by the parity of a fresh color after deleting later planes. Pair identical lines.

For $w\ge7$ the lifts of two labels of equal nonzero color differ by weight at most two **in the ordinary space**. Their XOR has weight at most four and is within two of zero modulo $P$, so cannot be the complement of such a small mask. A pair of equal actual lines thus sums to weight at most six and is zero modulo $P$, hence zero. With a decoding line the bound is seven, enough for $w\ge8$.

For $w=7$, a nonzero sum in that last comparison would require three disjoint differences of weight two all avoiding the output bit $i$ of the decoding triple. Choose any wire $q$ of the triple. It has nonzero color and X image $`e_i`$, so it must be touched by at least one CX before the cut (as control or target): an untouched data or RZ wire has color zero, while an RX wire never touched by any CX before the cut carries an independent bit $`r_q`$ that appears on no other live wire and hence has X image zero on data. (In particular, an RX wire used only as a CX control before the cut still has RX as its last writer, where Y is disallowed and produces no data X, yet it can still have nonzero color and X image $`e_i`$.) Let $G$ be the last CX touching wire $q$ before the cut, and let $q'$ be its other wire. Place $`Y_q`$ immediately after $G$, and place $Z$ at the last writer $W$ (RX or CX) of the matched label of the same color from the other line. Because no gate touches $q$ between $G$ and the cut, the wire label of $q$ immediately after $G$ equals its label at the cut, and the X component $`X_q`$ arrives unaltered at the full-support cut, where it reaches only data bit $i$ and flips no flags. The two Z components cancel in color and give the indicated weight-two data difference $D$ avoiding $i$ modulo $P$. Hence the combined error acts on data as $`X_i Z_D`$ modulo $`Z_P`$, which has Pauli weight $`\min(1+|D|,\,7-|D|)=3`$, while triggering no flags. If $W\ne G$, this is a valid two-fault event of weight at least three, contradicting two-fault protection. If $W=G$, then $G$ cannot target $q$ (otherwise the label written by $G$ would coincide with wire $`q`$'s label at the cut, giving difference zero rather than weight two), so $G$ must target the other wire $q'$; placing $`Y_q`$ and $`Z_{q'}`$ immediately after $G$ therefore yields a single valid two-qubit Pauli fault $`Y_q Z_{q'}`$ on $G$ with the same unflagged weight-three data error, again contradicting protection.

Finally add all the lifted gate relations and the decoding identities with their $`e_i`$ terms. Every internal symbol cancels, the stored $P$ lifts to zero, yet the remaining output units sum to the nonzero all-ones vector. This contradiction proves the lower bounds, without any single-collector assumption.

## Reproduction

Save the [pinned problem verifier](https://github.com/QingyunQian/OpenProblemHunter/blob/6cf72ab4962d47708ed5ba683901452943ab2097/proposals/minimum-cnot-count-two-flag-parity-check-circuits/verify.py) as `../cal83.py`. With Python 3.12 run

~~~sh
python3 -I -B verify.py 16
python3 -I -B ../cal83.py --w 16 --t 2 --check-json w16.json
python3 -I -B verify.py $(seq 6 48) 59 60 61 100 --checker ../cal83.py
python3 -I -B audit.py
~~~

The 16-site test gives 34 locations, 162 unflagged singles and 14,353 unflagged pairs. The reference output covers 47 weights. The independent audit checks the construction using input characters and X supports. The proof above is uniform in the weight.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms.
