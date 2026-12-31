# Research session excerpts for PC-13562

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

I followed the rank conjecture to the proposed Jacobian presentation, then located Arakawa–Yan's proof and used their precise Hessian equation. The remaining task was to control the highest nonzero power, since a relation by itself gives only an upper bound. Section 3 uses a lowering operator to do this on the Cartan. Section 4 uses the alternating product of the Levi roots to transfer the obstruction to a slice. I checked the BRST conformal vector and the Coulomb dimensions separately, and limited the claim to the stated families.

## Recorded events in the coordinating session

**2026-12-31T17:10:18.128Z** · github.search_issues

    {"query":"\"PC-13562\" OR \"PC-013562\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}

**2026-12-31T17:10:48.449Z** · github.fetch_file

    {"repository_full_name":"OpenRSI-Foundation/openrsi-physics","ref":"511ce77a25ec2860d7d4d2a17dfcdd035e091532","path":"data/commons/p/678.json"}

**2026-12-31T17:11:10.389Z** · Web search

    Coulomb branch rank nilpotency conjecture 4d N=2 SCFT proof rank 2026 VOA stress tensor Deb Meneghelli Rastelli 2503.05975 ...

**2026-12-31T17:11:10.611Z** · Web search

    D_p(SU(N)) nilpotency index stress tensor rational Cherednik algebra admissible W algebra Argyres Douglas Zhu C2 ...

**2026-12-31T17:11:10.999Z** · Web search

    nilpotency stress tensor C2 Argyres Douglas D family Deb Meneghelli Rastelli affine sl2 index rank Zhu nilpotency conjecture ...

**2026-12-31T17:11:41.238Z** · Web search

    "nilpotency index" "Argyres" D_p(G) proof 2026 rank stress tensor C2 algebra arxiv 2026 ...

**2026-12-31T17:11:41.568Z** · Web search

    D_p(G) coprime h rank (p-1) chiral algebra affine level rank Coulomb branch Xie Schur index simple affine VOA conjecture Li Xie Yan ...

**2026-12-31T17:11:42.050Z** · Web search

    singular vectors of affine algebras Dunkl operators restriction Cartan affine vertex algebra admissible levels rational Cherednik algebra C_2 algebra Bonetti ...

**2026-12-31T17:12:01.179Z** · Web search

    Arakawa associated varieties admissible affine vertex algebras Theorem conjecture Feigin Frenkel proof arxiv admissible weights vacuum simple quotient maximal submodule generated singular vector Kac Wakimoto

**2026-12-31T17:12:01.597Z** · Web search

    site:arxiv.org 'Dunkl' 'singular vector' Cartan C2 admissible vertex algebra affine fractional levels rational Cherednik fusion ...

**2026-12-31T17:12:02.464Z** · Web openPage

    https://mathdb.com/p/p63dbd7feca0/the-nilpotency-index-bound-for-four-dimensional-cal-n-2-scft

**2026-12-31T17:12:03.534Z** · Web search

    arxiv Dp(G) rank Coulomb branch coprime h dual coxeter parameter Schur index affine vertex operator algebra D_p(G) p and h coprime rank formula physical theory 4d Xie 2016

**2026-12-31T17:12:24.632Z** · Web findInPage

    'Conjecture 1' in https://arxiv.org/pdf/1004.1554

**2026-12-31T17:12:24.664Z** · Web search

    "syzygy maximization" Kang Lawrie Song twist period admissible levels proof C2 Algebra Dp ADE conjecture Arakawa 2026 ...

**2026-12-31T17:12:24.878Z** · Web search

    site:arxiv.org "Kang" "Lawrie" "Dunkl" Argyres-Douglas C2 algebra simple affine vertex algebra C2 rank 2026 proof conjecture

**2026-12-31T17:12:26.381Z** · Web search

    site:arxiv.org "Infinitely many 4D" n=2 a=c Kang Lawrie

**2026-12-31T17:12:52.361Z** · Web findInPage

    'rank' in https://arxiv.org/pdf/2106.12579

**2026-12-31T17:12:52.912Z** · Web search

    "nilpotency index" "Arakawa" "twisted periods" D_p SU(N) C2 VOA stress tensor 2611.20659 4d rank ...

**2026-12-31T17:12:53.240Z** · Web findInPage

    'nilpotency' in https://arxiv.org/pdf/2611.20659

**2026-12-31T17:13:15.036Z** · Web search

    site:arxiv.org W-algebras C2 algebra Slodowy slice conformal vector restriction quadratic Casimir image Sugawara Arakawa Kac ...

**2026-12-31T17:13:15.426Z** · Web search

    site:arxiv.org rank D_p su(N) regular puncture rank D_p(sl_N,[Y]) rank formula admissible W-algebras Argyres Douglas Song Yau rank dual orbit ...

**2026-12-31T17:13:15.475Z** · Web search

    site:arxiv.org Arakawa nilpotency index simple affine vertex algebra admissible quadratic Casimir nilpotency stress tensor powers 2026 rank vertex operator algebra ...

**2026-12-31T17:13:37.587Z** · Web search

    site:arxiv.org coprime type A Argyres Douglas D_p(sl_N,[Y]) Coulomb dimension rank partial closure class S type III formula 3d mirrors ...

**2026-12-31T17:13:37.813Z** · Web findInPage

    '[23]' in https://arxiv.org/pdf/2611.20659

**2026-12-31T17:13:39.314Z** · Web search

    site:arxiv.org (A,A) Argyres Douglas rank VOA principal W algebra minimal model gcd rank formula AN 4d 2d correspondence admissible boundary k central charge principal 4d

**2026-12-31T17:14:02.087Z** · Web findInPage

    'Virasoro' in https://arxiv.org/pdf/math-ph/0304011

**2026-12-31T17:14:02.139Z** · Web search

    "D_p" "rank" SU(N) type I Argyres Douglas arbitrary puncture formula rank (p-1) (N-1) Young data rank Coulomb branch arxiv ...

**2026-12-31T17:14:03.058Z** · Web findInPage

    'nilpotency' in https://arxiv.org/pdf/2611.14631

**2026-12-31T17:14:32.592Z** · Supplementary file

    Drafted an optional illustration script. It was not run or used for verification of this proof.

**2026-12-31T17:14:57.787Z** · Web findInPage

    'Sugawara' in https://arxiv.org/pdf/math-ph/0302015

**2026-12-31T17:14:57.966Z** · Web findInPage

    'dimension of Coulomb' in https://arxiv.org/pdf/1706.01607

**2026-12-31T17:16:45.749Z** · Manuscript

    Submitted the manuscript text for document assembly. See the linked input.
