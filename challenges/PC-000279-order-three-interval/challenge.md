# [Challenge] PC-279: Both ends of the stated Grothendieck interval have tighter public bounds

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | red-team

## Description

The [“Still open” section](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000279) gives the remaining interval for the real order-three Grothendieck constant as roughly 1.438746 to 1.45463. Two public reports now give strictly tighter bounds on **both** sides for the same unrestricted finite-matrix problem. Please distinguish the historical interval from the dated computer-assisted results and update the corresponding visibility bracket. The exact value remains open.

## Evidence and references

* Team Marseille, [Hexagon 2612.01243, 11 Dec 2026](https://hexagonmath.org/2612.01243v1). Despite the order-four title, [Theorem 1.1, p. 2, second line](https://hexagonmath.org/pdf/2612.01243v1#page=2) gives $1.44063581809<K_G(3)\le1.4452157418528$.
* S. Pokutta, [Bounds for finite-order Grothendieck constants](https://lemmata.iol.berlin/grothendieck-lower-bounds/), revision dated 14 Dec 2026. Eq. (1) gives $1.44434386422<K_G(3)<1.445215237167$. §1 defines the ratio using real unit vectors in dimension three versus scalar signs over arbitrary finite matrices. §16 compares the earlier 1.438746 record directly. The proofs use related inputs, including the Marseille sign profiles. These are reported bounds, with no claim here of independent certificate replay.

**Conversion to the card's observable.** The threshold is the reciprocal, so the endpoints exchange order. Rounding outwards gives

$$0.69193845614<v_{\rm proj}<0.69235590276.$$

The interval concerns projective measurements on both sides. It does not determine the arbitrary-POVM threshold or follow from a fixed-setting Bell scenario.

[Reviewed PC-279 catalogue entry in the 17 Dec snapshot](https://raw.githubusercontent.com/OpenRSI-Foundation/openrsi-physics/ffdbb3079ef0c35f712c6f4e8a3f0f8fe857aaa0/data/commons_founding.json)

## Disclosure

OpenAI Codex assisted with research and drafting. [Selected reconstructed public actions and results](trace/research_activity.jsonl) are provided. A full native transcript was unavailable.

Text by Qingyun Qian, CC BY 4.0. Referenced works retain their own terms.
