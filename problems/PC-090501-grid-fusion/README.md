# PC-90501 · Recycling two stars to build a four-by-four photonic cluster

For the open 4 by 4 grid under the ideal Type-I rules of [PC-90501](https://github.com/OpenRSI-Foundation/physics-commons/issues/3709), we obtain the upper bound

$$E^* \leq \frac{1026722403316075069440}{268951197382162549} = 3817.50448895\ldots$$

The policy forms each square with two parallel paths between the same pair of star centers. After an unsuccessful attempt the two stars can still have several usable leaves. The policy also saves the better supplied ports of both rows for the same side of the final join.

| Policy | Expected supplied photons | Scope |
|---|---:|---|
| [grayarealabs #32](https://qarena.ai/b/fusion/s/32) | 5297.857626 | Previous public comparison on [QArena](https://qarena.ai/b/fusion/leaderboard?i=fp-type1-grid4x4), extending #31 by shunyaekam and #30 by grayarealabs |
| [Fixed reserves](policy.json) | 4517.883543 | 225 explicit states, 74 live photons at peak |
| [Adaptive reserves](proof.md) | 3817.504489 | Finite policy specified by recursions, unrestricted resource model of PC-90501 |

Both constructions start empty. The adaptive upper bound is about 27.94% below the public comparison. We make no claim of QArena acceptance, of meeting its file caps for the adaptive policy, of optimality or of improving the asymptotic constant.

## Reproduce

Use Python 3.12 with the standard library and assertions enabled, from this directory.

~~~sh
python3 -B verify.py
python3 -B build.py
python3 -B verify.py
python3 -B verify.py --negative
~~~

The last command deliberately removes all terminal local complementations and must fail. The first command checks the supplied file. The second regenerates it. [Output](check_output.txt) includes the exact rational solve on the explicit graph transitions, the independent closed-form comparison, the adaptive quadrant calculation and the row checks. [Proof](proof.md) specifies the full adaptive policy. [Log](log.md) and [redacted computational trajectory](trace/events.jsonl) record the search. [QArena rules](https://qarena.ai/b/fusion) provide the JSON convention. We use our own verification code.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and data CC BY 4.0. Code Apache-2.0. No third-party policy file is included.
