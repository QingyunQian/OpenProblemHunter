# PC-13044 · Equal one-step exchange and longitudinal dynamics can give different first arrivals

**Partial result.** The examples are conjugate to a direct product. The second action is invariant in product coordinates and the apparent coupling is removable. The sets A and B are chosen unions of disks, without invariant-manifold partial barriers. The construction leaves genuine longitudinal chaotic transport, irreducible coupling and resonance-channel turnstiles open.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013044/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

For two smooth exact symplectic maps with parallel resonance channels, equal local one-step exchange volumes and the same motion along the channels give first-entrance probabilities differing by 1/4 on the leakage time scale. The leakage fraction can be made arbitrarily small. The missing information is the arrangement of inverse images of the gates within transverse slices.

Run `python3 -B verify.py` with standard Python for exact itinerary checks. Smooth symplectic realization is proved in the solution. The mismatch is proved within the constructed product class. It does not rule out an accurate mixing approximation in a specified coupled standard map.

## Sources and scope

- [Partial barriers to chaotic transport in 4D symplectic maps](https://arxiv.org/pdf/2210.09863), especially §V on local flux along a channel.
- [What is the mechanism of power-law distributed Poincaré recurrences in higher-dimensional systems?](https://arxiv.org/pdf/1609.07977), for finite-window resonance frequencies.
- [Katok, Bernoulli diffeomorphisms on surfaces](https://akatok.s3.amazonaws.com/pub/KatokAnnals1979.pdf) and [Chen, Hu, Pesin and Zhang, Proposition 4.1](https://arxiv.org/pdf/1901.07713) for the smooth area-preserving chaotic disk map flat at its boundary.

Text and data CC BY 4.0. Code Apache-2.0.
