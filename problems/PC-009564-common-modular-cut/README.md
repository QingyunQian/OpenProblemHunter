# Why product modular inclusions cannot diagnose horizon coincidence

## Revised result

The slice and intersection identities survive arbitrary independent rescalings and disconnected effective geometries. They are product consistency identities and provide no test of a common bulk horizon.

### Hypotheses and proof

Use real compactly supported smooth smearings on both boundaries, with finite species support, in regular Weyl representations satisfying $`W(f)W(g)=e^{-i\sigma(f,g)/2}W(f+g)`$ and strong continuity on every real line. Assume a centered quasifree state with vanishing mixed species covariances in all left and right combinations and no interspecies commutators. The characteristic function factors. The map taking finite products on the GNS vector to elementary tensors preserves inner products by the Weyl law and has dense range in the incomplete tensor product. This follows [Herderschee and Kudler-Flam, §§2.1–2.2](https://arxiv.org/abs/2510.01556), including their finite-species closure and extension of modular theory. Their §3.3 n.11 warns that tidal kinetic mixing of excited string modes can invalidate factorization even without interactions. For fermions use separate commuting even algebras only, excluding mixed bilinears.

Write $`N_i\subset M_i`$ for right future band and right full algebra, with cyclic separating $`\Omega_i`$ and translations $`T_i(a)=e^{iaP_i}`$ fixing it. Assume $`P_i\ge0`$, $`\mathrm{Ad}\,T_i(1)M_i=N_i`$ and $`\Delta_i^{it}T_i(a)\Delta_i^{-it}=T_i(e^{-2\pi t}a)`$ as in [half-sided modular theory](https://arxiv.org/abs/1807.04707). Generate $M,N$ by finite tensors. The joint vector is cyclic for each and for each commutant since finite tensors of the individual commutants commute with every generating tensor. This gives separation.

The product $`T(a)`$ is strongly continuous first on finite excitations and then by density and unitarity. Each space with factors outside finite $F$ in their reference vectors reduces the group and its spectral projections. The generator there is a sum of commuting positive generators. The negative projection kills the dense union. For the modular group the finite tensors of entire analytic elements obtained by Gaussian smoothing of modular orbits form a sigma-weakly dense invariant star algebra. Multiplying the KMS identities gives the product identity there, extending by normality and the strip bound. KMS uniqueness identifies the modular group and fixing the vector determines its implementer. Do this for both algebras. Then $`\Delta_N^{it}\Delta_M^{-it}=T(1-e^{-2\pi t})`$ by the factor identities on each finite sector. This determines the group near zero and hence everywhere.

Put $`M(a)=T(a)MT(-a)`$, $`B_i=B(\mathcal H_i)\otimes1`$, $`E_i=\mathrm{id}_i\otimes\omega_{\Omega_{i^c}}`$ with output embedded in $`B_i`$. On generating tensors the slice lands in $`M_i(a)`$ and every such element is fixed. Normality gives $`M(a)\cap B_i=E_i[M(a)]=M_i(a)`$. For the past use the opposite half-sided inclusion with scaling $e^{+2\pi t}$ and nonpositive generator for the inward parameter. Reflection by $`J_M`$ changes the generator to $`-J_M P J_M`$ by antiunitarity and inverts the modular operator. The left reflected future branch therefore has the opposite generator sign and exponential scaling. Reflecting the past branch reverses both again.

Shift the bands by $`\mathrm{Ad}\,\Delta_i^{-is_i/\beta}`$ at common inverse temperature $\beta$. Each now uses $`T_i(e^{2\pi s_i/\beta}a)`$. No boundedness of the sequence of shifts is needed by the finite-sector argument. Every identity survives, including that at zero, although ratios of affine parameters can be prescribed arbitrarily. Even fixing the origins beforehand imposes no relation on the geometries.

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
