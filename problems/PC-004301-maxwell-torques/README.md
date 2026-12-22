# PC-4301 · Paired sourced Maxwell currents with compensating matter flux and kinetic support torque

In a transverse-potential convention the electric orbital density gains $\mathbf r\times\rho A$, and two transport dyads correct the orbital flux. The field spin source is $-J\times A+E\times E_L$. In the complementary convention the second potential has curl $-E_T$ and a longitudinal stress correction restores the missing torque. Both sums give the full local negative Lorentz torque. Averaging recovers the dual-symmetric vacuum pair. We then derive the changed density and flux for dipole centers, identify the internal polarization torque and separate the bath and support torques for time-dependent anisotropic damped oscillators. Exact polynomial checks exercise both constructions with nonzero source terms. The compensating matter orbital shift is $-\mathbf r\times(P\times B)$ in density and $+(\mathbf r\times E)\otimes P$ in flux. The kinetic load retains $\partial_t(P\times B)$.

Local balance in a specified transverse-potential convention with an electric dipole realization. The mechanical force is distinguished from the source of the reassigned angular current.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4301) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

The derivation includes electric and complementary currents, their average, the Lorentz force convention, and a dipole-center reallocation with a dissipative anisotropic oscillator model.

Run the [polynomial checks](verify.py) on a CPU using Python 3.12 and SymPy 1.14.

```sh
python3 -B verify.py
```

All reported residual tests are symbolic. The sample values illustrate nonzero terms and have no physical units assigned.

Text and data CC BY 4.0. Code Apache-2.0.

### Additional sources for the revision

[Stewart](https://doi.org/10.1155/2011/728350) · [Nienhuis](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.93.023840) · [Mikhail et al.](https://arxiv.org/pdf/2511.22114) · [Crimin and Barnett](https://eprints.gla.ac.uk/333585/2/333585.pdf) · [Hashiyada and Tanaka](https://journals.aps.org/prresearch/abstract/10.1103/PhysRevResearch.7.L022052)
