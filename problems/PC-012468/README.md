# A photon-mark test for barrier-controlled neutral trap renewal without intensity thresholds

[PC-12468 · Microscopic origin of power-law blinking dwell times in colloidal quantum dots](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12468) · Partial result

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver  
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

In the stationary finite-mean symmetric reset model, the XX and XZ sequences at all positive pulse lags identify $d(\lambda)$ almost everywhere and the renewal law for positive contrast. For exponential barriers with $1<a<2$ the residence density scales as $t^{-a-1}$. Noise scales as $|\omega|^{a-2}$ when $d(\lambda)$ tends to a nonzero constant as $\lambda\downarrow0$. A contrast proportional to $\sqrt{\lambda}$ instead has finite zero-frequency power.

The neutral trap covariance (Sollich, Eq. 13), Arrhenius barrier mechanism (Dutta et al.) and stationary duration–noise connection (Hsieh et al., Prop. 3.1) are established ingredients. Ishii and Tahara developed lifetime-weighted correlation analysis and Acharjee et al. applied lifetime correlations to quantum dots. The specific inference here uses an odd polynomial mark and a second mark to invert the ratio of two representing measures under the stated reset and optical laws. It does not establish the microscopic mechanism experimentally.

[Proof and sources](proof.md) · [Code](check.py) · [Saved output](output.txt) · [Work log](log.md)

Run the following with assertions enabled in this directory.

    python3 check.py

The reference environment is Python 3.12 on CPU with NumPy 2.5.5 and SciPy 1.18.1 available. Calculations in the note are derived or illustrative unless a measurement is explicitly attributed. Codex assisted with research, writing and checks.

## References

- [Sollich, Eq. (13), neutral observables in trap models](https://arxiv.org/abs/cond-mat/0303637)
- [Dutta et al., activated-barrier blinking](https://doi.org/10.1149/1.2731223)
- [Hsieh et al., Proposition 3.1, stationary duration-driven processes](https://arxiv.org/abs/0705.2701)
- [Ishii and Tahara, lifetime-weighted fluorescence correlations](https://doi.org/10.1021/jp104234c)
- [Acharjee et al., FLCS and single-dot photoluminescence](https://doi.org/10.1039/d4nr02221a)

- [Podshivaylov and Frantsuzov, To Blink or not to Blink](https://arxiv.org/abs/2607.25478)
- [Lifetime blinking in nonblinking nanocrystal quantum dots](https://www.nature.com/articles/ncomms1916)

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
