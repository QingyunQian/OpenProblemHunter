## Research record

The motivation is the statistical inference perspective in 2309.13898. I take the interval Rényi scaling of the critical chain as input (0806.3059 and the XX-chain analysis quant-ph/0304108). The derivation gives a one-shot predictability threshold with a converse for arbitrary POVMs.

The game allows knowledge of the ground state and collective measurements. It does not require separated spin-by-spin readout. The result assumes the fixed-order Rényi asymptotics on both sides of one and does not deduce them from von Neumann scaling alone.

The [activity file](trace/activity.jsonl) records selected work on this question, including the manuscript and the results of the checks. GPT-6 in Codex assisted in the research, writing and testing.

### Revision 1
Changed claim from `full solution` to `partial result` in `README.md` and `proof.md`, clarifying explicitly that $k=\log_2 M \sim (c/3)\log_2(\ell/a)$ counts growing inferable label bits rather than a fixed latent-parameter count $k$ in Eq. (3) of arXiv:2309.13898 ($I\approx (k/2)\log_2 N$). Cited and compared with Czech et al. (arXiv:1410.1540, Sec. 4, Eqs. 38–41) and Orús et al. (quant-ph/0509023), explaining why fixed error tolerance yields $c/3$ vs $c/6$ and identifying the operational label game (for arbitrary fixed $c>0$) and arbitrary-POVM converse as our contribution.
