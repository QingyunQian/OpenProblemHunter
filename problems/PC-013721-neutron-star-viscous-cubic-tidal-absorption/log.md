# PC-13721 · Corrected work balance and frequency test

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11223#issuecomment-8149833067)

The old (2.20) fails the supplied vacuum test. I withdrew (2.20)–(2.23) and used the quadratic action, the vacuum boundary term and the Zerilli normalization. The two independent SymPy checks document the corrected signs and rational constants. The remote numerical replay used a single CPU thread and added low-frequency tests of the SLy4 model. The deviation at 130 Hz persists under the grid and matching variations. No damping width or mode has been fitted.

[The original log](https://github.com/QingyunQian/OpenProblemHunter/blob/df9931334c96854605f22095556658a649200c26/problems/PC-013721-neutron-star-viscous-cubic-tidal-absorption/log.md) describes the superseded version.

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11223#issuecomment-8149833067). I take the viscosity derivative at fixed positive frequency first, then expand that derivative. The formal equality of two terms near 382 Hz gives no interval of accuracy. I withdraw the old local current, the all-orders claim and the suppression estimate for higher powers of viscosity. A uniform low-frequency limit at fixed viscosity, the mode identification near 130 Hz and a damping calculation remain open.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.
