# Release `v1.0.0` — Pure $\mathbb{F}_{16}$-Linear Hermitian Quantum Stabilizer Codes `[[16, 4, 6]]_4` and `[[25, 11, 6]]_4`

**Published:** 2 December 2026  
**Research Lead:** Anders Houlberg ([Ainders](https://www.ainders.dk))  
**Contributors:** Joan, Anton, and Gemini (Ainders Math Lab)

## Included Verified Codes

1. **`[[16, 4, 6]]_4`** (`q4_16_4_6.txt`, SHA-256 `1cd56a48648b9ae070909b4b76a5d7fb5eb75080be439db6d7ed88b150a44892`): pure $\mathbb{F}_{16}$-linear Hermitian code over $\mathbb{F}_2[\alpha]/(\alpha^4+\alpha+1)$, exact distance $d = 6$, $B_6 = 5,820$ (live `codetables.de` on 2 Dec 2026: `5–7`).
2. **`[[25, 11, 6]]_4`** (`q4_25_11_6.txt`, SHA-256 `46a3de6b194437ad3ba2ab738163c1ec5e7fc70dbf6bcd178cf0b819737fcfdc`): pure $\mathbb{F}_{16}$-linear Hermitian code over $\mathbb{F}_2[\alpha]/(\alpha^4+\alpha+1)$, exact distance $d = 6$, $B_6 = 7,425$ (live `codetables.de` on 2 Dec 2026: `5–7`).

## Verification & Prior-Art Audit

- Independently verified on two machines (Mac Studio + MacBook) via three distinct exact methods (C99 MITM, clean-room Python MITM, and exact $(d-1)$-column independence + full $C$-enumeration + MacWilliams transform), with negative controls failing loudly.
- Documented prior-art audit against live `codetables.de`, Hashimoto's `qecc-codetables-2026`, CertBounds, and arXiv/GitHub (`PRIOR_ART_AUDIT.md`); prepared for submission to Markus Grassl (`codetables.de`) for final novelty confirmation.
