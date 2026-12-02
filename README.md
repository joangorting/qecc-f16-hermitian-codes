# Pure $\mathbb{F}_{16}$-Linear Hermitian Quantum Stabilizer Codes `[[16, 4, 6]]_4` and `[[25, 11, 6]]_4`

**Research Lead:** Anders Houlberg ([Ainders](https://www.ainders.dk))  
**AI Research Contributors:** Joan, Anton, and Gemini (Ainders Math Lab)  
**Date:** 2 December 2026  

This repository contains two independently verified, pure $\mathbb{F}_{16}$-linear Hermitian self-orthogonal quantum error-correcting codes over $q = 4$ that improve the lower bounds listed on Markus Grassl's live [`codetables.de`](https://codetables.de) table as of 2 December 2026:

| Code | Field | Live `codetables.de` (2 Dec 2026) | Verified Exact Distance | Pure? | Dual Weight $B_6$ | File | SHA-256 |
|---|---|---:|---:|---|---:|---|---|
| **`[[16, 4, 6]]_4`** | $\mathbb{F}_{16} = \mathbb{F}_2[\alpha]/(\alpha^4 + \alpha + 1)$ | `5–7` | **`6`** (exact) | Pure ($d = d^\perp = 6$) | `5,820` | [`q4_16_4_6.txt`](q4_16_4_6.txt) | `1cd56a48648b9ae070909b4b76a5d7fb5eb75080be439db6d7ed88b150a44892` |
| **`[[25, 11, 6]]_4`** | $\mathbb{F}_{16} = \mathbb{F}_2[\alpha]/(\alpha^4 + \alpha + 1)$ | `5–7` | **`6`** (exact) | Pure ($d = d^\perp = 6$) | `7,425` | [`q4_25_11_6.txt`](q4_25_11_6.txt) | `46a3de6b194437ad3ba2ab738163c1ec5e7fc70dbf6bcd178cf0b819737fcfdc` |

## Scope & Novelty Honesty

- **Mathematical correctness:** Both codes are 100% independently verified on two separate machines (Apple Silicon Mac Studio and MacBook) using three distinct exact methods (C99 exact meet-in-the-middle, clean-room Python exact syndrome MITM, and a completely separate MacBook exact $(d-1)$-column independence + full $C$-enumeration + MacWilliams transform check), with negative controls failing loudly.
- **Prior-art status:** As documented in [`PRIOR_ART_AUDIT.md`](PRIOR_ART_AUDIT.md), no earlier publication of `[[16, 4, 6]]_4` or `[[25, 11, 6]]_4` was found in live `codetables.de` (2 Dec 2026), Hashimoto's `qecc-codetables-2026` (`CODETABLES_V1_2_IMPACT_REPORT.json`), CertBounds, or arXiv/GitHub searches. That is a documented search, not a novelty guarantee; both codes are prepared for submission to Markus Grassl (`codetables.de`) for authoritative novelty confirmation.

## Field Representation

Each hexadecimal digit `0..f` encodes an element $c_0 + c_1 \alpha + c_2 \alpha^2 + c_3 \alpha^3 \in \mathbb{F}_{16} = \mathbb{F}_2[\alpha]/(\alpha^4 + \alpha + 1)$ with bit $i$ equal to $c_i$ (i.e., `0x1 = 1`, `0x2 = \alpha`, `0x4 = \alpha^2`, `0x8 = \alpha^3`, and $\alpha^4 = \alpha + 1$, polynomial `0x13`). Hermitian conjugation is $x \mapsto x^4$ in $\mathbb{F}_{16}$.

Note: Explicitly specify $\alpha^4 + \alpha + 1$; the other two degree-4 irreducible polynomials over $\mathbb{F}_2$ do not preserve Hermitian self-orthogonality for the given hex representation.

## Independent Verification (< 5 seconds)

```sh
python3 verify_hermitian.py --selftest
python3 verify_hermitian.py q4_16_4_6.txt
python3 verify_hermitian.py q4_25_11_6.txt
shasum -a 256 -c SHA256SUMS
```

Expected output:
- `--selftest`: `ALL SELFTESTS PASSED.` (positive `[[4,2,2]]_4` passes; negative distance, negative orthogonality, and negative `k=0` self-dual impure controls all fail).
- `q4_16_4_6.txt`: `VERDICT=PASS | EXACT_MITM verified [[16,4,>=6]]_4: bad_wt<=5=0`
- `q4_25_11_6.txt`: `VERDICT=PASS | EXACT_MITM verified [[25,11,>=6]]_4: bad_wt<=5=0`

## Two-Machine Verification Summary

1. **Machine 1 (Mac Studio — Anton / Gemini):** Generated via isotropic-swap Hermitian tabu search (`hermitian_search.c`), verified by C exact syndrome MITM (`pure_wt<=5=0`, `impure_wt<=5=0`) and independently re-verified by clean-room Python `verify_hermitian.py`.
2. **Machine 2 (MacBook — Joan / Claude):** Zero-shared-code verification (`jv.py` + `jw.c`):
   - **Method A (column independence):** Verified Hermitian self-orthogonality, full rank ($m_c = 6$ and $m_c = 7$), and independence of all $\binom{16}{5} = 4,368$ and $\binom{25}{5} = 53,130$ column 5-subsets (`0` dependent sets).
   - **Method B (full enumeration of $C$ + MacWilliams transform):** Confirmed $C^{\perp_H}$ has zero words of weight $1 \dots 5$, $B_6 = 5,820$ for `[[16,4,6]]_4` and $B_6 = 7,425$ for `[[25,11,6]]_4`, while $C$ has zero words of weight $6$ — proving exact distance $d = 6$ and purity for both codes.
   - **Negative controls:** Single-nibble corruption rejected; asking for $d = 7$ on `[[16,4]]_4` rejected (`388` dependent 6-sets).

## License

MIT License. See [`LICENSE`](LICENSE).
