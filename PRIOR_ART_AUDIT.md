# Prior-Art Audit — `qecc-f16-hermitian-codes` (2 December 2026)

Checked on 2 December 2026 across two machines (MacBook independent audit + Mac Studio primary-source JSON check):

## Included Candidates (No Prior Publication Found)

1. **`[[16, 4, 6]]_4`** (`q4_16_4_6.txt`):
   - Live `codetables.de` ($q = 4$ / $\mathbb{F}_{16}$ index, 2 Dec 2026): `5–7`.
   - `ramuza0113-sketch/qecc-codetables-2026` (`CODETABLES_V1_2_IMPACT_REPORT.json`): Not present (neither direct nor derived).
   - CertBounds, arXiv, and GitHub searches: No earlier `[[16, 4, 6]]_4` code located.
2. **`[[25, 11, 6]]_4`** (`q4_25_11_6.txt`):
   - Live `codetables.de` ($q = 4$ / $\mathbb{F}_{16}$ index, 2 Dec 2026): `5–7`.
   - `ramuza0113-sketch/qecc-codetables-2026` (`CODETABLES_V1_2_IMPACT_REPORT.json`): Not present (neither direct nor derived; Hashimoto reports `[[25,9,7]]_4` and `[[25,15,5]]_4`, not `k = 11`).
   - CertBounds, arXiv, and GitHub searches: No earlier `[[25, 11, 6]]_4` code located.

## Explicitly Excluded Candidates from Our Same Run (Transparency Record)

To maintain strict scientific honesty, three other local hits from the same 2 December 2026 search campaign were audited and **excluded** from this release:

- **`[[20, 10, 5]]_4`**: Valid pure code, excluded because already public since 24 November 2026 in Hashimoto's `qecc-codetables-2026` (`QECC_q4_n20_k10_d5.json`).
- **`[[18, 6, 6]]_4`**: Valid pure quasi-twisted code, excluded because already public in Hashimoto's `qecc-codetables-2026` (`QECC_q4_n18_k6_d6.json`).
- **`[[14, 0, >=7]]_3`**: Quarantined as a false positive caused by evaluating impure distance on a $k = 0$ self-dual code ($C = C^{\perp_H}$, where $C^{\perp_H}\setminus C = \emptyset$); true pure distance is $d = 5$. Fixed in `verify_hermitian.py` with a dedicated `k = 0` negative control in `--selftest`.

## Novelty Disclaimer

A clean prior-art search is not a guarantee of global novelty. Both included codes are submitted to Markus Grassl (`codetables.de`) for final verification against unpublished or recently queued entries.
