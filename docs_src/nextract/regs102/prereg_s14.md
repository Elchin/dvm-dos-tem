
## §14 (added §102, Dec 2 2026; Elchin, widget t320s2716): G2 DIN "no worse" tolerance
- From §102 on, gate G2 ("DIN no worse") passes when arm DIN ≤ reference DIN × 1.02 (2 % tolerance) over the scoring window (yrs 201-300). Before this it was strict (≤ reference).
- Implemented in an102.py (`o["DIN"] <= r0["DIN"] * 1.02`); an101.py and earlier stay unchanged.
- No other gate, metric or the §8 carry rule (≥ 2 metrics improved, none worse, all gates pass) changes.
- Rescore from existing output only (no new runs, 0 core-h), §101 data:
  - G3I (gate 3 + stop-below-table) vs gate-3 CK: DIN 0.4776 vs 0.4736 (+0.84 %) → G2 now passes; no gate fails, but 0 of 3 metrics improved → still not carried.
  - A21 (B2a C:N 21, active-only) vs §101 REF: DIN 0.4935 vs 0.4724 (+4.46 %) → G2 still fails; G3 NPP, G3 GPP and G5 mineral also fail → still not carried.
  - No verdict changes.
