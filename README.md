# Contamination of Gaia DR4 nss_masses companion masses above 2 solar masses: emission-line SB1 artefacts, pulsators, negative flux ratios and candidate dark companions (AS-017)

> **Wording revised 9 December 2026.** The title and summary now state what was measured and credit earlier work. Earlier archived versions keep the title they were published under.

Author: Sean Russell (Space Dealer, Slop Dealer Research Institute, Perth, WA, Australia)

## Summary of Findings

We audit all **10,241** rows (`9,160` unique sources) in `gaiadr4.nss_masses` publishing companion lower mass bounds `m2_lower >= 2.0 M_sun`, alongside the global `fluxratio` distribution across all `4,323,300` rows of `gaiadr4.nss_masses`.

1. **Impossible `50 to 2,474 M_sun` `SB1` IMBH Artifacts and Hot-Star RVS Paschen Trap:** All **19 / 19** (`100%`) rows with `m2_lower >= 50 M_sun` (peaking at `2,474.4 M_sun` on `BE|GCAS` star `DR4 3032784851342772608` and `1,703.0 M_sun` on `DR4 5410232558883903104`) are `SB1` / `EclipsingBinary` artifacts (`0` astrometric `Orbital` or `AstroSpectroSB1` orbits). Across `SB1` orbits, stars with `m2_lower >= 10 M_sun` (`N = 125`) are **76.0%** (`95/125`) hot `T_eff >= 7,000 K` stars (median `7,841 K`), versus **25.7%** (`604/2,352`, median `5,529 K`) at `2 to 3 M_sun` (**Fisher exact `p = 5.44e-30`**, **Mann-Whitney `p = 4.81e-30`**).
2. **Pulsators, Double-Lined Binaries, and Two Explicit `Pulsation` Pipeline Bugs:** The `m2_lower >= 2.0 M_sun` catalog contains **1,263** `LPV` giant pulsators, **849** eclipsing binaries, **221** double-lined `SB2` systems, **97** `BE|GCAS`/`BCEP`/`WR` stars, and **80** Cepheid/pulsation rows, including **2** stars explicitly classified as `solution_type = Pulsation` in `gaiadr4.nss_two_body_orbit` (`DR4 5307720004599956096` `CEP`, `2.37 M_sun`; `DR4 3120268383059543936` `LPV`, `3.45 M_sun`) that nevertheless received black-hole-scale secondary masses in `nss_masses`.
3. **Unphysical Negative Flux Ratios Across One-Third of `gaiadr4.nss_masses`:** Out of all `495,506` rows in `gaiadr4.nss_masses` with non-null `fluxratio`, **157,764 (`31.84%`)** are negative (`fluxratio < 0`), and **25,216 (`5.09%`)** remain strictly negative even at their 84th-percentile upper bound (`fluxratio_upper < 0`), roughly what noise predicts for companions with near-zero flux, so a bias claim would need the distribution of fluxratio divided by its error.
4. **21 Positive-`fluxratio` Strict Dark-Companion Binaries Absent from `bh_two_body_orbit`:** Screening `443` non-BH, non-LPV/CEP/EB `AstroSpectroSB1` and `Orbital` solutions against the **equal-mass `MS + MS` inner-binary darkness floor** (`fluxratio_upper < 2 * L_G(m2_lower/2) / L_G1`) isolates `27` systems (`6` rejected as unphysical `fluxratio_upper < 0`, leaving **21** positive-`fluxratio` strict dark binaries, `0/27` X-ray/radio hits, `17/27` first appearing in Gaia DR4). Eight host low-mass primaries (`M_1 < 2.5 M_sun`), led by **`DR4 1125337614021152256`** (the carbon star HIP 44235, orbit published in 2016; the companion is probably a white dwarf) (`G = 8.54`, `463.8 sigma`, `M_1 = 2.17`, `M_2 = 2.57 M_sun`, `fluxratio_upper = 0.0539` vs `f_MS2 = 0.1072`) and **`DR4 6648697438221047680`** (`M_1 = 1.37`, `M_2 = 2.30 M_sun`, `fluxratio_upper = 0.0801` vs `f_MS2 = 0.2272`, `2.8x` fainter than an equal-mass inner binary).

## Verification

```bash
python code/verify_dr4_nss_phantom_bh_bundle.py
```

Expected output: `SUMMARY: 16/16 PASS`.

## Acknowledgements

This work uses public data from the European Space Agency mission Gaia, processed by the Gaia Data Processing and Analysis Consortium (DPAC). Earlier designations and papers for individual objects are credited in the tables and notes above.
