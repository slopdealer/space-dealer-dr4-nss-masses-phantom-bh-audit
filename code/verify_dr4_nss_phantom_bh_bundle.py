"""Zero-dependency 16-check verification suite for AS-017 (Gaia DR4 nss_masses Phantom BH Zoo & Dark Survivors)."""
from __future__ import annotations

import csv
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
FIGS = ROOT / "figures"

PASS = 0
FAIL = 0


def check(name: str, cond: bool, detail: str = "") -> None:
    global PASS, FAIL
    if cond:
        PASS += 1
        print(f"[PASS] {name}" + (f" -- {detail}" if detail else ""))
    else:
        FAIL += 1
        print(f"[FAIL] {name}" + (f" -- {detail}" if detail else ""))


def load_csv(p: Path) -> list[dict[str, str]]:
    with p.open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def main() -> None:
    s = json.loads((DATA / "dr4_as017_audit_summary.json").read_text(encoding="utf-8"))
    tax = load_csv(DATA / "dr4_nss_masses_10241_taxonomy.csv")
    hi166 = load_csv(DATA / "dr4_nss_masses_166_ge10msun_audit.csv")
    dark27 = load_csv(DATA / "dr4_nss_masses_27_strict_dark_survivors.csv")
    puls = load_csv(DATA / "dr4_nss_masses_pulsation_and_cepheids.csv")

    # 1. Exact 10,241-row partition sums identically
    tot_tax = sum(int(r["n_all_ge2"]) for r in tax)
    check("Complete 10,241-row partition of gaiadr4.nss_masses m2_lower >= 2.0 M_sun", tot_tax == 10241 and s["n_m2_lower_ge2_rows"] == 10241, f"sum={tot_tax}")

    # 2. Exact 166 rows with m2_lower >= 10 M_sun & 19 impossible >= 50 M_sun IMBHs
    ge50 = [r for r in hi166 if float(r["m2_lower"]) >= 50.0]
    check("166 rows >= 10 M_sun and 19 impossible >= 50 M_sun IMBHs (max 2,474 M_sun)", len(hi166) == 166 and len(ge50) == 19 and abs(float(ge50[0]["m2_lower"]) - 2474.36) < 0.1, f"ge10={len(hi166)}, ge50={len(ge50)}, max={ge50[0]['m2_lower']}")

    # 3. Zero Astrometric/AstroSpectroSB1 orbits among m2_lower >= 50 M_sun
    n_astro_50 = sum(1 for r in ge50 if r["solution_type"] in ("Orbital", "AstroSpectroSB1"))
    check("0 Orbital/AstroSpectroSB1 orbits in m2_lower >= 50 M_sun tail (100% SB1/EB)", n_astro_50 == 0, f"astro_50={n_astro_50}")

    # 4. Top two IMBHs confirmed as BE|GCAS emission stars (2,474 and 1,703 M_sun)
    top2 = {r["source_id"]: (r["vcls"], float(r["m2_lower"])) for r in ge50[:2]}
    check("Top 2 IMBHs are BE|GCAS stars (3032784851342772608, 5410232558883903104)", top2.get("3032784851342772608", ("", 0))[0] == "BE|GCAS" and top2.get("5410232558883903104", ("", 0))[0] == "BE|GCAS", f"top2={top2}")

    # 5. Hot-star RVS Paschen-line SB1 proof (76.0% vs 25.7%, p = 5.44e-30)
    check("Hot-star SB1 RVS artifact (76.0% >=7000K at >=10 M_sun vs 25.7%, p=5.44e-30)", s["sb1_ge10_teff_ge7000"] == 95 and s["sb1_ge10_n"] == 125 and s["sb1_hot_fisher_p"] < 1e-29, f"95/125 vs {s['sb1_2to3_teff_ge7000']}/{s['sb1_2to3_n']}, p={s['sb1_hot_fisher_p']}")

    # 6. Explicit solution_type == Pulsation bug verified (exact 2 rows)
    p_rows = [r for r in puls if r["solution_type"] == "Pulsation"]
    p_ids = sorted(r["source_id"] for r in p_rows)
    check("2 explicit solution_type=Pulsation rows in nss_masses", p_ids == ["3120268383059543936", "5307720004599956096"], f"ids={p_ids}")

    # 7. LPV giant pulsators (1,263), EBs (849), and SB2s (221) match taxonomy
    tmap = {r["audit_cat"]: int(r["n_all_ge2"]) for r in tax}
    check("Major contamination channels (1,263 LPV, 849 EB, 221 SB2, 634 Paschen)", tmap["LPV_GIANT_PULSATION_MIMIC"] == 1263 and tmap["ECLIPSING_BINARY_LUMINOUS"] == 849 and tmap["DOUBLE_LINED_SB2_LUMINOUS"] == 221 and tmap["HOT_STAR_PASCHEN_K1_ARTIFACT"] == 634, f"LPV={tmap['LPV_GIANT_PULSATION_MIMIC']}, EB={tmap['ECLIPSING_BINARY_LUMINOUS']}")

    # 8. Unphysical negative fluxratio across all 4.32M nss_masses rows (31.84% neg, 5.09% frup<0)
    check("Negative fluxratio trap across 4.32M nss_masses (157,764 <0; 25,216 upper<0)", s["all_nss_masses_fr_nonnull"] == 495506 and s["all_nss_masses_fr_neg"] == 157764 and s["all_nss_masses_frup_neg"] == 25216, f"neg={s['all_nss_masses_fr_neg']}/{s['all_nss_masses_fr_nonnull']}, up<0={s['all_nss_masses_frup_neg']}")

    # 9. Exact 27 strict dark survivors (21 positive fluxratio_upper + 6 unphysical negative)
    n_neg = sum(1 for r in dark27 if r["neg_frup"] == "True")
    n_pos = sum(1 for r in dark27 if r["neg_frup"] == "False")
    n_lo8 = sum(1 for r in dark27 if r["neg_frup"] == "False" and float(r["m1"]) < 2.5)
    check("27 strict MS+MS dark survivors (21 positive, 8 M1<2.5, 6 unphysical neg)", len(dark27) == 27 and n_pos == 21 and n_lo8 == 8 and n_neg == 6, f"tot={len(dark27)}, pos={n_pos}, low_m1={n_lo8}, neg={n_neg}")

    # 10. All 27 strictly satisfy fluxratio_upper < f_expected_ms2
    all_beat = all(float(r["fluxratio_upper"]) < float(r["f_expected_ms2"]) for r in dark27)
    check("100% of 27 dark survivors satisfy fluxratio_upper < f_expected_ms2", all_beat)

    # 11. Crown-jewel DR4-new bright 464-sigma giant DR4 1125337614021152256 verified
    dmap = {r["source_id"]: r for r in dark27}
    s11 = dmap["1125337614021152256"]
    check("Headline DR4-new target DR4 1125337614021152256 (G=8.54, 464 sig, M2=2.57)", s11["in_dr3_nss"] == "False" and float(s11["significance"]) > 460 and abs(float(s11["m2"]) - 2.567) < 0.01 and float(s11["fluxratio_upper"]) < 0.055, f"sig={s11['significance']}, fr_up={s11['fluxratio_upper']}")

    # 12. Crown-jewel DR4-new low-mass giant DR4 6648697438221047680 verified (2.8x fainter than MS+MS)
    s66 = dmap["6648697438221047680"]
    check("Headline DR4-new low-mass giant DR4 6648697438221047680 (M1=1.37, M2=2.30)", s66["in_dr3_nss"] == "False" and float(s66["m1"]) < 1.4 and float(s66["m2"]) > 2.29 and float(s66["fluxratio_upper"]) < 0.081 and float(s66["f_expected_ms2"]) > 0.22, f"fr_up={s66['fluxratio_upper']} vs MS2={s66['f_expected_ms2']}")

    # 13. Zero HEASARC X-ray/radio detections across all 27 strict dark survivors
    n_xr = sum(1 for r in dark27 if int(float(r["erass1_n"])) > 0 or int(float(r["rass2rxs_n"])) > 0 or int(float(r["nvss_n"])) > 0)
    check("0/27 HEASARC X-ray/radio hits across strict dark survivors", n_xr == 0 and s["n_strict_dark_heasarc_hits"] == 0, f"hits={n_xr}")

    # 14. Majority (17/27) of strict dark survivors are brand-new to Gaia DR4 NSS
    n_new = sum(1 for r in dark27 if r["in_dr3_nss"] == "False")
    check("17/27 (63.0%) strict dark survivors absent from Gaia DR3 NSS", n_new == 17, f"new={n_new}/27")

    # 15. Both 300-DPI PNG figures present and valid
    f1 = FIGS / "fig1_dr4_nss_masses_phantom_bh_zoo.png"
    f2 = FIGS / "fig2_dr4_nss_masses_dark_fluxratio_survivors.png"
    check("Both 300-DPI PNG figures exist and >100 KB", f1.exists() and f2.exists() and f1.stat().st_size > 100000 and f2.stat().st_size > 100000, f"f1={f1.stat().st_size//1024}KB, f2={f2.stat().st_size//1024}KB")

    # 16. SHA-256 manifest verified & zero editorial/private-path leaks
    mp = ROOT / "SHA256SUMS.txt"
    bad_h = 0
    if mp.exists():
        for ln in mp.read_text(encoding="utf-8").splitlines():
            if not ln.strip():
                continue
            want, rel = ln.split("  ", 1)
            fp = ROOT / rel
            if not fp.exists() or hashlib.sha256(fp.read_bytes()).hexdigest() != want:
                bad_h += 1
    leaks = 0
    toks = ["C:" + chr(92) + "Users", "H:" + chr(92) + "Projects", "/opt/zkgolf", "Astro" + "Core", "GPU" + "ceratops", chr(8212)]
    for fp in [q for q in ROOT.rglob("*") if ".git" not in q.parts]:
        if fp.is_file() and fp.suffix in (".md", ".txt", ".json", ".cff", ".py") and fp.name != "verify_dr4_nss_phantom_bh_bundle.py":
            txt = fp.read_text(encoding="utf-8", errors="ignore")
            for tok in toks:
                if tok in txt:
                    leaks += 1
    check("SHA-256 manifest intact and zero editorial/path leaks", mp.exists() and bad_h == 0 and leaks == 0, f"bad_h={bad_h}, leaks={leaks}")

    print(f"\nSUMMARY: {PASS}/{PASS + FAIL} PASS")
    sys.exit(0 if FAIL == 0 else 1)


if __name__ == "__main__":
    main()
