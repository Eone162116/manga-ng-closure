#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
control_C2_paired_delta_ng_v3_canonical.py
==========================================

C2 gelé — test d'équivalence apparié galaxie-par-galaxie pour n_g.

Conforme à PREREG_controls_L0_v1.md :
  C2a primaire   : s_in=0, f_coh=0.3, A=1.144
  C2b secondaire : s_in=0, f_coh=0.7, A=1.144
  K=50 EXACT ; galaxie retenue si K_ok >=45
  delta_eq=0.10
  seed=20260728
  RNG mock PAR GALAXIE dérivé de SHA256(seed|plateifu|f_coh), ordre-indépendant
  bootstrap médiane : 10 000
  insuffisance forward model <=>
      |median(delta_ng)| >= 0.30
      ET Spearman(delta_ng, Re/PSF) > 0 avec p < 0.05
  OLS secondaire, non décisionnelle.

Réconciliation F12 :
  - conserve exactement les seuils, seeds et 50 mocks/galaxie de C2 ;
  - conserve le hotfix de déduplication du CSV gelé ;
  - nettoie explicitement les sentinelles/non-valeurs drpall AVANT sortie et régressions ;
  - rend le chemin exécuté = chemin archivé.

Sorties :
  control_C2a_paired_delta.csv
  control_C2b_paired_delta.csv
  control_C2_regressions.csv
  control_C2_covariate_hygiene.csv
  control_C2_summary.csv

Aucune modification des seuils / aucun pivot.
"""

import argparse
import hashlib
import importlib.util
import os
import sys

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy import stats

SEED = 20260728
A = 1.144
S_IN = 0.0
K = 50
K_OK_MIN = 45
DELTA_EQ = 0.10
N_BOOT = 10000
F_RUNS = [("C2a", 0.3), ("C2b", 0.7)]


def load_baseline_module(path):
    path = os.path.abspath(path)
    spec = importlib.util.spec_from_file_location("instrumental_baseline_ng", path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Impossible de charger le module baseline : {path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    needed = ["iter_real", "baseline_pair"]
    missing = [x for x in needed if not hasattr(mod, x)]
    if missing:
        raise RuntimeError(f"Fonctions manquantes dans {path}: {missing}")
    return mod


def rng_for_galaxy(plateifu, f_coh):
    token = f"{SEED}|{plateifu}|{f_coh}".encode("utf-8")
    digest = hashlib.sha256(token).digest()
    # 128 bits -> SeedSequence, stable et ordre-indépendant.
    entropy = np.frombuffer(digest[:16], dtype=np.uint32).tolist()
    return np.random.default_rng(np.random.SeedSequence(entropy))


def bootstrap_seed(tag):
    digest = hashlib.sha256(f"{SEED}|bootstrap|{tag}".encode("utf-8")).digest()
    entropy = np.frombuffer(digest[:16], dtype=np.uint32).tolist()
    return np.random.default_rng(np.random.SeedSequence(entropy))


def bootstrap_median_ci(arr, tag):
    x = np.asarray(arr, float)
    x = x[np.isfinite(x)]
    if len(x) < 2:
        return np.nan, np.nan
    rng = bootstrap_seed(tag)
    n = len(x)
    meds = np.empty(N_BOOT, float)
    for j in range(N_BOOT):
        meds[j] = np.median(x[rng.integers(0, n, size=n)])
    return tuple(np.percentile(meds, [2.5, 97.5]))


def norm_string_col(a):
    out = []
    for x in a:
        if isinstance(x, (bytes, bytearray)):
            out.append(x.decode("utf-8", "ignore").strip())
        else:
            out.append(str(x).strip())
    return out


def load_drpall(path):
    with fits.open(path, memmap=False) as hdul:
        data = hdul[1].data
        names = {n.lower(): n for n in data.names}
        required = [
            "plateifu", "rfwhm", "nsa_sersic_mass",
            "nsa_z", "nsa_sersic_ba"
        ]
        miss = [x for x in required if x not in names]
        if miss:
            raise RuntimeError(
                "Colonnes drpall manquantes : " + ", ".join(miss) +
                "\nDisponibles (extrait) : " + ", ".join(sorted(names)[:40])
            )
        df = pd.DataFrame({
            "plateifu": norm_string_col(data[names["plateifu"]]),
            "rfwhm": np.asarray(data[names["rfwhm"]], float),
            "nsa_sersic_mass": np.asarray(data[names["nsa_sersic_mass"]], float),
            "nsa_z": np.asarray(data[names["nsa_z"]], float),
            "nsa_sersic_ba": np.asarray(data[names["nsa_sersic_ba"]], float),
        })

    # F12/I-O hygiene: reject contradictory duplicate rows for fields used here.
    dup = df[df.duplicated("plateifu", keep=False)]
    if len(dup):
        bad = []
        for pid, g in dup.groupby("plateifu", sort=True):
            for col in ["rfwhm","nsa_sersic_mass","nsa_z","nsa_sersic_ba"]:
                vals = pd.to_numeric(g[col], errors="coerce").to_numpy(float)
                vals = vals[np.isfinite(vals)]
                if len(np.unique(vals)) > 1:
                    bad.append((pid, col, np.unique(vals).tolist()))
        if bad:
            msg = "\n".join(f"  {p} {c}: {v}" for p,c,v in bad[:20])
            raise RuntimeError(
                "Doublons drpall contradictoires pour les champs C2 :\n" + msg
            )
    df = df.drop_duplicates("plateifu", keep="first").copy()

    # Explicitly convert sentinels / physically invalid catalog values to NaN.
    # These fields are secondary covariates only; delta_ng and its decision rule
    # do not depend on this cleaning.
    rf = pd.to_numeric(df["rfwhm"], errors="coerce").astype(float)
    ma = pd.to_numeric(df["nsa_sersic_mass"], errors="coerce").astype(float)
    zz = pd.to_numeric(df["nsa_z"], errors="coerce").astype(float)
    ba = pd.to_numeric(df["nsa_sersic_ba"], errors="coerce").astype(float)

    df.loc[~(np.isfinite(rf) & (rf > 0)), "rfwhm"] = np.nan
    df.loc[~(np.isfinite(ma) & (ma > 0)), "nsa_sersic_mass"] = np.nan
    df.loc[~(np.isfinite(zz) & (zz > 0)), "nsa_z"] = np.nan
    df.loc[~(np.isfinite(ba) & (ba > 0) & (ba <= 1)), "nsa_sersic_ba"] = np.nan

    return df.set_index("plateifu")


def regression_rows(df, run):
    rows = []
    hygiene = []
    for xcol in ["re_psf", "logMstar", "z", "ba"]:
        yfinite = np.isfinite(df["delta_ng"])
        xfinite = np.isfinite(df[xcol])
        m = yfinite & xfinite
        x = df.loc[m, xcol].to_numpy(float)
        y = df.loc[m, "delta_ng"].to_numpy(float)

        hygiene.append({
            "run": run,
            "covariate": xcol,
            "N_total": len(df),
            "N_delta_finite": int(yfinite.sum()),
            "N_covariate_valid": int(xfinite.sum()),
            "N_used": int(m.sum()),
            "N_excluded_covariate": int((~xfinite).sum()),
        })

        row = {
            "run": run,
            "covariate": xcol,
            "N": len(x),
            "spearman_rho": np.nan,
            "spearman_p": np.nan,
            "ols_slope": np.nan,
            "ols_intercept": np.nan,
            "ols_p": np.nan,
            "ols_r": np.nan,
        }
        if len(x) >= 4 and np.nanstd(x) > 0:
            sp = stats.spearmanr(x, y, nan_policy="omit")
            ols = stats.linregress(x, y)
            row.update({
                "spearman_rho": float(sp.statistic),
                "spearman_p": float(sp.pvalue),
                "ols_slope": float(ols.slope),
                "ols_intercept": float(ols.intercept),
                "ols_p": float(ols.pvalue),
                "ols_r": float(ols.rvalue),
            })
        rows.append(row)
    return rows, hygiene


def classify_equivalence(med, lo, hi):
    if np.isfinite(lo) and np.isfinite(hi) and lo >= -DELTA_EQ and hi <= DELTA_EQ:
        return "EQUIVALENCE_CONFIRMEE"
    if np.isfinite(lo) and np.isfinite(hi) and lo <= 0 <= hi:
        return "OFFSET_NON_DETECTE_NON_EQUIVALENT"
    if np.isfinite(lo) and np.isfinite(hi) and (hi < 0 or lo > 0):
        return "OFFSET_DETECTE"
    return "INDETERMINE"


def run_one(tag, f_coh, baseline, galaxies, frozen, drp):
    obs_map = frozen.set_index("plateifu")["n_g"].astype(float)
    reff_map = frozen.set_index("plateifu")["reff_arcsec"].astype(float)

    rows = []
    for idx, (d, B) in enumerate(galaxies, start=1):
        pid = str(d["plateifu"]).strip()
        if pid not in obs_map.index:
            continue

        rng = rng_for_galaxy(pid, f_coh)
        vals = []
        for _ in range(K):
            on, off, dd = baseline.baseline_pair(
                d, B, s_in=S_IN, A=A, f_coh=f_coh, rng=rng
            )
            if np.isfinite(on):
                vals.append(float(on))

        k_ok = len(vals)
        ng_mock = float(np.mean(vals)) if k_ok >= K_OK_MIN else np.nan
        ng_obs = float(obs_map.loc[pid])
        delta = ng_obs - ng_mock if np.isfinite(ng_mock) else np.nan

        rfwhm = np.nan
        mass = z = ba = np.nan
        if pid in drp.index:
            rr = drp.loc[pid]
            rfwhm = float(rr["rfwhm"])
            mass = float(rr["nsa_sersic_mass"])
            z = float(rr["nsa_z"])
            ba = float(rr["nsa_sersic_ba"])

        reff = float(reff_map.loc[pid])
        re_psf = reff / rfwhm if np.isfinite(reff) and np.isfinite(rfwhm) and rfwhm > 0 else np.nan
        logM = np.log10(mass) if np.isfinite(mass) and mass > 0 else np.nan
        sin_i_proxy = np.sqrt(max(0.0, 1.0 - ba*ba)) if np.isfinite(ba) and 0 <= ba <= 1 else np.nan

        rows.append({
            "plateifu": pid,
            "run": tag,
            "f_coh": f_coh,
            "A": A,
            "s_in": S_IN,
            "K": K,
            "K_ok": k_ok,
            "n_g_obs": ng_obs,
            "n_g_mock": ng_mock,
            "delta_ng": delta,
            "reff_arcsec": reff,
            "rfwhm": rfwhm,
            "re_psf": re_psf,
            "logMstar": logM,
            "z": z,
            "ba": ba,
            "sin_i_proxy": sin_i_proxy,
        })

        if idx % 20 == 0 or idx == len(galaxies):
            print(f"[{tag}] {idx}/{len(galaxies)} galaxies")

    df = pd.DataFrame(rows)
    outfile = f"control_{tag}_paired_delta.csv"
    df.to_csv(outfile, index=False)

    valid = df["delta_ng"].dropna().to_numpy(float)
    med = float(np.median(valid)) if len(valid) else np.nan
    lo, hi = bootstrap_median_ci(valid, tag)
    eq = classify_equivalence(med, lo, hi)

    # Critère déterministe d'insuffisance : Re/PSF uniquement.
    m = np.isfinite(df["delta_ng"]) & np.isfinite(df["re_psf"])
    if int(m.sum()) >= 4:
        sp_re = stats.spearmanr(
            df.loc[m, "re_psf"].to_numpy(float),
            df.loc[m, "delta_ng"].to_numpy(float),
            nan_policy="omit"
        )
        rho_re = float(sp_re.statistic)
        p_re = float(sp_re.pvalue)
    else:
        rho_re = p_re = np.nan

    insufficient = bool(
        np.isfinite(med) and abs(med) >= 0.30
        and np.isfinite(rho_re) and rho_re > 0
        and np.isfinite(p_re) and p_re < 0.05
    )

    print()
    print(f"=== {tag} f_coh={f_coh} ===")
    print(f"N total={len(df)} ; N delta valide={len(valid)} ; K_ok>={K_OK_MIN}: "
          f"{int((df['K_ok'] >= K_OK_MIN).sum())}")
    print(f"mediane(delta_ng = obs-mock) = {med:+.6f}")
    print(f"IC95 bootstrap = [{lo:+.6f}, {hi:+.6f}]")
    print(f"verdict equivalence = {eq}")
    print(f"Spearman(delta_ng, Re/PSF) rho={rho_re:+.6f} p={p_re:.6g}")
    print(f"INSUFFISANCE_FORWARD_MODEL = {'OUI' if insufficient else 'NON'}")
    print(f"-> {outfile}")

    summary = {
        "run": tag,
        "f_coh": f_coh,
        "N_total": len(df),
        "N_valid": len(valid),
        "N_Kok": int((df["K_ok"] >= K_OK_MIN).sum()),
        "median_delta_ng": med,
        "ci95_lo": lo,
        "ci95_hi": hi,
        "equivalence_verdict": eq,
        "re_psf_spearman_rho": rho_re,
        "re_psf_spearman_p": p_re,
        "insufficient_forward_model": insufficient,
    }
    regs, hygiene = regression_rows(df, tag)
    return df, summary, regs, hygiene


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--maps", required=True, help="Répertoire récursif contenant les MAPS")
    ap.add_argument("--frozen", required=True, help="manga_ng_results_v6.csv gelé")
    ap.add_argument("--drpall", required=True, help="drpall-v3_1_1.fits")
    ap.add_argument("--baseline", required=True, help="instrumental_baseline_ng.py")
    args = ap.parse_args()

    baseline = load_baseline_module(args.baseline)
    frozen = pd.read_csv(args.frozen)
    req = ["plateifu", "n_g", "reff_arcsec"]
    miss = [x for x in req if x not in frozen.columns]
    if miss:
        raise RuntimeError(f"Colonnes frozen manquantes : {miss}")
    frozen["plateifu"] = frozen["plateifu"].astype(str).str.strip()

    # Hygiène I/O uniquement : le CSV gelé peut contenir des lignes répétées
    # pour un même plateifu. On ne choisit JAMAIS entre des valeurs discordantes.
    # - répétitions exactement compatibles pour n_g/reff_arcsec -> une ligne canonique
    # - valeurs contradictoires -> arrêt explicite, aucune analyse
    dup = frozen[frozen.duplicated("plateifu", keep=False)].copy()
    if len(dup):
        bad = []
        for pid, g in dup.groupby("plateifu", sort=True):
            ng = pd.to_numeric(g["n_g"], errors="coerce").dropna().to_numpy(float)
            re = pd.to_numeric(g["reff_arcsec"], errors="coerce").dropna().to_numpy(float)
            ng_unique = np.unique(ng)
            re_unique = np.unique(re)
            if len(ng_unique) > 1 or len(re_unique) > 1:
                bad.append((pid, ng_unique.tolist(), re_unique.tolist()))
        if bad:
            msg = "\n".join(
                f"  {pid}: n_g={ngs} reff_arcsec={res}"
                for pid, ngs, res in bad[:20]
            )
            raise RuntimeError(
                "Doublons contradictoires dans le CSV gelé :\n" + msg +
                "\nAucun choix automatique n'est autorisé."
            )
        n_before = len(frozen)
        frozen = frozen.drop_duplicates(subset=["plateifu"], keep="first").copy()
        print(f"[I/O] {n_before-len(frozen)} ligne(s) dupliquée(s) identique(s) "
              f"collapsée(s) ; {len(frozen)} plateifu uniques.")

    if frozen["plateifu"].nunique() != 195:
        raise RuntimeError(
            f"{frozen['plateifu'].nunique()} plateifu uniques dans frozen ; attendu exactement 195."
        )

    drp = load_drpall(args.drpall)
    galaxies = list(baseline.iter_real(args.maps, args.frozen))
    print(f"N galaxies exploitables via baseline = {len(galaxies)}")

    all_reg = []
    all_hygiene = []
    summaries = []
    for tag, fcoh in F_RUNS:
        _, summ, regs, hygiene = run_one(tag, fcoh, baseline, galaxies, frozen, drp)
        summaries.append(summ)
        all_reg.extend(regs)
        all_hygiene.extend(hygiene)

    pd.DataFrame(all_reg).to_csv("control_C2_regressions.csv", index=False)
    pd.DataFrame(all_hygiene).to_csv("control_C2_covariate_hygiene.csv", index=False)
    pd.DataFrame(summaries).to_csv("control_C2_summary.csv", index=False)

    print()
    print("=== RÉGRESSIONS C2 ===")
    regdf = pd.DataFrame(all_reg)
    for _, r in regdf.iterrows():
        print(
            f"{r['run']} {r['covariate']:8s}: "
            f"Spearman rho={r['spearman_rho']:+.4f} p={r['spearman_p']:.4g} | "
            f"OLS pente={r['ols_slope']:+.6g} intercept={r['ols_intercept']:+.6g} "
            f"p={r['ols_p']:.4g} N={int(r['N'])}"
        )

    print()
    print("-> control_C2a_paired_delta.csv")
    print("-> control_C2b_paired_delta.csv")
    print("-> control_C2_regressions.csv")
    print("-> control_C2_covariate_hygiene.csv")
    print("-> control_C2_summary.csv")


if __name__ == "__main__":
    main()
