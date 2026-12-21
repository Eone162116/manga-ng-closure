#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
reconcile_C3_primary_f03.py
===========================

Réconciliation F12 de C3 — AUCUN nouveau mock.

Source primaire : control_C2a_paired_delta.csv
  s_in=0, A=1.144, f_coh=0.3 (branche PRIMAIRE)
Source secondaire facultative : control_C2b_paired_delta.csv
  s_in=0, A=1.144, f_coh=0.7

Règles C3 inchangées :
- Re/PSF = colonne re_psf déjà calculée dans C2
- bornes q33/q66 déterminées une fois sur Re/PSF valide
- statistique par tercile = médiane
- D = med(t0)-med(t2)
- bootstrap galaxie N=10 000
- claim primaire : borne basse IC95(D_obs)>0 ET borne basse IC95(D_mock_f03)>0
- D_obs-D_mock descriptif uniquement ; aucune équivalence
"""

import argparse, hashlib
import numpy as np
import pandas as pd

SEED = 20260728
N_BOOT = 10000

def rng(tag):
    d = hashlib.sha256(f"{SEED}|{tag}".encode()).digest()
    ent = np.frombuffer(d[:16], dtype=np.uint32).tolist()
    return np.random.default_rng(np.random.SeedSequence(ent))

def boot_D(v0, v2, tag):
    v0 = np.asarray(v0, float); v2 = np.asarray(v2, float)
    v0 = v0[np.isfinite(v0)]; v2 = v2[np.isfinite(v2)]
    r = rng(tag)
    out = np.empty(N_BOOT)
    for k in range(N_BOOT):
        a = v0[r.integers(0,len(v0),len(v0))]
        b = v2[r.integers(0,len(v2),len(v2))]
        out[k] = np.median(a)-np.median(b)
    return float(np.percentile(out,2.5)), float(np.percentile(out,97.5)), out

def check_model(df, f_expected):
    for col,val in [("A",1.144),("s_in",0.0),("f_coh",f_expected)]:
        if col in df.columns:
            x = pd.to_numeric(df[col],errors="coerce").dropna().unique()
            if len(x) and not np.allclose(x,val):
                raise RuntimeError(f"{col} inattendu: {x}; attendu {val}")

def calc(df, q33, q66, label):
    re = pd.to_numeric(df.re_psf, errors="coerce").to_numpy(float)
    obs = pd.to_numeric(df.n_g_obs, errors="coerce").to_numpy(float)
    mock = pd.to_numeric(df.n_g_mock, errors="coerce").to_numpy(float)

    t = np.full(len(df), -1, int)
    good = np.isfinite(re) & (re>0)
    t[good & (re<q33)] = 0
    t[good & (re>=q33) & (re<q66)] = 1
    t[good & (re>=q66)] = 2

    O=[obs[(t==i)&np.isfinite(obs)] for i in range(3)]
    M=[mock[(t==i)&np.isfinite(mock)] for i in range(3)]
    om=[float(np.median(x)) for x in O]
    mm=[float(np.median(x)) for x in M]
    Do=om[0]-om[2]; Dm=mm[0]-mm[2]
    olo,ohi,obsbs=boot_D(O[0],O[2],f"{label}|obs")
    mlo,mhi,mockbs=boot_D(M[0],M[2],f"{label}|mock")
    diff=Do-Dm
    dbs=obsbs-mockbs
    dlo,dhi=np.percentile(dbs,[2.5,97.5])
    return {
        "branch":label, "q33_re_psf":q33, "q66_re_psf":q66,
        "N_repsf_valid":int(good.sum()),
        "N_obs_t0":len(O[0]),"N_obs_t1":len(O[1]),"N_obs_t2":len(O[2]),
        "med_obs_t0":om[0],"med_obs_t1":om[1],"med_obs_t2":om[2],
        "D_obs":Do,"D_obs_ci95_lo":olo,"D_obs_ci95_hi":ohi,
        "hierarchy_obs":bool(olo>0),
        "N_mock_t0":len(M[0]),"N_mock_t1":len(M[1]),"N_mock_t2":len(M[2]),
        "med_mock_t0":mm[0],"med_mock_t1":mm[1],"med_mock_t2":mm[2],
        "D_mock":Dm,"D_mock_ci95_lo":mlo,"D_mock_ci95_hi":mhi,
        "hierarchy_mock":bool(mlo>0),
        "D_obs_minus_D_mock":diff,
        "Ddiff_ci95_lo_descriptive":float(dlo),
        "Ddiff_ci95_hi_descriptive":float(dhi),
        "C3_HIERARCHY_CLAIM":bool(olo>0 and mlo>0),
    }

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--c2a",required=True)
    ap.add_argument("--c2b")
    args=ap.parse_args()

    a=pd.read_csv(args.c2a)
    need={"re_psf","n_g_obs","n_g_mock"}
    if not need.issubset(a.columns):
        raise RuntimeError(f"C2a colonnes manquantes: {sorted(need-set(a.columns))}")
    check_model(a,0.3)

    re=pd.to_numeric(a.re_psf,errors="coerce").to_numpy(float)
    good=np.isfinite(re)&(re>0)
    q33,q66=np.percentile(re[good],[33,66])

    rows=[calc(a,q33,q66,"PRIMARY_fcoh_0.3")]

    if args.c2b:
        b=pd.read_csv(args.c2b)
        check_model(b,0.7)
        rows.append(calc(b,q33,q66,"SECONDARY_fcoh_0.7"))

    out=pd.DataFrame(rows)
    out.to_csv("control_C3_tercile_D_reconciled.csv",index=False)

    print("=== C3 RÉCONCILIÉ ===")
    print(f"q33={q33:.6f} q66={q66:.6f} N_RePSF={int(good.sum())}")
    for r in rows:
        print()
        print(r["branch"])
        print(f"OBS  D={r['D_obs']:+.6f} IC95[{r['D_obs_ci95_lo']:+.6f},{r['D_obs_ci95_hi']:+.6f}]")
        print(f"MOCK D={r['D_mock']:+.6f} IC95[{r['D_mock_ci95_lo']:+.6f},{r['D_mock_ci95_hi']:+.6f}]")
        print(f"CLAIM={'OUI' if r['C3_HIERARCHY_CLAIM'] else 'NON'}")
        print(f"DESCRIPTIF Dobs-Dmock={r['D_obs_minus_D_mock']:+.6f} "
              f"IC95[{r['Ddiff_ci95_lo_descriptive']:+.6f},{r['Ddiff_ci95_hi_descriptive']:+.6f}]")
    print("\n-> control_C3_tercile_D_reconciled.csv")

if __name__=="__main__":
    main()
