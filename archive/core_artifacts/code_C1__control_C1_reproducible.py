#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
control_C1_reproducible.py
==========================

Réconciliation P3/F12 de C1.
Aucun changement du forward model ni des critères C1.

Le module instrumental_baseline_ng.py est importé tel quel.
Avant chaque appel à _run_baseline, le RNG global numpy est seedé
explicitement afin de rendre déterministe le bootstrap `_summ`, qui
utilise np.random.choice. Le RNG du forward model reste celui du module
(SEED+11) comme dans le run initial.

Sorties :
  stage_baseline_L0_A_*.csv
  control_C1_Asweep_reconciled.csv
"""

import argparse, importlib.util, os, hashlib
import numpy as np
import pandas as pd

A_GRID=[0.8,0.9,1.0,1.061,1.144]

def loadmod(path):
    spec=importlib.util.spec_from_file_location("ibl",os.path.abspath(path))
    m=importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    for x in ["iter_real","_run_baseline","SEED"]:
        if not hasattr(m,x): raise RuntimeError(f"module baseline sans {x}")
    return m

def seed_for_A(seed,A):
    d=hashlib.sha256(f"{seed}|C1-bootstrap|{A}".encode()).digest()
    return int.from_bytes(d[:4],"little")

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--maps",required=True)
    ap.add_argument("--frozen",required=True)
    ap.add_argument("--baseline",required=True)
    args=ap.parse_args()

    m=loadmod(args.baseline)
    galaxies=list(m.iter_real(args.maps,args.frozen))
    if len(galaxies)!=195:
        raise RuntimeError(f"N galaxies={len(galaxies)}; attendu 195")
    print("N galaxies exploitables =",len(galaxies))

    allrows=[]
    for A in A_GRID:
        bseed=seed_for_A(m.SEED,A)
        np.random.seed(bseed)  # rend uniquement `_summ` déterministe
        df=m._run_baseline(galaxies,A,m.SEED+11)
        df.insert(0,"A",A)
        name=f"stage_baseline_L0_A_{str(A).replace('.','p')}_reconciled.csv"
        df.to_csv(name,index=False)
        allrows.append(df)
        z=df[df.s_in==0.0]
        print(f"A={A}: bootstrap_seed={bseed}")
        for _,r in z.iterrows():
            print(f"  f={r.f_coh}: ng={r.ng_out:+.12f} IC95[{r.ci_lo:+.12f},{r.ci_hi:+.12f}] N={int(r.N)}")

    out=pd.concat(allrows,ignore_index=True)
    out.to_csv("control_C1_Asweep_reconciled.csv",index=False)
    print("-> control_C1_Asweep_reconciled.csv")

if __name__=="__main__":
    main()
