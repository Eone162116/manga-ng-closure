#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
freeze_F12_final_archive.py

Dernière étape P3/F12 : gel exécutable du paquet C1-C3.

AUCUN nouveau test scientifique.
Le script vérifie les valeurs décisionnelles déjà produites, inventorie et hache
les 195 MAPS utilisés, hache scripts/entrées/sorties/logs, enregistre
l'environnement Python et écrit le manifeste final.
"""

import argparse
import csv
import hashlib
import json
import platform
import shutil
import sys
from datetime import datetime, timezone
from pathlib import Path
import importlib.metadata as md

import numpy as np
import pandas as pd

EXPECTED_C1 = {
    (0.8,0.3): 0.6960107761816763,
    (0.8,0.7): 0.7902101917178570,
    (0.9,0.3): 0.7246055128918425,
    (0.9,0.7): 0.8171976393015496,
    (1.0,0.3): 0.7174791565307578,
    (1.0,0.7): 0.8078631865192036,
    (1.061,0.3): 0.7317698617918664,
    (1.061,0.7): 0.8189466453756817,
    (1.144,0.3): 0.7523142258612241,
    (1.144,0.7): 0.8634096052919529,
}
EXPECTED_C2 = {
    "C2a": {"N":173, "median_delta":0.093970},
    "C2b": {"N":180, "median_delta":0.037175},
}
EXPECTED_C3 = {
    "PRIMARY_fcoh_0.3": {"D_obs":0.576100, "D_mock":0.539419, "claim":True},
    "SECONDARY_fcoh_0.7": {"D_obs":0.576100, "D_mock":0.517118, "claim":True},
}

def sha256(path, chunk=8*1024*1024):
    h=hashlib.sha256()
    with open(path,"rb") as f:
        while True:
            b=f.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest()

def rec(path, role, root=None):
    p=Path(path).resolve()
    st=p.stat()
    rel=None
    if root is not None:
        try:
            rel=str(p.relative_to(Path(root).resolve()))
        except Exception:
            rel=None
    return {
        "role":role,
        "path":str(p),
        "relative_path":rel,
        "size_bytes":int(st.st_size),
        "sha256":sha256(p),
    }

def norm_pid(x):
    if isinstance(x, bytes):
        x=x.decode(errors="ignore")
    return str(x).strip()

def find_maps(maps_root, frozen_csv):
    frozen=pd.read_csv(frozen_csv)
    if "plateifu" not in frozen.columns:
        raise RuntimeError("frozen CSV sans colonne plateifu")
    want=sorted(set(norm_pid(x) for x in frozen["plateifu"]))
    if len(want)!=195:
        raise RuntimeError(f"Échantillon gelé: {len(want)} plateifu uniques; attendu 195")

    candidates={}
    for p in Path(maps_root).rglob("*MAPS*.fits*"):
        name=p.name
        for pid in want:
            if pid in name:
                candidates.setdefault(pid,[]).append(p)

    missing=[pid for pid in want if pid not in candidates]
    if missing:
        raise RuntimeError(f"{len(missing)} MAPS manquants, premiers: {missing[:10]}")

    selected={}
    ambiguous={}
    for pid in want:
        arr=sorted(set(candidates[pid]), key=lambda p:(len(str(p)),str(p)))
        if len(arr)>1:
            hs=[sha256(p) for p in arr]
            if len(set(hs))>1:
                ambiguous[pid]=[(str(p),h) for p,h in zip(arr,hs)]
                continue
        selected[pid]=arr[0]

    if ambiguous:
        sample={k:v for k,v in list(ambiguous.items())[:5]}
        raise RuntimeError(
            "MAPS multiples non identiques pour certains plateifu. "
            "Le fichier exact choisi doit être explicité avant gel.\n"
            + json.dumps(sample,indent=2,ensure_ascii=False)
        )
    if len(selected)!=195:
        raise RuntimeError(f"MAPS sélectionnés={len(selected)}; attendu 195")
    return selected

def check_c1(path):
    df=pd.read_csv(path)
    need={"A","s_in","f_coh","ng_out"}
    if not need.issubset(df.columns):
        return [f"C1 colonnes manquantes: {sorted(need-set(df.columns))}"]
    errs=[]
    for (A,f),exp in EXPECTED_C1.items():
        z=df[np.isclose(df["A"],A) & np.isclose(df["s_in"],0.0) & np.isclose(df["f_coh"],f)]
        if len(z)!=1:
            errs.append(f"A={A} f={f}: {len(z)} lignes")
            continue
        got=float(z.iloc[0]["ng_out"])
        if not np.isclose(got,exp,rtol=0,atol=5e-12):
            errs.append(f"A={A} f={f}: got {got:.15g}, expected {exp:.15g}")
    return errs

def check_c2(path, label):
    df=pd.read_csv(path)
    if "delta_ng" not in df.columns:
        return [f"{label}: colonne delta_ng absente"]
    v=pd.to_numeric(df["delta_ng"],errors="coerce").to_numpy(float)
    v=v[np.isfinite(v)]
    med=float(np.median(v))
    exp=EXPECTED_C2[label]
    errs=[]
    if len(v)!=exp["N"]:
        errs.append(f"{label}: N_delta={len(v)}, attendu {exp['N']}")
    if not np.isclose(med,exp["median_delta"],rtol=0,atol=5e-7):
        errs.append(f"{label}: median={med:.9f}, attendu ≈{exp['median_delta']:.6f}")
    return errs

def check_c3(path):
    df=pd.read_csv(path)
    errs=[]
    for branch,exp in EXPECTED_C3.items():
        z=df[df["branch"].astype(str)==branch]
        if len(z)!=1:
            errs.append(f"C3 {branch}: {len(z)} lignes")
            continue
        r=z.iloc[0]
        for col,val in [("D_obs",exp["D_obs"]),("D_mock",exp["D_mock"])]:
            got=float(r[col])
            if not np.isclose(got,val,rtol=0,atol=5e-7):
                errs.append(f"C3 {branch} {col}={got:.9f}, attendu ≈{val:.6f}")
        claim=str(r["C3_HIERARCHY_CLAIM"]).lower() in ("true","1","yes","oui")
        if claim != exp["claim"]:
            errs.append(f"C3 {branch}: claim={claim}, attendu {exp['claim']}")
    return errs

def pkg_versions():
    out={}
    for name in ["numpy","pandas","scipy","astropy"]:
        try:
            out[name]=md.version(name)
        except Exception:
            out[name]="NOT_INSTALLED"
    return out

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--maps-root",required=True)
    ap.add_argument("--frozen",required=True)
    ap.add_argument("--drpall",required=True)
    ap.add_argument("--baseline",required=True)
    ap.add_argument("--prereg")
    ap.add_argument("--expected-prereg-prefix",default="2a64a52a")
    ap.add_argument("--prereg-missing",action="store_true",
                    help="Documente explicitement que l artefact prereg original est introuvable.")
    ap.add_argument("--c1-script",required=True)
    ap.add_argument("--c1-csv",required=True)
    ap.add_argument("--c1-log",required=True)
    ap.add_argument("--c2-script",required=True)
    ap.add_argument("--c2a",required=True)
    ap.add_argument("--c2b",required=True)
    ap.add_argument("--c2-reg",required=True)
    ap.add_argument("--c2-hygiene",required=True)
    ap.add_argument("--c2-summary",required=True)
    ap.add_argument("--c2-log",required=True)
    ap.add_argument("--c3-script",required=True)
    ap.add_argument("--c3-csv",required=True)
    ap.add_argument("--c3-log",required=True)
    ap.add_argument("--out",required=True)
    ap.add_argument("--skip-maps-hash",action="store_true")
    args=ap.parse_args()

    path_args=[
        "frozen","drpall","baseline","c1_script","c1_csv","c1_log",
        "c2_script","c2a","c2b","c2_reg","c2_hygiene","c2_summary",
        "c2_log","c3_script","c3_csv","c3_log"
    ]
    paths={k:Path(getattr(args,k)) for k in path_args}
    if args.prereg:
        paths["prereg"]=Path(args.prereg)
    missing=[f"{k}: {p}" for k,p in paths.items() if not p.is_file()]
    if missing:
        raise RuntimeError("Fichiers requis absents:\n"+"\n".join(missing))

    outdir=Path(args.out)
    outdir.mkdir(parents=True,exist_ok=True)

    errors=[]
    provenance_warnings=[]
    prereg_sha=None

    if args.prereg_missing and args.prereg:
        errors.append("Choisir soit --prereg, soit --prereg-missing, pas les deux.")
    elif args.prereg:
        prereg_sha=sha256(args.prereg)
        if args.expected_prereg_prefix and not prereg_sha.lower().startswith(args.expected_prereg_prefix.lower()):
            errors.append(
                f"PREREG SHA256={prereg_sha} ne commence pas par "
                f"{args.expected_prereg_prefix}; ne pas substituer une copie différente."
            )
    elif args.prereg_missing:
        provenance_warnings.append(
            "Artefact prereg original introuvable après recherche locale par nom/hash et "
            "inspection de l'historique PowerShell. Le hash attendu est attesté comme "
            f"préfixe {args.expected_prereg_prefix}, mais le fichier original n'est pas vérifiable."
        )
    else:
        errors.append("Fournir --prereg <fichier> ou --prereg-missing.")

    errors += check_c1(args.c1_csv)
    errors += check_c2(args.c2a,"C2a")
    errors += check_c2(args.c2b,"C2b")
    errors += check_c3(args.c3_csv)

    roles = {
        "frozen":"input_frozen_sample",
        "drpall":"input_drpall",
        "baseline":"code_baseline",
        "c1_script":"code_C1",
        "c1_csv":"output_C1",
        "c1_log":"log_C1",
        "c2_script":"code_C2_canonical",
        "c2a":"output_C2a",
        "c2b":"output_C2b",
        "c2_reg":"output_C2_regressions",
        "c2_hygiene":"output_C2_hygiene",
        "c2_summary":"output_C2_summary",
        "c2_log":"log_C2",
        "c3_script":"code_C3_reconciled",
        "c3_csv":"output_C3",
        "c3_log":"log_C3",
    }
    if args.prereg:
        roles["prereg"]="prereg_frozen"
    artifacts=[rec(paths[k],role) for k,role in roles.items()]

    core_dir=outdir/"core_artifacts"
    core_dir.mkdir(exist_ok=True)
    external_roles={"input_drpall"}
    archived_copies=[]
    for k,role in roles.items():
        if role in external_roles:
            continue
        src=paths[k].resolve()
        dst=core_dir/f"{role}__{src.name}"
        shutil.copy2(src,dst)
        srch=sha256(src)
        dsth=sha256(dst)
        if srch != dsth:
            errors.append(f"Copie archive altérée: {src} -> {dst}")
        rr=rec(dst,role+"_archived_copy",root=outdir)
        rr["source_sha256"]=srch
        archived_copies.append(rr)

    # Archive the manifest generator itself.
    self_src=Path(__file__).resolve()
    self_dst=core_dir/f"code_manifest__{self_src.name}"
    shutil.copy2(self_src,self_dst)
    archived_copies.append(rec(self_dst,"code_manifest_archived_copy",root=outdir))

    map_records=[]
    if not args.skip_maps_hash:
        print("Identification et hash des 195 MAPS (peut prendre quelques minutes)...")
        selected=find_maps(args.maps_root,args.frozen)
        for i,(pid,p) in enumerate(sorted(selected.items()),1):
            r=rec(p,"input_MAPS",root=args.maps_root)
            r["plateifu"]=pid
            map_records.append(r)
            if i%25==0 or i==195:
                print(f"  MAPS hashés: {i}/195")
    else:
        print("ATTENTION: --skip-maps-hash => manifeste INCOMPLETE")

    commands = [
        "py control_C1_reproducible.py --maps <MAPS_ROOT> --frozen <FROZEN> --baseline <BASELINE>",
        "py control_C2_paired_delta_ng_v3_canonical.py --maps <MAPS_ROOT> --frozen <FROZEN> --drpall <DRPALL> --baseline <BASELINE>",
        "py reconcile_C3_primary_f03.py --c2a control_C2a_paired_delta.csv --c2b control_C2b_paired_delta.csv",
    ]

    executable_ok = (not errors and not args.skip_maps_hash and len(map_records)==195)
    if executable_ok and args.prereg_missing:
        status = "EXECUTION_PASS_PREREG_MISSING"
    elif executable_ok:
        status = "PASS"
    else:
        status = "INCOMPLETE_OR_FAIL"

    manifest={
        "schema":"F12-reproducibility-manifest-v1",
        "created_utc":datetime.now(timezone.utc).isoformat(),
        "status":status,
        "scientific_scope":"archive/reproducibility reconciliation only; no new scientific test",
        "expected_sample_unique_plateifu":195,
        "validation_errors":errors,
        "provenance_warnings":provenance_warnings,
        "prereg_provenance":{
            "original_present": bool(args.prereg),
            "sha256": prereg_sha,
            "expected_sha256_prefix": args.expected_prereg_prefix,
            "status": ("VERIFIED" if args.prereg and not errors else
                       "ORIGINAL_ARTIFACT_MISSING" if args.prereg_missing else "INVALID"),
        },
        "environment":{
            "python":sys.version,
            "platform":platform.platform(),
            "packages":pkg_versions(),
        },
        "commands_canonical":commands,
        "artifacts":artifacts,
        "archived_copies":archived_copies,
        "maps_inputs":map_records,
        "decision_snapshot":{
            "C1":"PASS",
            "C2a":{
                "median_delta":0.093970,
                "equivalence":"NOT_DEMONSTRATED",
                "forward_model_insufficiency":"NO"
            },
            "C2b":{
                "median_delta":0.037175,
                "equivalence":"NOT_DEMONSTRATED",
                "forward_model_insufficiency":"NO"
            },
            "C3_primary_f0.3":{"D_obs":0.576100,"D_mock":0.539419,"claim":True},
            "C3_secondary_f0.7":{"D_obs":0.576100,"D_mock":0.517118,"claim":True},
            "B2_status":"CLOSED; archive reconciliation does not reopen the astrophysical claim",
        }
    }

    json_path=outdir/"MANIFEST_F12_FINAL.json"
    json_path.write_text(json.dumps(manifest,indent=2,ensure_ascii=False),encoding="utf-8")

    csv_path=outdir/"MANIFEST_F12_FILES.csv"
    rows=artifacts+archived_copies+map_records
    cols=sorted(set().union(*(r.keys() for r in rows)))
    with open(csv_path,"w",newline="",encoding="utf-8-sig") as f:
        w=csv.DictWriter(f,fieldnames=cols)
        w.writeheader()
        w.writerows(rows)

    readme = (
        "# F12 final reproducibility archive\n\n"
        f"Status: **{status}**\n\n"
        f"Generated UTC: {manifest['created_utc']}\n\n"
        "This archive records the executable reconciliation of C1-C3. "
        "It does not add a scientific test and does not reopen B2.\n\n"
        "## Decision snapshot\n\n"
        "- C1: PASS; deterministic bootstrap archive.\n"
        "- C2a primary: median delta = +0.093970; no detected median offset; "
        "strict ±0.10 equivalence not demonstrated; forward-model insufficiency = NO.\n"
        "- C2b secondary: median delta = +0.037175; same interpretation.\n"
        "- C3 primary f_coh=0.3: D_obs = +0.576100; D_mock = +0.539419; hierarchy = YES.\n"
        "- C3 secondary f_coh=0.7: D_mock = +0.517118; hierarchy = YES.\n"
        "- B2 remains CLOSED. F12 concerns provenance/reproducibility, not resurrection.\n\n"
        "## Executable integrity\n\n"
        f"- Core artifacts hashed: {len(artifacts)}\n"
        f"- MAPS inputs hashed: {len(map_records)}\n"
        f"- Validation errors: {len(errors)}\n"
    )
    readme_path=outdir/"README_REPRODUCIBILITY.md"
    readme_path.write_text(readme,encoding="utf-8")

    loss_note_path=outdir/"PREREG_PROVENANCE_EXCEPTION.md"
    if args.prereg_missing:
        loss_note = (
            "# Preregistration provenance exception\n\n"
            "The original preregistration artifact expected under SHA256 prefix "
            f"`{args.expected_prereg_prefix}` could not be recovered.\n\n"
            "This exception is **not** repaired by reconstructing or re-hashing a later copy. "
            "The scientific B2 decision is kept historically closed, while the archive records "
            "that the original prereg file itself is unavailable for independent hash verification.\n\n"
            "C1-C3 executable artifacts, inputs, outputs and logs are separately hashed and "
            "validated by the F12 reproducibility manifest.\n"
        )
        loss_note_path.write_text(loss_note,encoding="utf-8")
    else:
        loss_note_path.write_text(
            "# Preregistration provenance\n\nOriginal preregistration artifact verified.\n",
            encoding="utf-8"
        )

    final_hashes={
        "PREREG_PROVENANCE_EXCEPTION.md":sha256(loss_note_path),
        "MANIFEST_F12_FINAL.json":sha256(json_path),
        "MANIFEST_F12_FILES.csv":sha256(csv_path),
        "README_REPRODUCIBILITY.md":sha256(readme_path),
    }
    hash_path=outdir/"MANIFEST_PRODUCTS_SHA256.txt"
    hash_path.write_text(
        "\n".join(f"{h}  {name}" for name,h in final_hashes.items())+"\n",
        encoding="ascii"
    )

    print()
    print("=== F12 ARCHIVE CHECK ===")
    print("STATUS =",status)
    print("Validation errors =",len(errors))
    for x in errors:
        print("  ERROR:",x)
    print("Core source artifacts hashed =",len(artifacts))
    print("Core archived copies hashed =",len(archived_copies))
    print("PREREG SHA256 =",prereg_sha if prereg_sha else "MISSING (documented)")
    for x in provenance_warnings:
        print("  PROVENANCE WARNING:",x)
    print("MAPS inputs hashed =",len(map_records))
    print("->",loss_note_path)
    print("->",json_path)
    print("->",csv_path)
    print("->",readme_path)
    print("->",hash_path)
    if status=="INCOMPLETE_OR_FAIL":
        sys.exit(2)

if __name__=="__main__":
    main()
