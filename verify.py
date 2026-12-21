#!/usr/bin/env python3
"""Verify this repository against the hashes frozen on 31 August 2026.

Standard library only. Checks:
  1. archive/MANIFEST_PRODUCTS_SHA256.txt (the four top-level archive files);
  2. every archived copy listed in archive/MANIFEST_F12_FILES.csv;
  3. the raw B2 run output against the hash recorded in PROVENANCE.md;
  4. optionally, the 195 MaNGA MAPS files (--maps DIR) and drpall (--drpall FILE).
Exit code 0 if everything checked passes, 1 otherwise.
"""
import argparse, csv, hashlib, os, sys

ROOT = os.path.dirname(os.path.abspath(__file__))
B2_OUTPUT = ("b2_run/stage_baseline_L0.csv",
             "030f4834778b0d36ad9205b51a39a362812e5ffe0ce9de98294cd71b550b5057")

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def check(label, path, expected, results):
    if not os.path.exists(path):
        results.append(("MISSING", label)); return
    results.append(("PASS" if sha256(path) == expected else "FAIL", label))

def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--maps", help="directory holding the 195 MAPS .fits.gz files")
    ap.add_argument("--drpall", help="path to drpall-v3_1_1.fits")
    a = ap.parse_args()
    res = []
    arch = os.path.join(ROOT, "archive")
    with open(os.path.join(arch, "MANIFEST_PRODUCTS_SHA256.txt"), encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if line:
                digest, name = line.split(None, 1)
                check("archive/" + name, os.path.join(arch, name), digest, res)
    with open(os.path.join(arch, "MANIFEST_F12_FILES.csv"), encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            if r["role"].endswith("_archived_copy"):
                rel = r["relative_path"].replace("\\", "/")
                check("archive/" + rel, os.path.join(arch, rel), r["sha256"], res)
            elif r["role"] == "input_MAPS" and a.maps:
                name = r["path"].replace("\\", "/").split("/")[-1]
                check("maps/" + name, os.path.join(a.maps, name), r["sha256"], res)
            elif r["role"] == "input_drpall" and a.drpall:
                check("drpall", a.drpall, r["sha256"], res)
    check(B2_OUTPUT[0], os.path.join(ROOT, B2_OUTPUT[0]), B2_OUTPUT[1], res)
    for status, label in res:
        print(f"{status:8} {label}")
    bad = [r for r in res if r[0] != "PASS"]
    print(f"{len(res) - len(bad)} PASS, {len(bad)} not passing")
    return 1 if bad else 0

if __name__ == "__main__":
    sys.exit(main())
