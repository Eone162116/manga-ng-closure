#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
instrumental_baseline_ng.py
===========================
Budget instrumental de n_g, brique caveat-2 : que produit le pipeline n_g quand
on injecte une baseline « disque ordinaire » (champ non-circulaire de pente de
variance intrinseque s_in controlee) vue par PSF reelle + tessellation BINID +
bruit apparie ? Repond a : existe-t-il une baseline ordinaire (s_in <= 0) qui
forward-modele vers le signal observe/corrige (+0.6) ?

CONFORME AU PRE-ENREGISTREMENT :
  PREREG_baseline_L0_ng_v1.md  (hash + horodatage consignes au gel)

Le kernel forward-model (I/O MAPS, bornes d'anneau, estimateur n_g v6) est
REPRIS VERBATIM de degeneracy_m3_tiltedring.py (regle F12 : pas de
re-implementation de memoire). Seule build_baseline_field est nouvelle : elle
corrige le canal incoherent du mock existant (qui etait radialement plat) pour
porter la meme enveloppe radiale que le canal coherent.

Usage (Windows, donnees reelles) :
  python instrumental_baseline_ng.py --maps "C:\\Users\\Utilisateur\\Downloads" ^
         --frozen manga_ng_results_v6.csv --stage calib
  puis --stage baseline
Validation logique sans donnees reelles (auto-genere des MAPS synthetiques) :
  python instrumental_baseline_ng.py --stage validate

Auteur : E. Michon / assistance Claude. 27/08/2026.
"""

import os, sys, glob, argparse, datetime
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy import stats, ndimage
import warnings
warnings.filterwarnings('ignore')

# ======================================================================
# ============ KERNEL GELE — copie verbatim de degeneracy_m3 ===========
# ============ NE PAS EDITER. Sur ta machine tu peux a la  =============
# ============ place faire : from degeneracy_m3_tiltedring import * ====
# ======================================================================
N_ANNULI      = 6
PCTILE_LO     = 10
PCTILE_HI     = 90
N_MIN_BINS    = 4
MASK_BIT      = 2**30
SPAXEL_ARCSEC = 0.5
SEED          = 20260728


def load_maps(path):
    """Charge les extensions necessaires d'un MAPS DAP HYB10."""
    with fits.open(path, memmap=False) as f:
        hdr    = f[0].header
        binid  = f['BINID'].data[0].astype(int)
        bl     = f['BIN_LWELLCOO'].data
        sp     = f['SPX_ELLCOO'].data
        d = dict(
            plateifu = hdr.get('PLATEIFU', os.path.basename(path)),
            mangaid  = hdr.get('MANGAID', 'unknown'),
            reff     = float(hdr.get('REFF', np.nan)),
            rfwhm    = float(hdr.get('RFWHM', np.nan)),
            binid    = binid,
            bin_rre  = bl[1],
            bin_th   = bl[3],
            spx_rre  = sp[1],
            spx_th   = sp[3],
            area     = f['BIN_AREA'].data,
            vel      = f['STELLAR_VEL'].data,
            ivar     = f['STELLAR_VEL_IVAR'].data,
            mask     = f['STELLAR_VEL_MASK'].data,
        )
        try:
            d['flux'] = f['SPX_MFLUX'].data
        except KeyError:
            d['flux'] = np.ones_like(d['vel'])
    return d


def bins_from_maps(d):
    """Table des bins Voronoi uniques (un enregistrement par BINID valide)."""
    binid = d['binid']
    uniq = np.unique(binid[binid >= 0])
    r, th, v, ve, ar, bid = [], [], [], [], [], []
    for b in uniq:
        ys, xs = np.where(binid == b)
        y0, x0 = ys[0], xs[0]
        if (d['mask'][y0, x0] & MASK_BIT) or d['ivar'][y0, x0] <= 0:
            continue
        r.append(d['bin_rre'][y0, x0]); th.append(d['bin_th'][y0, x0])
        v.append(d['vel'][y0, x0]);     ve.append(1.0/np.sqrt(d['ivar'][y0, x0]))
        ar.append(d['area'][y0, x0]);   bid.append(b)
    if len(r) < 12:
        return None
    return dict(r=np.array(r), th=np.array(th), v=np.array(v),
                ve=np.array(ve), area=np.array(ar), bid=np.array(bid))


def ring_edges(r):
    lo, hi = np.percentile(r, PCTILE_LO), np.percentile(r, PCTILE_HI)
    if not np.isfinite(lo) or not np.isfinite(hi) or hi <= lo:
        return None
    return np.linspace(lo, hi, N_ANNULI + 1)


def ng_v6(B):
    """Reproduit l'estimateur fiduciel v6 (ordre 1 global, variance ponderee aire)."""
    th = np.radians(B['th'])
    X = np.column_stack([np.cos(th), np.sin(th), np.ones(len(th))])
    c, *_ = np.linalg.lstsq(X, B['v'], rcond=None)
    resid = B['v'] - X @ c
    edges = ring_edges(B['r'])
    if edges is None:
        return np.nan
    rr, vc, nn = [], [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        a = (B['r'] >= lo) & (B['r'] < hi)
        n = int(a.sum())
        if n < N_MIN_BINS:
            continue
        w = B['area'][a] / B['area'][a].sum()
        vo = np.average(resid[a]**2, weights=w) - np.average(resid[a], weights=w)**2
        vn = np.average(B['ve'][a]**2, weights=w)
        if vo - vn <= 0:
            continue
        rr.append(np.average(B['r'][a], weights=B['area'][a]))
        vc.append(vo - vn); nn.append(n)
    if len(rr) < 3:
        return np.nan
    lr, lv = np.log(rr), np.log(vc)
    w = np.array(nn, float) / 2.0
    X2 = np.column_stack([lr, np.ones(len(lr))])
    XtW = X2.T @ np.diag(w)
    try:
        beta = np.linalg.solve(XtW @ X2, XtW @ lv)
    except np.linalg.LinAlgError:
        return np.nan
    return float(beta[0])
# ======================================================================
# ==================== FIN DU KERNEL GELE ==============================
# ======================================================================


# ----------------------------------------------------------------------
# NOUVEAU : baseline disque ordinaire, pente de variance controlee s_in.
# Correction au mock existant : le canal incoherent porte la MEME enveloppe
# radiale env(R) = A*sig_ref*(R/med_R)^(s_in/2) que le canal coherent, de
# sorte que la variance injectee ~ R^(s_in) sur les deux composantes.
# ----------------------------------------------------------------------
def _order1_ref(B):
    """Amplitude/PA de l'ordre 1 observe et sig_ref = std des residus reels."""
    th_b = np.radians(B['th'])
    Xb = np.column_stack([np.cos(th_b), np.sin(th_b), np.ones(len(th_b))])
    cb, *_ = np.linalg.lstsq(Xb, B['v'], rcond=None)
    sig_ref = float(np.std(B['v'] - Xb @ cb))
    return cb, sig_ref


def make_structure(d, B, s_in, A, f_coh, rng):
    """
    Construit le champ de vitesse mock au niveau spaxel (rotation + structure
    non-circulaire a pente de variance s_in) ET tire le bruit par bin, une
    seule fois, pour que les realisations PSF-on/PSF-off soient appariees.
    Retourne (v_true_spaxel, noise_bin) ou None si la galaxie est inexploitable.
    """
    cb, sig_ref = _order1_ref(B)
    if not np.isfinite(sig_ref) or sig_ref <= 0:
        return None
    R  = d['spx_rre']; TH = np.radians(d['spx_th'])
    good = np.isfinite(R) & np.isfinite(TH) & (d['binid'] >= 0)
    if good.sum() < 50:
        return None

    # rotation ordonnee (arctan), calee sur l'ordre 1 observe
    vrot_amp = float(np.hypot(cb[0], cb[1]))
    Rt = 0.5
    pa = np.arctan2(cb[1], cb[0])
    v_rot = vrot_amp * (2/np.pi) * np.arctan(np.maximum(R, 0)/Rt) * np.cos(TH - pa)

    # enveloppe radiale : variance ~ R^(s_in)  =>  amplitude ~ R^(s_in/2)
    Rn = np.where(R > 0, R, np.nan)
    med_R = np.nanmedian(Rn)
    env = A * sig_ref * np.power(np.clip(Rn/med_R, 1e-3, None), s_in/2.0)

    # composante coherente m=2,3,4 (unite de variance ~1), phases aleatoires
    phases = rng.uniform(0, 2*np.pi, size=3)
    coh = np.zeros_like(R, dtype=float)
    for j, m in enumerate((2, 3, 4)):
        coh += np.cos(m*TH + phases[j])
    coh /= np.sqrt(3.0)                      # var(coh) ~ 1 (3 modes independants)

    # composante incoherente spaxel (unite de variance ~1)
    incoh = rng.normal(0.0, 1.0, size=R.shape)

    struct = env * (np.sqrt(f_coh)*coh + np.sqrt(1.0 - f_coh)*incoh)
    v_true = np.where(good, v_rot + struct, 0.0)

    noise_bin = rng.normal(0.0, B['ve'])     # apparie aux erreurs observees
    return v_true, noise_bin


def observe(d, B, v_true, noise_bin, apply_psf):
    """Passe le champ spaxel par (PSF flux-ponderee ou non) -> re-bin flux -> +bruit."""
    flux = np.where(np.isfinite(d['flux']) & (d['flux'] > 0), d['flux'], 0.0)
    if apply_psf and np.isfinite(d['rfwhm']) and d['rfwhm'] > 0:
        sig_pix = (d['rfwhm']/2.3548)/SPAXEL_ARCSEC
        num = ndimage.gaussian_filter(flux*v_true, sig_pix, mode='constant')
        den = ndimage.gaussian_filter(flux,        sig_pix, mode='constant')
        v_sm = np.where(den > 0, num/den, 0.0)
    else:
        v_sm = v_true
    vb = np.full(len(B['bid']), np.nan)
    for i, b in enumerate(B['bid']):
        sel = (d['binid'] == b)
        wsum = flux[sel].sum()
        vb[i] = (flux[sel]*v_sm[sel]).sum()/wsum if wsum > 0 else np.nanmean(v_sm[sel])
    return vb + noise_bin


def ng_of(B, v):
    """n_g v6 sur un champ de bins donne (copie non destructive de B)."""
    Bm = dict(B); Bm['v'] = np.asarray(v, float)
    return ng_v6(Bm)


def baseline_pair(d, B, s_in, A, f_coh, rng):
    """(n_g PSF-on, n_g PSF-off, delta) pour une baseline, realisations appariees."""
    out = make_structure(d, B, s_in, A, f_coh, rng)
    if out is None:
        return np.nan, np.nan, np.nan
    v_true, noise_bin = out
    ng_on  = ng_of(B, observe(d, B, v_true, noise_bin, True))
    ng_off = ng_of(B, observe(d, B, v_true, noise_bin, False))
    dd = ng_on - ng_off if (np.isfinite(ng_on) and np.isfinite(ng_off)) else np.nan
    return ng_on, ng_off, dd


def injected_var_ratio(d, B, A, f_coh, rng):
    """calib : variance residuelle injectee (s_in=0, no PSF) / variance observee."""
    out = make_structure(d, B, 0.0, A, f_coh, rng)
    if out is None:
        return np.nan
    v_true, _ = out
    vb = observe(d, B, v_true, np.zeros(len(B['bid'])), False)
    _, sig_ref = _order1_ref(B)
    th = np.radians(B['th'])
    X = np.column_stack([np.cos(th), np.sin(th), np.ones(len(th))])
    def rv(v):
        c, *_ = np.linalg.lstsq(X, v, rcond=None)
        return float(np.var(v - X @ c))
    vo = rv(B['v']); vi = rv(vb)
    return vi/vo if vo > 0 else np.nan


# ----------------------------------------------------------------------
# ITERATEURS
# ----------------------------------------------------------------------
def iter_real(mapsdir, frozen):
    want = set(pd.read_csv(frozen)['plateifu'].astype(str))
    seen = set()
    files = sorted(glob.glob(os.path.join(mapsdir, '**', '*MAPS*.fits*'), recursive=True))
    for fp in files:
        try:
            d = load_maps(fp)
        except Exception:
            continue
        pid = str(d['plateifu']).strip()
        if pid not in want or pid in seen:
            continue
        seen.add(pid)
        B = bins_from_maps(d)
        if B is None:
            continue
        yield d, B
    missing = want - seen
    if missing:
        print(f"[avertissement] {len(missing)} plateifu geles introuvables dans {mapsdir}",
              file=sys.stderr)


# ----------------------------------------------------------------------
# GENERATEUR DE MAPS SYNTHETIQUES (validation logique seulement)
# ----------------------------------------------------------------------
def synthetic_maps(rfwhm, s_true, rng, npix=64, nrings_bin=8, nsect=8):
    """Fabrique un dict 'd' facon MAPS avec un signal de pente s_true connu,
    pour verifier que le pipeline recupere une pente monotone. NON scientifique."""
    y, x = np.mgrid[0:npix, 0:npix].astype(float)
    cx = cy = (npix-1)/2.0
    ba, pa = 0.7, np.radians(30.0)
    dx, dy = x-cx, y-cy
    xr =  dx*np.cos(pa) + dy*np.sin(pa)
    yr = -dx*np.sin(pa) + dy*np.cos(pa)
    rell = np.sqrt(xr**2 + (yr/ba)**2)
    reff_pix = npix/6.0
    R = rell/reff_pix                                  # R/Re
    TH = np.degrees(np.arctan2(yr, xr)) % 360.0
    # binning type Voronoi grossier : anneaux x secteurs
    redges = np.percentile(R, np.linspace(0, 98, nrings_bin+1))
    binid = np.full((npix, npix), -1, int)
    bid = 0
    for i in range(nrings_bin):
        rmask = (R >= redges[i]) & (R < redges[i+1])
        for s in range(nsect):
            smask = (TH >= s*360/nsect) & (TH < (s+1)*360/nsect)
            m = rmask & smask
            if m.sum() >= 3:
                binid[m] = bid; bid += 1
    flux = np.exp(-R)
    # signal : rotation + structure non-circulaire de variance ~ R^s_true
    med_R = np.nanmedian(np.where(R > 0, R, np.nan))
    env = 30.0 * np.power(np.clip(R/med_R, 1e-3, None), s_true/2.0)
    ph = rng.uniform(0, 2*np.pi, 3)
    coh = sum(np.cos(m*np.radians(TH)+ph[j]) for j, m in enumerate((2,3,4)))/np.sqrt(3)
    v = 120*(2/np.pi)*np.arctan(R/0.5)*np.cos(np.radians(TH)-pa) + env*coh
    ivar = np.full((npix, npix), 1.0/(8.0**2))         # erreur 8 km/s
    v = v + rng.normal(0, 8.0, size=v.shape)
    # coordonnees et aires par bin
    bl = np.zeros((6, npix, npix)); bl[1] = R; bl[3] = TH
    sp = np.zeros((6, npix, npix)); sp[1] = R; sp[3] = TH
    area = np.zeros((npix, npix))
    for b in range(bid):
        area[binid == b] = (binid == b).sum()
    d = dict(plateifu=f'SYNTH-{rfwhm:.1f}-{s_true:+.1f}', mangaid='synth',
             reff=1.0, rfwhm=rfwhm, binid=binid,
             bin_rre=R, bin_th=TH, spx_rre=R, spx_th=TH,
             area=area, vel=v, ivar=ivar, mask=np.zeros((npix, npix), int),
             flux=flux)
    return d


# ----------------------------------------------------------------------
# STAGES
# ----------------------------------------------------------------------
A_GRID_DEFAULT = 1.0
S_IN_GRID = [-1.0, -0.5, 0.0, 0.5, 1.0]
F_COH_GRID = [0.3, 0.7]


def stage_calib(args):
    rng = np.random.default_rng(SEED + 10)
    for f_coh in F_COH_GRID:
        ratios = [injected_var_ratio(d, B, A_GRID_DEFAULT, f_coh, rng)
                  for d, B in iter_real(args.maps, args.frozen)]
        ratios = np.array([r for r in ratios if np.isfinite(r)])
        if len(ratios):
            med = np.median(ratios)
            print(f"f_coh={f_coh}: variance injectee/observee (s_in=0, A=1) "
                  f"mediane={med:.3f}  =>  A a figer = {1.0/np.sqrt(med):.3f}  "
                  f"(pour egaler l'observe) N={len(ratios)}")
    print("-> figer A dans le prereg avant stage baseline.")


def _summ(arr):
    arr = np.array([a for a in arr if np.isfinite(a)])
    if len(arr) < 5:
        return None
    bs = [np.median(np.random.choice(arr, len(arr), replace=True)) for _ in range(10000)]
    lo, hi = np.percentile(bs, [2.5, 97.5])
    return np.median(arr), lo, hi, len(arr)


def _run_baseline(galaxies, A, seed):
    rng = np.random.default_rng(seed)
    rows = []
    for s_in in S_IN_GRID:
        for f_coh in F_COH_GRID:
            ons, offs, res_tercile = [], [], {0: [], 1: [], 2: []}
            reso = []
            for d, B in galaxies:
                on, off, _ = baseline_pair(d, B, s_in, A, f_coh, rng)
                ons.append(on); offs.append(off)
                reso.append((d.get('reff', np.nan)/d.get('rfwhm', np.nan)
                             if np.isfinite(d.get('rfwhm', np.nan)) and d.get('rfwhm', 0) > 0
                             else np.nan, on))
            s = _summ(ons)
            row = dict(s_in=s_in, f_coh=f_coh)
            if s:
                row.update(dict(ng_out=s[0], ci_lo=s[1], ci_hi=s[2], N=s[3]))
            else:
                row.update(dict(ng_out=np.nan, ci_lo=np.nan, ci_hi=np.nan, N=0))
            # stratification en terciles de resolution
            rr = np.array([x[0] for x in reso if np.isfinite(x[0]) and np.isfinite(x[1])])
            vv = np.array([x[1] for x in reso if np.isfinite(x[0]) and np.isfinite(x[1])])
            if len(rr) >= 15:
                q = np.percentile(rr, [33, 66])
                for t, (a, b_) in enumerate([(-np.inf, q[0]), (q[0], q[1]), (q[1], np.inf)]):
                    m = (rr >= a) & (rr < b_)
                    row[f'ng_out_t{t}'] = float(np.median(vv[m])) if m.sum() >= 5 else np.nan
            rows.append(row)
    return pd.DataFrame(rows)


def stage_baseline(args):
    galaxies = list(iter_real(args.maps, args.frozen))
    print(f"N galaxies exploitables = {len(galaxies)}")
    df = _run_baseline(galaxies, args.A, SEED + 11)
    df.to_csv('stage_baseline_L0.csv', index=False)
    _verdict(df)
    print("-> stage_baseline_L0.csv")


def _verdict(df):
    print("\n=== n_g^out par baseline (A figee) ===")
    for _, r in df.iterrows():
        strat = " ".join(f"t{t}={r.get(f'ng_out_t{t}', np.nan):+.2f}" for t in range(3))
        print(f" s_in={r['s_in']:+.1f} f_coh={r['f_coh']}: n_g^out={r['ng_out']:+.3f} "
              f"IC95[{r['ci_lo']:+.3f},{r['ci_hi']:+.3f}] N={int(r['N'])}  [{strat}]")
    ord_disc = df[df['s_in'] <= 0]
    if ord_disc['ng_out'].notna().any():
        mx = ord_disc['ng_out'].max()
        floor = df[df['s_in'] == 0.0]['ng_out']
        floor = float(floor.iloc[0]) if len(floor) else np.nan
        print(f"\nPlancher instrumental (s_in=0, champ plat) : n_g^out = {floor:+.3f}")
        print(f"max n_g^out sur baselines ordinaires (s_in<=0) : {mx:+.3f}")
        print("Comparateur : n_g corrige +0.607 ; observe +0.766.")
        if mx < 0.30:
            print("-> B1 : aucune baseline de disque ordinaire n'atteint +0.30. "
                  "Le gradient survivant n'est pas reproductible par un disque ordinaire.")
        elif mx >= 0.50:
            print("-> B2 : une baseline ordinaire atteint >=+0.50. Degenerescence "
                  "possible ; a consigner comme telle, aucune quatrieme statistique (P9).")
        else:
            print("-> B3 : zone grise. Borne partielle, pas de pivot (P9).")


def stage_validate(args):
    """Validation logique sur MAPS synthetiques : le pipeline recupere-t-il une
    pente injectee monotone, et le plancher a champ plat croit-il quand la
    resolution se degrade ? NON scientifique — teste le code, pas MaNGA."""
    rng = np.random.default_rng(1234)
    print("=== VALIDATION 1 : recuperation d'une pente injectee (PSF fixe) ===")
    print("On genere une galaxie synthetique de pente vraie s_true connue, on la")
    print("mesure avec ng_v6, on verifie que n_g mesure croit avec s_true.")
    rfwhm = 2.5
    for s_true in [-1.0, 0.0, 1.0, 2.0]:
        vals = []
        for _ in range(8):
            d = synthetic_maps(rfwhm, s_true, rng)
            B = bins_from_maps(d)
            if B is None:
                continue
            vals.append(ng_v6(B))
        vals = [v for v in vals if np.isfinite(v)]
        print(f"  s_true={s_true:+.1f} -> n_g mesure mediane "
              f"{np.median(vals):+.3f} (N={len(vals)})")

    print("\n=== VALIDATION 2 : plancher instrumental vs resolution ===")
    print("Champ INJECTE radialement plat (s_in=0). On mesure delta = n_g(PSF)")
    print("- n_g(no PSF) sur galaxies synthetiques, a plusieurs RFWHM.")
    print("Attendu : delta croit quand RFWHM augmente (moins bien resolu).")
    for rfwhm in [1.5, 2.5, 3.5, 5.0]:
        deltas, ons = [], []
        for _ in range(12):
            d = synthetic_maps(rfwhm, 0.0, rng)   # champ synthetique plat
            B = bins_from_maps(d)
            if B is None:
                continue
            on, off, dd = baseline_pair(d, B, s_in=0.0, A=1.0, f_coh=0.7, rng=rng)
            if np.isfinite(dd):
                deltas.append(dd); ons.append(on)
        if deltas:
            print(f"  RFWHM={rfwhm:>4}\" (Re/PSF~{1.0*6/rfwhm:.1f}) : "
                  f"delta_PSF median={np.median(deltas):+.3f}  "
                  f"n_g^out(PSF-on) median={np.median(ons):+.3f}  N={len(deltas)}")
    print("\n[validation logique terminee — remplace par --stage calib/baseline "
          "sur les vraies MAPS pour les nombres du budget]")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--maps', default=None, help='repertoire des MAPS DAP HYB10')
    ap.add_argument('--frozen', default='manga_ng_results_v6.csv')
    ap.add_argument('--A', type=float, default=A_GRID_DEFAULT,
                    help='amplitude figee par stage calib')
    ap.add_argument('--stage', required=True, choices=['validate', 'calib', 'baseline'])
    args = ap.parse_args()
    print(f"# {datetime.datetime.utcnow().isoformat()}Z  stage={args.stage}  "
          f"seed={SEED}  s_in={S_IN_GRID}  f_coh={F_COH_GRID}  A={args.A}")
    if args.stage in ('calib', 'baseline') and not args.maps:
        sys.exit("--maps requis pour calib/baseline")
    {'validate': stage_validate, 'calib': stage_calib,
     'baseline': stage_baseline}[args.stage](args)


if __name__ == '__main__':
    main()
