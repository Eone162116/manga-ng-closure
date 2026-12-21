# PREREG — Contrôles confirmatoires du niveau de référence de dégénérescence L0 (n_g), v1 (gelable)

Statut : pré-enregistrement COMPLET (aucun blanc), à geler (SHA256 + horodatage UTC) puis exécuter
C1 → C2 → C3 sans modifier aucun seuil. Objet : durcir §7ter (verdict B2, run baseline du 27/08,
n_g^out(s_in=0, f_coh=0.3)=+0.752 vs observé +0.766) contre les objections de l'arbitre externe
(GPT, 4 tours). Données : échantillon gelé 195 galaxies, `manga_ng_results_v6.csv` (colonnes
`plateifu`, `n_g`, `reff_arcsec`) ; drpall `drpall-v3_1_1.fits` ; mocks via
`instrumental_baseline_ng.py` (kernel `ng_v6` repris verbatim de `degeneracy_m3_tiltedring.py`).

## Définitions figées (verbatim de §repsf_decomp / cross-match confound)

  Re/PSF  = reff_arcsec (CSV v6 gelé) / rfwhm (drpall)      # même déf. que repsf_stratification.py
  log M*  = log10(nsa_sersic_mass)   (drpall)               # même déf. que le cross-match confound
  z       = nsa_z                    (drpall)
  forme   = nsa_sersic_ba (b/a, analysé directement) ; proxy éventuel sin_i_proxy = sqrt(1−(b/a)²)
            explicitement noté comme hypothèse de disque infiniment mince.
  δ_eq    = 0.10   (marge d'équivalence C2 ; petite devant le signal ~0.77 ; conservatrice)
  K       = 50     (réalisations par galaxie, EXACT)
  K_ok    ≥ 45/50  (galaxie retenue seulement si ≥45 mocks donnent un n_g fini)
  seed    = 20260728 ; RNG PAR GALAXIE dérivé de SHA256(seed|plateifu|f_coh) — ordre-indépendant ;
  bootstrap = 10 000 rééch.

  Il n'y a PAS de δ_D : C3 ne comporte aucun test d'équivalence (voir C3).

## Statut de B2 vs statut des contrôles

Le **verdict B2 est le résultat HISTORIQUE du test initial pré-enregistré** (règle B1/B2/B3, run du
27/08) et **n'est pas reclassé post hoc** (protection anti-F6). Les contrôles NE SONT PAS immunisés :
ils peuvent **renforcer, affaiblir ou qualifier la portée de l'interprétation**. Le label B2 est
figé ; le sens de B2 reste falsifiable.

## C1 — Robustesse à l'amplitude A (anti-tuning)

Défense de fond : la calibration porte sur la **variance** (amplitude), le testé est une **pente
radiale** — quantités distinctes. Procédure : `instrumental_baseline_ng.py --stage baseline --A {a}`,
a ∈ {0.8, 0.9, 1.0, 1.061, 1.144}, f_coh ∈ {0.3, 0.7}. Reporter n_g^out(s_in=0). Critères pré-engagés :
(i) B2 tenu (n_g^out(s_in=0) ≥ +0.50 pour ≥1 f_coh) sur A ≥ 1.0 ; (ii) n_g^out(s_in=0) ≥ +0.65 dès
A = 1.061. C1 porte AUSSI la robustesse en A du modèle testé par C2a (voir note C2). Sortie :
`control_C1_Asweep.csv`.

## C2 — Test d'ÉQUIVALENCE apparié galaxie-par-galaxie — DEUX modèles, les deux publiés

Le test doit porter sur le modèle qui produit RÉELLEMENT +0.752 (la cellule citée par §7ter), pas sur
un autre. On pré-enregistre donc DEUX runs, publiés quoi qu'il arrive (élimine tout choix opportuniste) :
  • **C2a (PRIMAIRE)** : s_in=0, **f_coh=0.3**, A=1.144 — le MODÈLE de la cellule à +0.752 (mêmes paramètres A=1.144, s_in=0, f_coh=0.3), celui
    que la comparaison à +0.766 revendique. NB : C2 moyenne K=50 réalisations par galaxie avant de
    former les Δn_g, donc le résumé n'est pas au chiffre près celui du run initial ; c'est le modèle
    qui est identique, pas la statistique. C'est le vrai test de l'égalité emblématique.
  • **C2b (SECONDAIRE)** : s_in=0, **f_coh=0.7**, A=1.144 — le modèle associé à la calibration de
    référence (A=1.144 calibré sur f_coh=0.7), de médiane globale +0.863.
Note sur A : les deux runs utilisent A=1.144 (l'amplitude du run baseline). La cellule C2a est
f_coh=0.3 à A=1.144, ce qui mélange un f_coh à l'amplitude calibrée pour l'autre ; la robustesse en A
de cette cellule est portée par C1, pas par C2, et n'est donc pas ré-ouverte ici.

Par galaxie i : n_g,i^obs = colonne `n_g` gelée ; n_g,i^mock = moyenne sur K=50 réalisations du n_g du
champ baseline (galaxie retenue si K_ok ≥ 45) ; Δn_g,i = obs − mock. IC95 = bootstrap 10 000 de la
médiane de Δn_g. Verdicts pré-engagés (identiques pour C2a et C2b) :
  • ÉQUIVALENCE confirmée  ⟺  IC95[médiane(Δn_g)] ⊂ [−0.10, +0.10].
  • OFFSET NON DÉTECTÉ, non prouvé équivalent  ⟺  IC95 contient 0 mais déborde de [−0.10,+0.10]
    → « aucun offset médian significativement détecté » (PAS « indistinguable »).
  • OFFSET DÉTECTÉ  ⟺  IC95 exclut 0.

Règle « INSUFFISANCE DU FORWARD MODEL » — DÉTERMINISTE, sans jugement humain post-résultat :
  déclenchée ⟺  |médiane(Δn_g)| ≥ +0.30  ET  ρ_Spearman(Δn_g, Re/PSF) > 0 avec p < 0.05.
  (OLS = contrôle de cohérence secondaire, ne décide pas.)

Régressions (les DEUX) : Spearman (ρ, p) ET OLS (pente, ordonnée, p) de Δn_g contre re_psf, logMstar,
z, ba. Sorties : `control_C2a_paired_delta.csv`, `control_C2b_paired_delta.csv` (par galaxie +
covariables) et `control_C2_regressions.csv` (récap des deux).

## C3 — Contraste entre terciles de résolution (hiérarchie SEULE ; pas d'équivalence)

t0 et t2 = galaxies différentes : D = n_g(t0) − n_g(t2) est un **contraste entre terciles**, pas une
différence appariée. Exécuté pour f_coh=0.3 (PRIMAIRE, cohérent avec C2a et le niveau +0.752) et 0.7.
Pré-enregistré : bornes des terciles déterminées UNE fois sur Re/PSF (déf. supra), gelées ; statistique
par tercile = **médiane** ; bootstrap au niveau **galaxie** (10 000). Par réplication :
D_obs = med(n_g^obs|t0) − med(n_g^obs|t2) ; idem D_mock (mêmes bornes de terciles).
  • CLAIM (unique) : HIÉRARCHIE établie ⟺ borne inférieure de IC95(D) > 0, côté obs ET côté mock.
    C'est tout ce dont §7ter a besoin (une hiérarchie en résolution apparaît sur champ ordinaire).
  • D_obs − D_mock : reporté en **descriptif** (valeur + IC95), obtenu par bootstrap **CONJOINT** —
    à chaque réplication, on tire UN jeu d'indices galaxie et on l'applique simultanément à obs et à
    mock (n_g^mock étant la moyenne K=50 par galaxie), de sorte que la covariance appariée obs/mock
    est préservée. Ne PAS bootstrapper obs et mock indépendamment puis soustraire les distributions.
    AUCUN test d'équivalence, AUCUNE marge δ_D : toute marge fixée maintenant serait informée par
    l'écart déjà connu (~0.18) et donc attaquable. On ne revendique PAS de « reproduction
    quantitative » ; §7ter dit « amplitude comparable », ce que le descriptif supporte.
Sortie : `control_C3_tercile_D.csv`.

## Ce que les contrôles ne font pas

Aucune statistique nouvelle (P9), pas de reclassement du label B2, pas de pivot.
