## 7ter. Troisième cas d'usage : clôture forward-model de la statistique primaire n_g (27/08/2026)

**Incident.** La clôture de juillet (§7) avait montré la troisième statistique (s₃, m≥3) instrumentale, mais laissait la statistique primaire n_g dans un état ambigu : une sous-section « beam-smearing » (`paper_bd_subsection_beamsmearing_v3.tex`) présentait un gradient « corrigé » n_g_corr = +0.607 comme signal résiduel survivant, corrigé de +0.11 par un mock rotation-only. Ses propres caveats 1 et 2 signalaient que le mock n'injectait aucune structure non-circulaire et que la correction était donc une borne inférieure — non quantifiée. Le référé du board avait par ailleurs pointé une tendance en résolution (n_g ≈ +1.09 pour Re/PSF~2.1 vs +0.43 pour ~4.7) que la sous-section défendait comme un confondant de structure d'échantillon (stratification z/M*, §repsf_decomp), pas comme un effet instrumental. Deux affirmations, aucune testée par un forward model complet. C'est exactement le trou que le caveat non quantifié rendait exploitable.

**Le forward model (P4, P5, P6).** Un module (`instrumental_baseline_ng.py`) réinstancie le noyau forward vérifié du test m≥3 — `load_maps`, `bins_from_maps`, `ring_edges`, `ng_v6` repris verbatim de `degeneracy_m3_tiltedring.py` (P12 : réinstanciation fidèle, pas remappage formel) — et n'ajoute qu'une fonction, `build_baseline_field`, qui corrige le défaut du mock précédent : la même enveloppe radiale de variance `env(R) = A·σ_ref·(R/R_med)^(s_in/2)` est appliquée aux composantes cohérente (m=2,3,4) *et* incohérente, de sorte que la variance injectée suit R^(s_in) dans les deux canaux. Un pré-enregistrement (`PREREG_baseline_L0_ng_v1.md`, SHA256 + horodatage UTC 2026-08-27T06:41:23Z) fixe avant tout contact avec les données une règle de décision à trois branches sur le n_g de sortie des baselines *ordinaires* (s_in ≤ 0, pas de gradient de variance intrinsèque positif) :

- **B1** — max n_g^out(s_in≤0) < +0.30 → le signal observé n'est pas reproductible par un disque ordinaire : origine non-instrumentale, la lecture « survivant » tient.
- **B2** — une baseline ordinaire atteint ≥ +0.50 → dégénérescence : n_g n'est pas séparable d'un disque ordinaire vu par l'instrument. À consigner comme telle ; **aucune quatrième statistique, aucun pivot (P9)**.
- **B3** — valeur intermédiaire → zone grise, borne partielle, pas de pivot.

L'amplitude A est calibrée en amont sur les 195 galaxies réelles (ratio médian variance injectée/observée 0.889 pour f_coh=0.3, 0.764 pour f_coh=0.7 → A=1.061 / 1.144). On fixe A=1.144 (référence f_coh=0.7, borne conservatrice haute).

**Résultat.** Run `--stage baseline --A 1.144`, 195 galaxies exploitables (horodatage 2026-08-27T06:54:20Z, seed 20260728), balayage 5 pentes × 2 fractions cohérentes, terciles de résolution t0 (mal résolu) → t2 (bien résolu) :

| s_in | f_coh | n_g^out | IC95 | N | t0 | t1 | t2 |
|------|-------|---------|------|---|----|----|----|
| −1.0 | 0.3 | +0.425 | [+0.244, +0.586] | 170 | +0.85 | +0.76 | −0.12 |
| −1.0 | 0.7 | +0.537 | [+0.381, +0.743] | 171 | +0.92 | +0.63 | −0.01 |
| −0.5 | 0.3 | +0.761 | [+0.502, +0.881] | 169 | +1.08 | +0.97 | +0.28 |
| −0.5 | 0.7 | +0.746 | [+0.590, +0.876] | 169 | +1.11 | +0.77 | +0.34 |
| **0.0** | **0.3** | **+0.752** | **[+0.586, +0.923]** | 187 | +1.02 | +0.83 | +0.48 |
| 0.0 | 0.7 | +0.863 | [+0.757, +0.980] | 188 | +1.18 | +0.93 | +0.70 |
| +0.5 | 0.3 | +0.798 | [+0.638, +1.067] | 160 | +1.13 | +0.90 | +0.61 |
| +0.5 | 0.7 | +1.014 | [+0.854, +1.160] | 168 | +1.11 | +1.16 | +0.79 |
| +1.0 | 0.3 | +0.847 | [+0.668, +1.013] | 165 | +0.95 | +0.95 | +0.67 |
| +1.0 | 0.7 | +0.957 | [+0.780, +1.162] | 169 | +1.07 | +1.18 | +0.71 |

Le **plancher instrumental à s_in=0 — champ radialement plat, aucune pente de variance intrinsèque injectée — est +0.752** [IC95 +0.586, +0.923]. L'observé est +0.766 : indistinguables. Le n_g_corr=+0.607 que la sous-section présentait comme survivant est *sous* ce plancher ; la correction rotation-only de +0.11 sous-estimait l'effet d'un facteur ~7, exactement parce que le mock n'injectait aucune structure (caveat 1/2, désormais quantifié et fatal à la correction). La dégénérescence est robuste sur toute la gamme des profils ordinaires : s_in=−0.5, le disque banalement déclinant, donne encore +0.746 / +0.761 ; il faut un déclin fort (s_in=−1.0) pour tomber à +0.425 / +0.537, et même là on reste au-dessus du seuil B1.

La stratification en résolution est plus dommageable encore pour la défense écrite. À s_in=0 : t0 (mal résolu) +1.18, t1 +0.93, t2 (bien résolu) +0.70 — la signature +1.09/+0.43 du board, reproduite **quantitativement sur champ plat**. La tendance en résolution n'est donc pas le confondant de structure z/M* invoqué par §repsf_decomp ; c'est du beam-smearing sur disque ordinaire. Le board avait raison ; la sous-section avait la mauvaise explication.

**Verdict : B2.** Le gradient n_g n'est pas séparable d'un disque ordinaire vu par l'instrument. La statistique primaire rejoint la m≥3 : les deux sondes centrales du programme sont montrées instrumentales, le programme empirique est doublement clos. P9 s'applique strictement — la déception créée par ce verdict est précisément le moment où le mode d'échec de l'analogie séduisante se déclencherait ; le pré-enregistrement l'interdit.

**Apport à la taxonomie (§5).** Ce cas ferme trois entrées ouvertes du catalogue. Il fournit l'occurrence 2 quantifiée de **F2** (amplitude d'un signal reproduite par un champ plat : +0.752 vs observé +0.766). Il chiffre **F4** (budget de systématiques juste canal par canal mais faux au total : le facteur ~7 manquant est la PSF agissant sur la structure non-circulaire ordinaire, absente du mock rotation-only). Et il ajoute une torsion à **F3** : ici la tendance en résolution n'était *pas* un confound d'échantillon — c'était l'inverse, un effet instrumental que la sous-section avait faussement rhabillé en confound de structure. La leçon jointe : une stratification en résolution ne se lit ni comme instrumentale ni comme confound d'échantillon par défaut ; seul le forward model complet tranche le sens.

**Apport au papier de méthode.** Quatre statistiques apparemment robustes, quatre artefacts instrumentaux identifiés et rétractés proprement, celui-ci désormais quantifié à +0.752 de plancher forward-modélisé. C'est le null honnête sur lequel le papier est bâti ; ce résultat le renforce. Sortie gelée : `stage_baseline_L0.csv`.
