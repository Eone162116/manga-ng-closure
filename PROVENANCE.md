# Provenance

Status of every piece of evidence in this repository, as checked on 19 December 2026.

## Verified by hash

- **Reproducibility archive of the controls** (`archive/`, generated 2026-08-31T16:24:39Z, status PASS). All 229 entries of `MANIFEST_F12_FILES.csv` (17 source artefacts, 17 archived copies, 195 MAPS, drpall, preregistration of the controls) were recomputed on the author's machine on 17 December 2026 and match. `python verify.py` rechecks the archived part.
- **Forward-model module** `instrumental_baseline_ng.py` (archived as `archive/core_artifacts/code_baseline__instrumental_baseline_ng.py`): SHA-256 `cbfadce2211431a5b8510a415471310e1c5ee9c16e8620f5d65f3b3c3701eeac`, identical to the hash recorded when it was frozen on 2026-08-27T06:41:23Z.
- **Preregistration of the controls C1–C3** `PREREG_controls_L0_v1.md`: SHA-256 `2a64a52aa20fc92669681a182ad2f16325daf2c109f3e56886527e61bddc6104`.

## Missing: the preregistration of the B2 rule

`PREREG_baseline_L0_ng_v1.md`, which fixed the B1/B2/B3 rule, was written and frozen in an AI working environment on 2026-08-27 at 06:41:23 UTC. Only the module was exported. Its SHA-256 was recorded at freeze time in the author's notes: `1025fc9ec394da4e8b5a0329879e8bb8060d146e5c47d2c34996ba393e91490b`. No file with this hash has been found.

What remains: the dated working log of that morning states the rule at 06:42 UTC, before the calibration run (06:54) and the baseline run (06:54–06:57); the module's header declares conformity with that preregistration; the raw output (`b2_run/stage_baseline_L0.csv`, SHA-256 `030f4834778b0d36ad9205b51a39a362812e5ffe0ce9de98294cd71b550b5057`) prints the B2 branch. This supports the order "rule, then run". It does not prove the exact content of the missing file. The amplitude A = 1.144 was fixed after the calibration run and before the baseline run, as the procedure required.

The raw B2 output is not part of the 31 August archive; its hash above was computed on 19 December 2026 and is not a freeze-time record.

## Known errors in earlier public records

- **Hash attribution.** Protocols v2.2 FINAL and v2.3 DRAFT in multiia-method attribute the prefix `2a64a52a…` to the B2 preregistration. It belongs to the controls preregistration. Corrected in multiia-method `ERRATA.md` (E1).
- **F10.** An earlier public archive record of the rejected paper contains a defective frozen sample file. A corrected archive was prepared but never deposited; the original record is still online, uncorrected.
- **Duplicates.** The frozen sample `manga_ng_results_v6.csv` has 199 rows for 195 galaxies: four rows (plate 9880) are exact duplicates. Medians quoted here are over the 195 unique galaxies.
