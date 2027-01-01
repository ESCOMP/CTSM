# Grass live stem in CTSM: handoff

Status as of 2026-12-30. The design rationale is in `GRASS_STEM_PLAN.md`, next to this file. Results so far are in "Results" below, and are tracked on LMWG_dev issue #198 (https://github.com/NCAR/LMWG_dev/issues/198). The issue description mentions ESCOMP/CTSM#4455.

**Latest:** the stem:leaf ratio is now LAI-dependent, and generic crops (PFTs 15–16) can have a stem. Tests pass, and the NEON HIST reruns are done (see "NEON sites, HIST with LAI-dependent stem:leaf"). The global 30-yr AD run with it is done: it removes almost all of the grass die-off seen in 198, but C3 grasses lose more LAI and GPP than with the fixed ratio (see "Global f19 AD with LAI-dependent stem:leaf"). The full AD → SASU → pSASU → HIST series with it (198) finished on 2026-12-23. The draft PR is open as ESCOMP/CTSM#4464 (see "Draft PR"). On 2026-12-30 the clm6_0 default parameter files were switched to new versions that contain the grass stem parameters with the stem off, and `pheno_rain_threshold` for #4461. All three b4b checks with them are bit-for-bit (see "Default parameter files for the PR").

## What this is

Grasses (PFT 12 c3_arctic, 13 c3_non-arctic, 14 c4) and the generic crops (PFT 15 c3_crop, 16 c3_irrigated) can now put carbon and nitrogen into an aboveground **live stem** pool.

- **The stem:leaf allocation ratio depends on LAI** (`pftcon%GrassStemLeaf`). It is 0 at or below `stem_leaf_lai_low`, rises linearly with the patch's instantaneous TLAI, and equals `stem_leaf` at or above `stem_leaf_lai_high`. If both thresholds are 0, the ratio is the fixed `stem_leaf`, which is how all runs before 2026-12-19 behaved.
- **The pool turns over every year.** Stem litterfall runs at the same rate as leaf litterfall: offset litterfall, plus background litterfall where it applies. So a stem pool never lasts more than a year.
- **No live → dead stem turnover** for grass.
- **25% of stem N is retranslocated** at senescence.
- **Stem litter is 25% lignin and 75% cellulose.**
- **htop and tsai are unchanged.**

The feature is switched on only by parameters. A PFT from 12 to 16 gets a stem when it has `woody==0` and `stem_leaf>0`. The default parameter file has `stem_leaf=0` for these PFTs, so default runs are **bit-for-bit** with ctsm5.4.073. That is confirmed with all fixes and the LAI-dependent ratio in place (`tests_1219-090027de`, below). The new c261218 default files also keep `stem_leaf=0`, and are confirmed bit-for-bit with ctsm5.4.073 (see "Default parameter files for the PR").

## Code

- **Where it is:** worktree `~/grass_stem`, branch `grass_stem`, based on `ctsm5.4.073` (05034f489).
- **Commits on `grass_stem`:** source (6a6bdc7fd), local testmods (a231c86bf), working notes (e549f140b, c955ec49e), generic crops (3b5414f44, "Extend grass live stem to generic crops") the LAI-dependent ratio (e6c5f77b0, "Make grass stem:leaf allocation depend on LAI"), notes updates (af6fe2870, 0ac882575, 2960aab3f), the new default parameter files (8a0068d04, "Point CLM6 default parameter files to versions with grass stem parameters") the Tech Note (17ba83132, "Document the optional grass live stem in the Tech Note"), a notes update (e2e592074) and Tech Note corrections (1ac715b5d, "Correct fire parameter table and fine root litterfall N equation"). All of these are pushed.
- **Pushed** to the user's fork, https://github.com/wwieder/ctsm/tree/grass_stem (remote `upstream`). The branch still tracks `origin/master` (ESCOMP/CTSM), so push with `git push upstream grass_stem`, never a bare `git push`.
- **`audit-all_grass-stem`** (worktree `~/audit-all_grass-stem`, on top of `audit-all-fixes` 2fdea236c) has the same commits; the last two were cherry-picked as b66f7ed63 and 89a5b5df8. Not pushed.
- **The switch:** `pftcon%grass_stem(ivt)`, set in `pftconMod.F90` for PFTs `nc3_arctic_grass` to `nc3irrig`.
- **New optional parameters:** `stem_flab`, `stem_fcel`, `stem_flig`, `stem_nretrans`, `stem_leaf_lai_low` and `stem_leaf_lai_high`. They are set to 0 when missing from the parameter file. `pftconMod` stops the run unless `0 <= stem_leaf_lai_low < stem_leaf_lai_high`, or both are 0.
- **Grass C:N for stem:** the existing `livewdcn` parameter.
- **One source for the ratio:** `calc_allometry` (now passed `canopystate_inst` for TLAI) and both nutrient competition methods call `GrassStemLeaf`, so N demand and allocation use the same value in a time step.

| Area | Files |
|---|---|
| Parameters and switch | `main/pftconMod.F90` |
| Allocation | `CNAllocationMod`, `NutrientCompetitionFlexibleCNMod`, `NutrientCompetitionCLM45defaultMod` |
| Phenology (storage/transfer, litterfall via new `GrassStemLitterfall`, litter to column) | `CNPhenologyMod` |
| State updates | `CNCStateUpdate1Mod`, `CNNStateUpdate1Mod` |
| Respiration | `CNMRespMod`, `CNGRespMod` |
| Mortality | `CNGapMortalityMod`, `CNFireBaseMod`, `CNFireLi2014Mod` (grass stem goes to litter, not CWD) |
| Isotopes | `CNCIsoFluxMod` |
| Flux zeroing and LITFALL diagnostics | `CNVegCarbonFluxType`, `CNVegNitrogenFluxType` |

### Bug fixed today (NaN)

**Symptom:** runs without crop crashed as soon as grass was active.
- KONZ_gstem.ad crashed in May of its first year.
- The f10 tests that start from initial conditions crashed on step 1.
- A debug run traced it to `CNLitterToColumn`, in the grass block.

**Cause:** `livestemc_to_litter_patch` and `livestemn_to_litter_patch` were zeroed in `SetValues` only `if (use_crop)`. Without crop they stayed NaN.

**Fixes:**
- Zero both fluxes for every patch.
- Add the grass stem term to `litfall_patch` and `litfalln_patch` (`LITFALLC`/`LITFALLN`).
- Move the isotope `livestemc_to_litter` `CIsoFluxCalc` out of the `use_crop` block.

A 1-year KONZ debug run with floating-point trapping finished cleanly after the fix: GPP ≈ 1150 gC/m²/yr, NPP ≈ 370 gC/m²/yr, TLAI 0.87 in the first cold-start year.

### Bug fixed today (cpool drain)

**Symptom:** after the NaN fix, `KONZ_gstem.ad` aborted in year 24 (Aug 25) with "carbon state critically negative" on `cpool` (−60 gC/m², PFT 14). Annual `CPOOL` drifted down by about 11 gC/m²/yr (−2.6, −11.8, −22.9, −33.7 at years 20–23), while baseline stays at 0. The `SMS_Ly3 grassStemAnnual` test failed the same way.

**Cause:** in `CNAllocationMod`, the MR total that sets `availc` added `livestem_mr` for woody PFTs and crops but not for grass-stem PFTs. Grass stem MR was still debited from `cpool` in CNCStateUpdate1, so allocation spent more carbon than it had.

**Fix:** add `else if (pftcon%grass_stem(ivt(p))) mr = mr + livestem_mr(p)` (CNAllocationMod ~line 194). The `mr_patch` diagnostic already included it. This is BFB with default params.

**Lesson:** the cold-start crop tests (3 days in January) never exercise active grass. Use tests without crop, starting from initial conditions, and long enough to cover a growing season.

### Fixes from /code-review (2026-12-18)

1. **Matrix CN with FUN double-counted stem N.** In the matrix branch, `GrassStemLitterfall` adds retranslocated stem N to `free_retransn_to_npool`. The leaf FUN block in `CNOffsetLitterfall` and `CNBackgroundLitterfall` then sets `leafn_to_retransn = paid_retransn_to_npool + free_retransn_to_npool`, so the stem N was counted as leaf N too. **Fix:** both `GrassStemLitterfall` calls now come after the leaf N block, the same order the woody code gets from `CNLivewoodTurnover` running later.
2. **MIMICS left grass stem litter out of the litter lignin:N** (`litr_lig_c_to_n_col` in `SoilBiogeochemCarbonFluxType::Summary`). **Fix:** new optional argument `livestemc_to_litter_patch` (passed from `CNDriverMod` for C, C13 and C14). For grass-stem patches only, stem phenology litterfall is added to both numerator and denominator, with lignin fraction `stem_flig` and litter C:N `livewdcn/(1-stem_nretrans)`. Like leaves and fine roots, only phenology litterfall is counted.

Neither fix affects the NEON site runs: they use `use_matrixcn=.false.` and `CENTURYKoven2013`.

**Tests with both fixes (2026-12-18), all PASS:**
- `tests_1218-171730de`: 8 tests compared with `ctsm5.4.073`, all bit-for-bit. They are the 5 baseline tests plus f10 MIMICS, 1x1_brazil MIMICS+matrix, and matrix+FUN (`ciso_flexCN_FUN--matrixcnOn`). The only non-PASS line is a throughput comparison (TPUTCOMP) on the ERP coldStart test, which only measures speed.
- `tests_1218-171738de`: 2 grass-stem tests with no compare, `SMS_Ly3 I2000Clm60Bgc` with `matrixcnOn_ignore_warnings--grassStemAnnual` (fix 1) and with `mimics--grassStemAnnual` (fix 2).

## Test parameter file

`/glade/work/wwieder/grass_stem_params/ctsm60_params_grass_stem.c261218.nc` was made from `ctsm60_params.c260518.nc`. Values for PFT 12/13/14:

| Parameter | PFT 12 | PFT 13 | PFT 14 |
|---|---|---|---|
| `stem_leaf` | 0.05 | 0.3 | 0.6 |
| `livewdcn` | 70 | 70 | 70 |
| `stem_fcel` | 0.75 | 0.75 | 0.75 |
| `stem_flig` | 0.25 | 0.25 | 0.25 |
| `stem_flab` | 0 | 0 | 0 |
| `stem_nretrans` | 0.25 | 0.25 | 0.25 |

All other PFTs have 0 for the new parameters.

### LAI-dependent parameter files (2026-12-19)

Made with `/glade/work/wwieder/grass_stem_params/make_grass_stem_dyn_params.py BASE.nc OUT.nc`. For PFTs 12–16 it sets `stem_leaf` 1.0, `stem_leaf_lai_low` 0.5, `stem_leaf_lai_high` 2.5, `livewdcn` 70, `stem_flab`/`stem_fcel`/`stem_flig` 0/0.75/0.25 and `stem_nretrans` 0.25. Nothing else changes.

| File | Base | Used by | Stem fire `cc_lstem`/`fm_lstem` |
|---|---|---|---|
| `/glade/work/wwieder/grass_stem_params/ctsm60_params_grass_stem_dyn.c261219.nc` | `ctsm60_params.c260518.nc` (via the static test file) | testmod `grassStemParams`, NEON `gstemdyn` HIST | 0.8/0.8 for all (PFT 14 not set to leaf values) |
| `/glade/work/wwieder/clm6_bug_fixes/paramfiles/clm6bugRecal0012_grass_stem_dyn.nc` | `clm6bugRecal0012.nc` | global `grass_stem_dyn` case | **Set to the leaf values for PFTs 12–16** by hand after the script (only PFT 14 changes, to 0.6/0.2). The original is kept as `clm6bugRecal0012_grass_stem_dyn.orig_c20261219.nc`. The script does not make this edit. |
| `/glade/work/wwieder/clm6_bug_fixes/paramfiles/clm6bugRecal0029_grass_stem_dyn_survival4.nc` | `clm6bugRecal0029.nc` | global 203 series (`ctsm5.4.074_audit_all_cal0029_grass-stem-survival4_f19_BGCcrop_203_*`, code `~/audit-all_grass-stem-survival`) | Leaf values for PFTs 12–16. Also has the survival4 changes (`cc_other` 0.45, `fm_other` 0.1 and `pheno_rain_threshold` 10 for PFTs 13–16) and `unsat_aere_ratio` 0.003, where `clm6bugRecal0029.nc` has 0.01. |

### Default parameter files for the PR (2026-12-30)

The PR's clm6_0 namelist defaults (commit 8a0068d04) point to three new files, in `/glade/work/wwieder/grass_stem_params/`:

| Replaces (inputdata) | New file |
|---|---|
| `ctsm60_params.c260518.nc` | `ctsm60_params.c261218.nc` |
| `ctsm60-cam70_params.c260518.nc` | `ctsm60-cam70_params.c261218.nc` |
| `ctsm60-HH_params.c260518.nc` | `ctsm60-HH_params.c261218.nc` |

- **Made with** `make_default_grass_stem_params.py BASE.nc OUT.nc`, in the same folder. It prints every changed and added variable.
- **Contents:** each new file is its c260518 file plus:
  - for PFTs 12–16: `livewdcn` 70, `stem_flab`/`stem_fcel`/`stem_flig` 0/0.75/0.25, `stem_nretrans` 0.25, `stem_leaf_lai_low`/`stem_leaf_lai_high` 0.5/2.5, with the new variables 0 for other PFTs;
  - `cc_lstem`/`fm_lstem` set to `cc_leaf`/`fm_leaf` for PFTs 12–16 (only PFT 14 changes, 0.8/0.8 → 0.6/0.2);
  - `pheno_rain_threshold` 20 mm for all PFTs. This is for ESCOMP/CTSM#4461; this branch doesn't read it.
- **Stem off:** `stem_leaf` stays 0, so `grass_stem` is false and answers should not change. Setting `stem_leaf` > 0 for PFTs 12–16 is the only edit needed to turn the stem on with the 198/203 values.
- **Shared with #4461:** the same three names are #4461's clm6_0 defaults. These files are supersets of #4461's: they differ only in the grass `livewdcn`, `cc_lstem` and `fm_lstem`, plus the six grass stem variables. #4461's older c261218 versions in `/glade/work/wwieder/rain_threshold_paramfiles/` are superseded and must not go to inputdata. The clm5_0, clm4_5 and testmod files from #4461 stay in `rain_threshold_paramfiles`.
- **Not in inputdata yet.** Until they are, runs with the new defaults fail unless `paramfile` points to the `/glade/work` copies.
- **b4b checks (done 2026-12-30, all bit-for-bit):**
  - **grass_stem code**, in `/glade/derecho/scratch/wwieder/grass_stem_tests/tests_1230-164935de`:
    - `ERP_D_P64x2_Ld3.f10_f10_mt201.I2000Clm60BgcCrop.derecho_intel.clm-coldStart`: RUN and restart comparison PASS; h0a (659 fields), h0i, h1a and cpl.hi identical to the ctsm5.4.073 baseline.
    - `SMS_D.1x1_brazil.I1850Clm60BgcCropCrujraRsGs.derecho_gnu.clm-mimics_matrixcn`: RUN PASS; h0a (683 fields), h0i, h1a and cpl.hi identical to the ctsm5.4.073 baseline.
    - How they were run: with a local testmod pointing `paramfile` at a copy of `ctsm60_params.c261218.nc` with the same data, and `--skip-compare`. Their history files were then compared with cprnc against `/glade/campaign/cgd/tss/ctsm_baselines/ctsm5.4.073/<test>/`. Reports are in the `cprnc/` folder of the test root. The testmod and the copy were deleted afterwards.
  - **#4461 code**, in `/glade/derecho/scratch/wwieder/rain_threshold_tests/branch_gstemparams`: a `--keepexe` clone of the 12-18 `branch` case with the new `ctsm60_params.c261218.nc`, run for 1 year on NCGD0076. All 12 h0a files and the year-2 restart (614 fields) are identical to `base_b4bdev`, which is b4b-dev with `ctsm60_params.c260518.nc`. Reports are `rain_threshold_tests/cprnc/base_b4bdev_vs_branch_gstemparams.*.txt`.
- **PR descriptions:** the user updates them; agents may not edit ESCOMP/CTSM PRs. Complete new descriptions with the b4b results are in `/glade/work/wwieder/grass_stem_analysis/PR4464_body_new.md` and `PR4461_body_new.md`. Post them with `gh pr edit <N> --repo ESCOMP/CTSM --body-file <file>`. `PR4464_body_current.md` and `PR4461_body_current.md` hold the versions they replace. The #4461 version adds an AI NOTE alert for the passages that were drafted by AI; it must stay in.

## Tests

Two testmods exist. They are committed (a231c86bf) but not meant for the PR, because they point at `/glade/work`:
- `cime_config/testdefs/testmods_dirs/clm/grassStemParams`: sets `paramfile` to the test file (now the LAI-dependent file).
- `grassStemAnnual`: grassStemParams plus a monthly PFT-level tape with LIVESTEMC, LIVESTEMN, LEAFC, LEAFN, FROOTC, TLAI, NPP, LITFALLC and the allocation fluxes CPOOL_TO_LIVESTEMC(_STORAGE) and CPOOL_TO_LEAFC(_STORAGE).

Test roots are under `/glade/derecho/scratch/wwieder/grass_stem_tests/`. The latest, with the LAI-dependent ratio, are (run on NCGD0076, all PASS):
- `tests_1219-090027de`: the 8 BFB tests against `ctsm5.4.073`, all bit-for-bit (list `lists/grass_stem_bfb_tests.txt`).
- `tests_1219-090038de`: 7 grass-stem tests (list `lists/grass_stem_dyn_tests.txt`): 4 ERP with `grassStemParams` (coldStart Crop with matrix off and on, gnu noFUN_flexCN, I1850 ciso) and 3 `SMS_Ly3 I2000Clm60Bgc` with `grassStemAnnual` (default, `matrixcnOn_ignore_warnings`, `mimics`).
- **Realized stem:leaf**, (CPOOL_TO_LIVESTEMC + _STORAGE) / (CPOOL_TO_LEAFC + _STORAGE) from the monthly SMS_Ly3 output: median 0 when monthly TLAI < 0.3, 0.5–0.85 at TLAI 1–2, and 1.00 at TLAI > 3 for PFTs 12–14; never above 1. MIMICS has no months above TLAI 3.
- **Generic crops not exercised:** PFT 15 has 155 weighted patches in the non-crop f10 test but never grows (LEAFC, NPP 0), and that was also true before the stem existed for it. PFT 16 is absent. The crop stem path is untested at run time.

Older roots: `tests_1218-093708de` (the 5 grass-stem tests with both fixes, all PASS) and the two roots listed under "Fixes from /code-review" above (all PASS).

| Test root | Contents | Notes |
|---|---|---|
| `tests_1218-075353de` | 5 baseline tests, compared against `ctsm5.4.073` | After the NaN fix: **all PASS** incl. BASELINE. List: `grass_stem_bfb_tests.txt` |
| `tests_1218-075403de` | 5 grass-stem tests, no compare | ERP coldStart Crop (matrix off and on), ERP I1850Clm60Bgc ciso, ERP gnu noFUN_flexCN, SMS_Ly3 grassStemAnnual. After the NaN fix: 4 PASS; SMS_Ly3 FAIL (cpool drain) |

To check: `cat <testroot>/*/TestStatus | grep -v PASS`. Then look at the monthly LIVESTEMC cycle in the SMS_Ly3 `h1` output.

The earlier runs `tests_1218-061053de` (baseline, all PASS) and `tests_1218-065222de` (grass-stem, 3 FAIL from the NaN bug and the LITFALL namelist typo) are from before the fix.

The test list files live in a session scratchpad that may be cleaned. If they're gone, rebuild them from the table above. Submit with:

```
cd ~/grass_stem && ./run_sys_tests -f <list> [-c ctsm5.4.073 --skip-generate | --skip-compare --skip-generate] \
  --testroot-base /glade/derecho/scratch/wwieder/grass_stem_tests --account NCGD0076
```

The 2026-12-19 lists are in `/glade/derecho/scratch/wwieder/grass_stem_tests/lists/` (scratch, so subject to the purge policy, but not a session scratchpad).

## KONZ single-point experiment

- **Location:** `/glade/work/wwieder/grass_stem_KONZ/`. Run directories are `/glade/derecho/scratch/wwieder/<case>/run`.
- **Setup:** `setup_KONZ_cases.sh` builds the full set of cases; its output is in `setup.log`.
- **What differs between the two series:** only the parameter file. Baseline uses the default parameters; gstem uses the test parameter file.

| Stage | Baseline | Grass stem | Setup |
|---|---|---|---|
| AD | `KONZ_base.ad` | `KONZ_gstem.ad` | Cold start, accelerated, model years 0018–0218, 4 × 50 yr, RESUBMIT=3 |
| postAD | `KONZ_base.postad` | `KONZ_gstem.postad` | 0218–0318, 2 × 50 yr, starts from the AD 0218 restart |
| HIST | `KONZ_base.hist` | `KONZ_gstem.hist` | 2018-01 to 2024-12 (84 months), starts from the postAD 0318 restart |

### Common settings

- **Forcing:** NEON **v4**, read from local copies in `/glade/work/wwieder/neon_forcing/atm/cdeps/v4/KONZ/`, set via `user_nl_datm_streams`. Campaign storage doesn't have v4.
- **CO2 in AD and postAD:** constant 408.83 ppm.
- **CO2 in HIST:** `DATM_CO2_TSERIES=SSP3-7.0`. The default CMIP6 historical series ends in 2014.
- **HIST output:** NEON half-hourly `h1` at one file per year, plus a monthly per-PFT `h2` with LIVESTEMC, LIVESTEMN, LEAFC, LEAFN, FROOTC, TLAI, GPP, NPP, AGNPP, LITFALLC and TOTVEGC.
- **AD/postAD output:** annual `h0`. It does **not** include LIVESTEMC.

### Executables

| Build directory | Used by | Includes both fixes? |
|---|---|---|
| `KONZ_base.ad/bld` | `base.ad`, `base.postad` | No, but default parameters give identical results either way |
| `KONZ_gstem.ad/bld` | `gstem.ad`, `gstem.postad` | Yes (`build_gstem_ad2.log`) |
| `KONZ_base.hist/bld` | `base.hist`, `gstem.hist` | Yes (`build_base_hist3.log`) |

### Tethering

`tether.sh` runs as the POSTRUN_SCRIPT after every job.
- It reads `tether.cfg` in the case directory (NEXT_CASE, DONE_FILE).
- It submits the next case only after the stage's final restart file exists, and only once. The marker file `.tether_submitted` records that.
- **What to submit:** only the AD cases need submitting by hand. postAD and HIST are started by the tether.
- **Restarting a stage by hand:** delete `.tether_submitted` in that case directory.

### Jobs at handoff

| Job | What it is |
|---|---|
| 8585063 | `KONZ_base.ad`, later segment (past year 118 at 09:30) |
| 8585454 | `KONZ_gstem.ad`, third cold-start attempt, with both fixes, submitted about 09:40 |
| — | Earlier `gstem.ad` attempts 8584301 (NaN) and 8584569 (cpool drain) crashed; their logs and history were deleted |

Expected wall time is roughly 4 AD segments, 2 postAD segments and 1 HIST job per series, each ≤ 4 h on develop, plus queue waits.

Progress checks:
- `qstat -u $USER`
- `tail <rundir>/lnd.log.*`
- `ls <rundir>/*.r.*`

### Debug case

`KONZ_gstem.debug` is a debug build: cold start, 1 year, `finundation_method='h2osfc'`. Debug builds trap a divide-by-zero in the CH4 inundation stream setup at single points, which has nothing to do with this work. Keep the case for reproducing crashes, or delete it.

### KONZ AD comparison so far

`analysis/compare_ad.py` in the KONZ directory compares the annual `h0a` files that exist in both AD (or postAD) runs. It writes `konz_ad_base_vs_gstem.png` and `.csv` and runs in the `npl` conda env: `python compare_ad.py ad`. It still has KONZ paths hard-coded; give it a site argument before using it for CPER.

At model years 18–81 (64 years, still accelerated spinup), gstem vs base means were:
- GPP 1437 vs 1527 gC/m²/yr (−5.9%)
- NPP 588 vs 577 (+1.8%)
- TLAI 1.56 vs 1.90 (−17.9%)
- TOTVEGC 674 vs 675 (−0.1%)

GPP drops most in the dry years of the 7-year forcing cycle. CPOOL stays at 0 with the cpool fix.

## CPER single-point experiment

The same experiment at CPER (Central Plains Experimental Range), started 2026-12-18.

- **Location:** `/glade/work/wwieder/grass_stem_CPER/`. Cases are `CPER_{base,gstem}.{ad,postad,hist}`, with the same stages, lengths, CO2, output and tethering as KONZ.
- **Setup:** `setup_site_cases.sh <SITE>` (log in `setup.log`). It is a site-generic copy of `setup_KONZ_cases.sh`, with `GMAKE_J=4` added. For another NEON site: download its v4 forcing, then run the script with the site code.
- **Forcing:** NEON v4 CPER, 84 monthly files (2018-01 to 2024-12) in `/glade/work/wwieder/neon_forcing/atm/cdeps/v4/CPER/`. They were downloaded from `storage.googleapis.com/neon-ncar/NEON/atm/cdeps/v4/CPER/` (URL list in `urls.txt` there).
- **Executables:** `CPER_base.ad/bld` (used by both AD and postAD cases) and `CPER_base.hist/bld` (both HIST cases). Both were built from the current code with both fixes, so sharing them is fine.
- **Jobs submitted** to P93300041 (the LMWG account) at about 10:30:

| Job | Case |
|---|---|
| 8586816 | `CPER_base.ad` |
| 8586819 | `CPER_gstem.ad` |

## NOGP and BARR (C3 grass sites)

Both KONZ and CPER are 100% C4 grass (PFT 14) in the NEON surface data. These two sites cover the other grass PFTs; each is 100% of one PFT.

| Site | PFT | Forcing used | Why |
|---|---|---|---|
| NOGP, Northern Great Plains (ND) | 13, C3 grass (stem:leaf 0.3) | **2018–2021**: tower data plus **PRISM precipitation** (`CLM_USRDAT_NAME=NEON.PRISM`) | Tower precip is missing for 84% of 2020 and 16% of 2021. PRISM `NOGP_2022.nc` stops at 31 May 2022, so 2018–2021 are the only complete PRISM years. |
| BARR, Utqiaġvik (AK) | 12, C3 arctic grass (stem:leaf 0.05) | **2020–2024** tower data only | 2018 is missing all precip and ~28% of other variables; 2019 is missing ~48% of precip. No PRISM in Alaska. |

- Missing values in the v4 files are stored as −9999 (not NaN), so a gappy year would silently feed the model −9999 mm/s precip. KONZ and CPER have no gaps in 2018–2024.
- NOGP uses a 4-year forcing cycle and a 48-month HIST; BARR a 5-year cycle and a 60-month HIST. A first NOGP attempt with 2018–2022 (jobs 8587017/8587018) aborted at the PRISM gap on 2022-05-31.
- **Locations:** `/glade/work/wwieder/grass_stem_NOGP/` and `/glade/work/wwieder/grass_stem_BARR/`. Forcing is in `/glade/work/wwieder/neon_forcing/atm/cdeps/v4/{NOGP,BARR}/`.
- **Setup:** `setup_site_cases.sh` now takes optional `YR_START`, `YR_END` and `USRDAT` environment variables:
  - `USRDAT=NEON.PRISM YR_START=2018 YR_END=2021 ./setup_site_cases.sh NOGP`
  - `YR_START=2020 YR_END=2024 ./setup_site_cases.sh BARR`
- **AD jobs submitted** to P93300041 on 2026-12-18: BARR 8587099 (base), 8587102 (gstem); NOGP resubmitted with 2018–2021 as 8587553 (base), 8587554 (gstem).

## gstemfire sensitivity runs (KONZ, CPER)

At the C4 sites, a third chain, `<SITE>_gstemfire.{ad,postad,hist}`, is identical to `gstem` except for the parameter file. `/glade/work/wwieder/grass_stem_params/ctsm60_params_grass_stem_c4fire.c261218.nc` sets PFT 14 `cc_lstem`/`fm_lstem` to the leaf values (0.6/0.2, instead of 0.8/0.8). Only those two values differ from the original file.

- **Why:** fire is significant at CPER. Over the last 35 postAD years, fire C loss is about 45 gC/m²/yr against NPP of about 183, with about 12%/yr burned. At KONZ it is about 9 gC/m²/yr, or 2% burned.
- **NOGP and BARR** (PFTs 13 and 12) are unaffected by this file, so they keep the original.
- **Setup:** `/glade/work/wwieder/grass_stem_CPER/setup_gstemfire.sh <SITE>` clones the finished gstem chain with `--keepexe`, so the executables are the same as gstem. It resets `CONTINUE_RUN` and `DRV_RESTART_POINTER`, repoints `finidat`, and re-tethers. `case.setup --reset` cleared `BUILD_COMPLETE`, so it was set back to TRUE by hand.
- **AD jobs submitted 2026-12-18 ~17:40:** KONZ_gstemfire.ad 8589636, CPER_gstemfire.ad 8589639. postAD and HIST follow via the tether.
- **Result:** no effect. Through HIST, gstemfire matches gstem at both sites (fire C loss 8.8 vs 8.9 gC/m²/yr at KONZ, 41 vs 41 at CPER; GPP, LAI and fluxes the same). `compare_hist.py` (see "Results") includes the gstemfire series.

## HIST end-of-record fix (applies to all sites)

`KONZ_base.hist` (job 8587263) ran 2018–2024 but aborted on the very last half-hour step, with `shr_stream_findBounds ERROR: rDateIn >= rDategvd limit true`. HIST forcing streams default to `taxmode=limit`, and interpolating the final step needs a 1 Jan data point after the record ends. The abort lost the 2025-01-01 restart and the December 2024 monthly `h2` sample.

- **Fix:** `<stream>:taxmode = extend` **and** `<stream>:dtlimit = 1.e30` (CDEPS refuses `extend` without it, which made the first retries, jobs 8588024 and 8588365, abort at startup) for every `NEON*` stream in `user_nl_datm_streams` of all 8 HIST cases, checked in `CaseDocs/datm.streams.xml`. `setup_site_cases.sh` now adds it automatically.
- **Rerun:** `KONZ_base.hist` was continued from the 2024-01-01 restart for 12 months as job 8589171 (with `KONZ_gstem.hist`, full 2018–2024, as job 8589172), with `CONTINUE_RUN=TRUE`, `STOP_N=12` and `DRV_RESTART_POINTER=rpointer.cpl.2024-01-01-00000`. A crashed run leaves the pointer stale, so `case.submit` refuses to continue without that setting. Output for 2018–2023 is from the original run.

## Results (2026-12-19)

Posted on LMWG_dev #198: the main summary (https://github.com/NCAR/LMWG_dev/issues/198#issuecomment-7869801747) and the cal0012 HIST cross-check (#issuecomment-7869907012). The figures still have to be added to the first comment by hand.

### NEON sites, HIST (all 30 site runs finished)

- **Script:** `/glade/work/wwieder/grass_stem_analysis/compare_hist.py [SITE ...]` (npl env, about 10 s). Outputs go to `hist/`: `<site>_hist.png`, `allsites_hist_summary.png` and `hist_stats.csv`.
- **Tower data:** NEON v3 eval files in `/glade/work/wwieder/NEON/neon_v3/eval_files/<SITE>/` (2018-01 to 2024-06). Model half-hours are kept only where the tower has data, then averaged to monthly.
- **Model NEE:** computed as AR + HR − GPP from the half-hourly `h1a` tape, which has no fire or land-use fluxes.
- **h1a timestamps:** they are mid-interval with float jitter, so shift and floor them rather than round.

| Site (grass) | Years | Annual GPP, base → gstem (gC/m²/yr) | Mean LAI | Peak stem / peak leaf C (gC/m²) | GPP bias vs tower (µmol/m²/s) |
|---|---|---|---|---|---|
| KONZ (C4) | 2018–24 | 1458 → 1353 (−7%) | 1.71 → 1.39 | 34 / 64 | +1.20 → +0.92 |
| CPER (C4) | 2018–24 | 386 → 369 (−4%) | 0.34 → 0.29 | 18 / 31 | +0.37 → +0.31 |
| NOGP (C3) | 2018–21 | 397 → 341 (−14%) | 0.70 → 0.60 | 9 / 32 | −0.14 → −0.29 |
| BARR (C3 arctic) | 2020–24 | 102 → 98 (−3%) | 0.09 → 0.09 | 1 / 22 | −0.02 → −0.03 |

- **GPP against the tower:** grass stem reduces the baseline's high GPP bias at the C4 sites, and makes the fit worse at NOGP, where the baseline was already slightly low.
- **NEE and latent heat:** barely changed. The tower net sink at KONZ (about −0.7 µmol/m²/s) is missed by both runs, which are close to neutral after spinup.
- **CPER 2022:** no growth in either run.

### NEON sites, HIST with LAI-dependent stem:leaf (gstemdyn, 2026-12-19)

- **Cases:** `<SITE>_gstemdyn.hist` in each `/glade/work/wwieder/grass_stem_<SITE>/`, made by `/glade/work/wwieder/grass_stem_CPER/setup_gstemdyn_hist.sh <SITE>`. Each is a clone of `<SITE>_gstem.hist` with its own build (from `~/grass_stem` e6c5f77b0, built by `build_gstemdyn_hist.sh` in the same directory) and `paramfile` = `ctsm60_params_grass_stem_dyn.c261219.nc`. That is the only namelist difference.
- **Initial state:** HIST only, starting from the existing **gstem** postAD 0318 restart (spun up with the fixed ratio). No new AD/postAD.
- **Runs:** NCGD0076, jobs 8599005 (KONZ), 8599010 (CPER), 8599012 (NOGP), 8599013 (BARR); all finished over their full periods.
- **Analysis:** `compare_hist.py` now takes `RUNS` (default `base,gstem,gstemdyn`) and `OUTDIR` (default `hist_dyn`) environment variables. New outputs are in `/glade/work/wwieder/grass_stem_analysis/hist_dyn/`. The original comparison is reproduced with `RUNS=base,gstem,gstemfire OUTDIR=hist python compare_hist.py` (gstemfire is now drawn yellow). The previous script version is `compare_hist.orig_c20261219.py`.

| Site | Annual GPP, base → gstem → gstemdyn (gC/m²/yr) | GPP bias vs tower (µmol/m²/s) | Max monthly-mean LAI, gstem → gstemdyn |
|---|---|---|---|
| KONZ (C4) | 1458 → 1353 → 1345 | +1.20 → +0.92 → +0.89 | 2.46 → 2.43 |
| CPER (C4) | 386 → 369 → 372 | +0.37 → +0.31 → +0.32 | 1.18 → 1.20 |
| NOGP (C3) | 397 → 341 → 344 | −0.14 → −0.29 → −0.29 | 1.27 → 1.27 |
| BARR (C3 arctic) | 102 → 98 → 99 | −0.02 → −0.03 → −0.03 | 0.46 → 0.47 |

- **Fluxes barely change** from gstem: NEE, latent heat and fire are within a few percent.
- **The realized stem:leaf now varies by year** (each year's peak stem C / peak leaf C, from the monthly `h2`):

| Site | gstem (fixed) | gstemdyn, by year |
|---|---|---|
| KONZ, 2018–24 | 0.51–0.53 (0.63 in 2023) | 0.52, 0.56, 0.59, 0.64, 0.66, 0.81, 0.33 |
| CPER, 2018–24 | 0.59 | 0.59, 0.66, 0.62, 0.51, — (2022, no growth), 0.39, 0.41 |
| NOGP, 2018–21 | 0.29–0.30 | 0.30, 0.24, 0.25, 0.42 |

- **One-year lag:** grasses have `fcur` = 0, so each year's leaves and stems are displayed from storage allocated in the previous growing season. A year's stem:leaf reflects the previous year's canopy. KONZ 2023 (peak LAI 0.89) still had stem:leaf 0.81, from storage built in dense 2022; after the poor 2023 canopy, 2024 dropped to 0.33. The first HIST year matches gstem exactly, since it grows from storage built in the gstem postAD.
- **Why multi-year means barely move:** most allocation happens when GPP is high, near peak LAI. At these sites peak LAI is about 1.5–2.9, where the dynamic ratio (0.5–1.0) brackets the fixed 0.3–0.6. The rule should matter more where canopies are sparse, which is where the global 198 run lost cells.

### Global f19 AD test (case 198 vs 189)

- **Case:** `/glade/work/wwieder/clm6_bug_fixes/ctsm5.4.073_audit_all_cal0012_grass_stem_f19_BGCcrop_198_AD_grassdiag`. The "198" in the name is intentional.
- **Code and build:** built from `~/audit-all_grass-stem` (b198ba409). Built and run on project **NCGD0076**.
- **Run:** cold start, accelerated spinup, 30 years in one job (job 8597085, about 1 h 50 min), river model off (MOSART_MODE=NULL).
- **Output:** the same daily per-PFT `h1` tape as 189, plus stem fields: LIVESTEMC, LIVESTEMC_STORAGE, LIVESTEMN, CPOOL_TO_LIVESTEMC, LIVESTEM_MR, LIVESTEMN_TO_RETRANSN, M_LIVESTEMC_TO_FIRE and M_LIVESTEMC_TO_LITTER_FIRE. There is no history field for grass stem phenology litterfall.
- **Parameter file:** `/glade/work/wwieder/clm6_bug_fixes/paramfiles/clm6bugRecal0012_grass_stem.nc`. It is `clm6bugRecal0012.nc` plus:
  - stem_leaf 0.05 / 0.3 / 0.6 for PFTs 12 / 13 / 14;
  - livewdcn 70;
  - stem_flab / stem_fcel / stem_flig 0 / 0.75 / 0.25;
  - stem_nretrans 0.25.

  Stem fire parameters `cc_lstem`/`fm_lstem` stay at 0.8/0.8, so PFT 14 does not use the leaf values.
- **Control:** `ctsm5.4.069_audit_all_cal0012_f19_BGCcrop_189_AD_grassdiag`. It was built from `audit-all-fixes` 509956432, 354 commits behind 2fdea236c, so **198 − 189 also includes later audit fixes**.
- **Scripts:** in `/glade/work/wwieder/grass_stem_analysis/global/`:
  - `grass_stem_maps.py` reads the daily per-PFT `h1a` files for the last N years and caches per-patch max monthly LAI, GPP and TOTVEGC in `/glade/derecho/scratch/wwieder/grass_stem_global/`. It draws `grass_stem_maps_y28-30.png` in the style of `pft_lai_gpp_cue.py` (issue #193) and writes a table.
  - `grass_stem_newdead_map.py` draws `grass_stem_newdead_map_y28-30.png`.
  - `compare_global_grass.py` writes the zonal and seasonal plots.

Years 28–30, cells with PFT weight ≥ 0.05:

| PFT | max LAI 189 → 198 | GPP (PgC/yr) | TOTVEGC (PgC) | newly dead (max LAI < 0.1) | of those, alive in cal0012 HIST 1850–69 |
|---|---|---|---|---:|---:|
| 12 C3 arctic | 3.07 → 2.98 | 5.22 → 5.15 (−1%) | 5.63 → 5.61 | 2 | 0 |
| 13 C3 | 2.36 → 1.81 | 7.91 → 6.47 (−18%) | 6.15 → 5.21 (−15%) | 59 | 18 |
| 14 C4 | 2.92 → 2.23 | 29.44 → 25.92 (−12%) | 12.45 → 11.99 (−4%) | 11 | 1 |

LAI is area-weighted. GPP and TOTVEGC are PFT totals.

- **Most newly dead cells die anyway:** 53 of the 72 are also dead (max LAI about 0) in the first 20 years of the cal0012 HIST run, which started from a full spinup (`/glade/derecho/scratch/wwieder/audit_survival/cal0012_maxTLAI_1850-1869.npz`). For these, grass stem only brings the death earlier. That includes the Angola–Zambia C4 cluster.
- **Cells lost because of grass stem:** about 19, all of them marginal in HIST.
  - **C3 (18):** the US southern High Plains near 102.5°W, eastern Botswana, western Kazakhstan and inland Queensland.
  - **C4 (1):** the Himalayan foothills.
- **Many more C3 cells are close to the threshold:** the unweighted median max LAI per C3 cell drops from 1.62 to 0.64.
- **C4 TOTVEGC:** it falls much less than GPP, because the stem pool (about 16 gC/m² on average) partly offsets the lower leaf carbon.
- **Stems that never shed:** south of 23.5°N, PFT 13 and 14 stems never reach zero over the year (minimum about 3 and 14 gC/m²).

### Global f19 AD with LAI-dependent stem:leaf (198 dyn, done 2026-12-19)

- **Case:** `/glade/work/wwieder/clm6_bug_fixes/ctsm5.4.073_audit_all_cal0012_grass_stem_dyn_f19_BGCcrop_198_AD_grassdiag`, built from `~/audit-all_grass-stem` at 89a5b5df8.
- **Setup:** identical to 198 (compset, grid, 30-yr AD cold start, REST_N=10, 3 h wallclock, NCGD0076, MOSART off, same `hist_fincl2`/`h1` tape and `boreal_peatfire_c`). The generated namelists differ from 198 only in `paramfile` = `clm6bugRecal0012_grass_stem_dyn.nc`.
- **Two differences from 198, not one:** the LAI-dependent ratio, and stem fire parameters set to the leaf values (PFT 14 `cc_lstem`/`fm_lstem` 0.6/0.2 instead of 0.8/0.8). A comparison with 198 mixes the two, although the NEON gstemfire runs found no fire effect.
- **Run:** job 8598430, about 1 h 50 min, finished and archived 2026-12-19 11:37.
- **Generic crops not exercised:** PFTs 15–16 have no patches in these BGCcrop runs (crops are explicit), so the generic-crop stem path has still not run anywhere.
- **Scripts:** `grass_stem_maps.py` and `grass_stem_newdead_map.py` now take an `EXP` environment variable: `gstem` (default, 198) or `gdyn` (this case). Run as `EXP=gdyn python grass_stem_maps.py` and `EXP=gdyn python grass_stem_newdead_map.py`. Outputs are `grass_stem_dyn_maps_y28-30.png`, `grass_stem_dyn_maps_table.md` and `grass_stem_dyn_newdead_map_y28-30.png`, with the per-patch cache `gdyn_grass_y0028-0030.npz`. The pre-change scripts are kept as `*.orig_c20261219.py`. The only change to the default output is the newly-dead map title, which now reads "198 grass stem".
- **Posted** as a follow-up on LMWG_dev #198 (https://github.com/NCAR/LMWG_dev/issues/198#issuecomment-7880797921), text only; figures to be added by hand.

Years 28–30, cells with PFT weight ≥ 0.05:

| PFT | max LAI 189 / 198 / 198 dyn | GPP (PgC/yr) 189 / 198 / 198 dyn | TOTVEGC (PgC) 189 / 198 / 198 dyn | newly dead vs 189: 198 / 198 dyn |
|---|---|---|---|---:|
| 12 C3 arctic | 3.07 / 2.98 / 2.04 | 5.22 / 5.15 / 4.42 (−15%) | 5.63 / 5.61 / 5.08 (−10%) | 2 / 0 |
| 13 C3 | 2.36 / 1.81 / 1.44 | 7.91 / 6.47 / 5.96 (−25%) | 6.15 / 5.21 / 4.69 (−24%) | 59 / 5 |
| 14 C4 | 2.92 / 2.23 / 2.31 | 29.44 / 25.92 / 27.52 (−7%) | 12.45 / 11.99 / 12.21 (−2%) | 11 / 0 |

LAI is area-weighted. GPP and TOTVEGC are PFT totals; percentages are 198 dyn relative to 189.

- **The die-off is almost gone:** of the 72 cells newly dead in 198, 69 are alive in 198 dyn (PFT 12: 2 of 2; PFT 13: 56 of 59; PFT 14: 11 of 11, including the Angola–Zambia cluster). Of the 5 PFT 13 cells newly dead in 198 dyn, 3 were also dead in 198. Marginal grasses (LAI < 0.5) no longer allocate to stem.
- **Fewer cells near the threshold:** the unweighted median max LAI per C3 cell is 0.80, against 0.64 in 198 and 1.62 in 189.
- **C4 grass is closer to 189** than in 198 (GPP loss −1.9 instead of −3.5 PgC/yr). Part of this may come from the PFT 14 fire change rather than the LAI rule; this run can't separate them.
- **C3 grasses lose more than in 198.** The maximum stem:leaf of 1.0 is far above the fixed 0.05 (PFT 12) and 0.3 (PFT 13), so productive C3 grassland now allocates much more to stem. PFT 12 goes from almost no change to about −1 m²/m² max LAI. PFT 13 losses are concentrated in the eastern US and in Europe through central Asia. A lower maximum `stem_leaf` for C3 grasses, or for PFT 12 alone, is the obvious knob.

### Global spinup series with LAI-dependent stem:leaf (done 2026-12-23)

- **Cases:** `/glade/work/wwieder/clm6_bug_fixes/ctsm5.4.073_audit_all_cal0012_grass_stem_dyn_f19_BGCcrop_198_{AD,SASU,pSASU,HIST}`, built from `~/audit-all_grass-stem` at 89a5b5df8, project NCGD0076, `paramfile` = `clm6bugRecal0012_grass_stem_dyn.nc`. They mirror the cal0012 189 series; the generated namelists differ from 189 only in `paramfile` (`boreal_peatfire_c` = 0.58d-4 is set explicitly to match 189).
- **Scripts** (in `/glade/work/wwieder/clm6_bug_fixes/`): `setup_grass_stem_dyn_198_series.sh` (steps `base`, `clones`, `tether`), `build_grass_stem_dyn_198_series.sh` (builds AD and HIST; SASU and pSASU reuse the AD build), and `tether_series.sh`.
- **Stages:**
  - AD: 3 × 120 yr (to year 361);
  - SASU: hybrid from AD year 361, 3 × 120 yr;
  - pSASU: hybrid from SASU year 361, 2 × 120 yr;
  - HIST: startup 1850 from pSASU year 241. It runs 51 yr on 1901–1920 forcing, then 3 × 41 yr on 1901–2023 forcing, with restarts at 1901, 1942, 1983 and 2024 as in 189.
- **Tethering:** `tether_series.sh` is the `POSTRUN_SCRIPT` of every case, configured by a `tether.cfg` in each case directory.
  - Spinup stages: when the stage's final restart exists, it submits a 1-core develop job that waits (`afterok`) on that segment's st_archive job and then runs `case.submit` in the next case. Logged in `tether_next.log`, and it runs once (marker `.tether_submitted`).
  - HIST: after the first 51-yr segment, it switches to the continuation settings (`DATM_YR_END`=2023, `DATM_SKIP_RESTART_READ`, `CONTINUE_RUN`, `STOP_N`=`REST_N`=41, `RESUBMIT`=3). Marker `.tether_hist_switched`.
- **Status:** finished 2026-12-23. All stages ran through the tethers, and HIST has restarts at 1901, 1942, 1983 and 2024. The 197 survival3 series (`ctsm5.4.073_audit_all_cal0012_grass_survival3_f19_BGCcrop_197_*`) finished the same day. Time series and maps against 189 cal0012 are made by `timeseries.py STAGE` and `maps.py STAGE` in `/glade/work/wwieder/clm6_bug_fixes/grass_series_timeseries/`. So far they have been run for AD (year 360) and SASU (year 300); results are in issue #198.

## Draft PR (ESCOMP/CTSM, target `b4b-dev`)

- **PR:** ESCOMP/CTSM#4464, open as a draft from `wwieder:grass_stem`. Its head is 1ac715b5d (2027-01-01) plus this notes update. CTSM's `AGENTS.md` forbids agents from editing or commenting on ESCOMP/CTSM issues or PRs, so the user makes all PR edits.
- **Text:** the original draft is `/glade/work/wwieder/grass_stem_analysis/PR_draft_grass_stem.md`. The user wrote the summary. The description resolves #4455 and has a "TODO before review" list. The user has posted the default-parameter-file and b4b updates. The next version of the description, with the Tech Note TODO ticked, is `/glade/work/wwieder/grass_stem_analysis/PR4464_body_new.md`, to post with `gh pr edit 4464 --repo ESCOMP/CTSM --body-file <file>`. The user added a comment with the stem:leaf function figure, `/glade/work/wwieder/grass_stem_analysis/figures/stem_leaf_function.png`.
- **Checks done:** against `b4b-dev` the PR is exactly the six grass_stem commits, a test merge has no conflicts, and the only whitespace-only diffs are reindentation of code newly wrapped in `if (grass_stem)` blocks (allowed). Redo these checks if the branch changes, and update the PR description to match.

## Deferred decision: forced annual stem shed

**Finding (SMS_Ly3 in `tests_1218-093708de`, per-patch monthly LIVESTEMC, 2001–2002).** Stem turnover follows leaf turnover exactly. PFT 12 (seasonal-deciduous) sheds its stem fully every year in about 95% of patches. For PFT 13 and 14 (stress-deciduous), only about 52% of patches shed fully. In the rest, mostly tropical or subtropical (median latitude 15–30°), the grass never goes dormant: after one leaf lifespan it switches to continuous background litterfall (`bglfr`, with the `lgsf` ramp in `CNStressDecidPhenology`), and the stem never reaches zero. In 2002, 47 C3 and 38 C4 patches kept at least half of their peak stem C all year.

**Context.** The standing pool persists, but the carbon in it is young. With `leaf_long` = 0.31 yr (C3) and 0.14 yr (C4), only about 4% of C3 stem C and essentially no C4 stem C survives past a year. A forced shed would mainly change the shape of the annual cycle and add a once-a-year litter pulse in aseasonal grasslands. At the NEON sites, CPER, NOGP and BARR shed fully every year, but KONZ does not: leaf and stem decline slowly through winter and are shed in February–March, and in 2023 there was no onset or offset at all, so the stem stayed at about 12 gC/m² all year. The baseline leaves do the same, so this comes from the existing stress-deciduous phenology. In the global 198 run, PFT 13 and 14 stems south of 23.5°N never drop to zero over the year (see "Results").

**Decision (2026-12-18):** a forced annual shed is wanted, but its implementation is deferred until the default-plan results (the four NEON sites, and global runs if possible) have been looked at.

**Options considered:**
1. **Annual shed driven by `days_active` (recommended).** `days_active` counts days since last dormancy, is on the restart file (`CNVegStateType`), and grows without limit in never-dormant patches. Each time it crosses a multiple of 365, shed the stem over an `ndays_off`-long (15-day) window. The rate is chosen so the pool empties by the window's end, and the last step drops the remainder. This would go in the background-litterfall branch of `CNBackgroundLitterfall`, which already calls `GrassStemLitterfall`, so the 25% N retranslocation, the litter chemistry, and the matrix and isotope paths come for free. No new state, and BFB with default params. Downside: in aseasonal grasslands the shed date is wherever the 365-day clock lands.
2. **Dedicated "days since last stem shed" counter.** Reset whenever the stem fully empties (normal offset or forced shed), with a forced shed at 365 days. It doesn't depend on `days_active` semantics, but needs a new restart variable (plus initial-condition handling) and probably a history field. Same behavior as 1 in practice.
3. **Climate-timed shed.** Shed at a hemisphere-specific date or at the start of the driest or coldest period, from a running mean of soil moisture or temperature. More realistic timing, but more code and parameters, and it still needs option 1 or 2 as a backstop for aseasonal sites. A later refinement.
4. **Faster stem turnover only** (a separate stem longevity). Rejected: the pool still never reaches zero, and it breaks the "stem turnover matches leaf turnover" decision.

**Testing for whichever option is chosen:** the BFB baseline list and the 5 grass-stem tests. SMS_Ly3 should show every PFT 13/14 patch reaching about zero stem once a year. Check, rather than assume, that the NEON-site results barely change.

## Open items / next steps

1. **Done (2026-12-18/19).** All tests pass, BFB included. All NEON chains, including gstemfire, finished, and the HIST results are reviewed. The global 198 AD run is done and compared with 189. The LAI-dependent ratio is implemented and tested, and NEON gstemdyn HIST runs are done. See "Results".
2. **Global gstemdyn analysis: done (2026-12-19).** 69 of the 72 cells newly dead in 198 survive, but C3 grasses lose more LAI and GPP (see "Global f19 AD with LAI-dependent stem:leaf"). Still open: whether to lower the maximum `stem_leaf` for C3 grasses, especially PFT 12. Follow the running spinup series (see "Global spinup series") through HIST.
3. **Clean global control.** Build a 30-yr AD control from `~/ctsm-audit-all-fixes` at 2fdea236c, with the same settings as 198 and `clm6bugRecal0012.nc`. That separates the grass-stem effect from the later audit fixes. Optionally also continue 198 and the control past year 30 (or run postAD), since more marginal C3 cells may die as pools equilibrate.
4. **Dynamic stem allocation: done (2026-12-19).** Implemented as the LAI-dependent ratio (`GrassStemLeaf`, see "What this is" and `GRASS_STEM_PLAN.md`), with instantaneous TLAI and maximum `stem_leaf` 1.0 for all PFTs. Still open: whether 0.5/2.5/1.0 are the right values, and whether a one-year lag from storage allocation (see the gstemdyn NEON results) is acceptable.
5. **NEON runs on `audit-all_grass-stem` (optional).**
   - **The branch:** `audit-all_grass-stem` (worktree `~/audit-all_grass-stem`) has the three grass-stem commits from this branch on top of `audit-all-fixes`, which bundles the audit bug fixes, 165 commits beyond ctsm5.4.073.
   - **Why rerun:** all current NEON runs are built from `~/grass_stem` (ctsm5.4.073 plus grass stem only), so they don't include the audit fixes. New base and gstem chains on `audit-all_grass-stem` would show the grass-stem effect with those fixes in place.
   - **What new runs need:**
     - new case directories, so the current results are kept for comparison;
     - new builds, since the source tree is different;
     - `SRC` in `setup_site_cases.sh` (currently `/glade/u/home/$USER/grass_stem`) pointed at the new worktree;
     - the same forcing choices: NOGP with PRISM 2018–2021, BARR with 2020–2024;
     - the HIST `taxmode`/`dtlimit` settings, which the script already adds.
   - **Keep the branches in sync:** `audit-all_grass-stem` has its own copy of this file. Any further grass-stem code changes made here need to be carried over to that branch too (the generic-crop and LAI-dependent commits were cherry-picked on 2026-12-19).
6. **Decide on the forced annual stem shed.** The default-plan results are now in; see "Deferred decision" above. KONZ 2023 and the global tropics and Southern Hemisphere both show stems that never shed.
7. **Setup scripts share executables** between base and gstem via `--keepexe`. Any code change means rebuilding before rerunning: the old base/gstem/gstemfire executables predate the LAI-dependent ratio, which is why the gstemdyn HIST cases have their own builds. Use `setup_site_cases.sh` (CPER directory) for new sites.
8. **Before review of the PR** (see "Draft PR"):
   - **Done (2026-12-30):** `cc_lstem`/`fm_lstem` set to the leaf values, and the new parameters added with the stem off, in the three clm6_0 default files (see "Default parameter files for the PR"). b4b confirmed. Still open: adding the files to inputdata, and whether the stem should be on by default. The NEON and testmod file `ctsm60_params_grass_stem_dyn.c261219.nc` still has 0.8/0.8 for PFT 14.
   - Consider a grass-stem test in `aux_clm`, and one where generic crops (PFTs 15–16) grow.
   - Remove the testmods that point at `/glade/work`, and these notes.
   - **Tech Note: done (2027-01-01, commit 17ba83132).** New subsection "Grass live stem" in CN Allocation (2.20.3.1 in the built docs): switch, LAI ramp equation, and grass-stem lines in the C and N allometry equations. Also: stem offset and background litterfall, N retranslocation, litter fractions and the no-livewood-turnover note in Vegetation Phenology and Turnover; gap and fire mortality to litter in Plant Mortality and Fire; one-line notes in Plant Respiration and CN Pools. Two existing errors fixed separately (commit 1ac715b5d): the Fire chapter's PFT parameter table now matches `ctsm60_params.c261218.nc` (BDT tropical and C4 grass rows, BET tropical `CC_ts`, and `u_max` for four PFTs), with a caption note on grass stem mortality; and Eq. `N_litterfall_froot` now uses `CF_froot,litter`. Table column mapping used: `CC_stem` = `cc_lstem`, `CC_ts` = `cc_other`, `M_livestem,1` = `M_deadstem` = `fm_droot`, `M_root` = `fm_root`, `M_ts` = `fm_other`, `M_livestem,2` = `fm_lstem` − `fm_droot`, ξ = `fm_dstem` (not read by the fire code; equal to `fm_droot` for every PFT), `u_max` = `fsr_pft`, β = `rswf_min`/`rswf_max`; `CC_root` is 0 in the code.
   - **Building the docs:** the Podman container wouldn't load on Casper, so the docs were built on Derecho with `ctsm_pylib` (no `-d`). That environment lacks `myst-parser`; install it to a scratch folder with `pip install --target <dir> --no-deps myst-parser==5.0.0 markdown-it-py mdit-py-plugins mdurl`, set `PYTHONPATH=<dir>`, then run `cd doc && ./build_docs -b _build -c --num-make-jobs 1`. The build must be inside the repo. It takes about a minute, treats warnings as errors, and writes about 80 MB to `doc/_build` (git-ignored; delete afterwards).
9. **Known gaps, not changed:**
   - Patch-shrink, gross unrepresented land-use change and wood harvest treat grass live stem through existing paths: conversion flux, atmosphere, trees only.
   - `gresp_storage_to_xfer` is done only for woody PFTs. This is a pre-existing quirk.
   - CLM45default and Li2014 fire changes are compile-checked only.
   - Fire: Li2016, Li2021 and Li2024 (the CLM6 default, `li2024crujra`) don't override `CNFireFluxes`; they inherit the grass-stem handling in `CNFireBaseMod`. Li2014 has its own patched copy. Li2024 fuel load (`totvegc - rootc + litter`) includes grass stem automatically.
   - **Grass stem fire parameters:** grass `cc_lstem`/`fm_lstem` were unused before. In the original test file PFT 14 has 0.8/0.8, against leaf values of 0.6/0.2. Decision (2026-12-18, reaffirmed 2026-12-19 for all grasses): stems burn like leaves. The gstemfire runs found no effect at KONZ or CPER. The global 198 case still uses 0.8/0.8; the global gstemdyn case uses the leaf values. Carry them into the official parameter file (it's a TODO on the draft PR).
   - **Generic crops (PFTs 15–16):** they are not prognostic crops and have no special handling in the vegetation biogeochemistry, so their stem follows the grass path. Fire uses `baf_crop` for them via `is_crop`, and on patch shrink their live stem goes to the conversion flux like grass. Not yet exercised at run time: the tests don't grow them, and BGCcrop global runs have no PFT 15–16 patches.
