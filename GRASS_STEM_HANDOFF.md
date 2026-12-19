# Grass live stem in CTSM: handoff

Status as of 2026-12-18, about 10:30 MST. The design rationale is in `GRASS_STEM_PLAN.md`, next to this file.

## What this is

Grasses (PFT 12 c3_arctic, 13 c3_non-arctic, 14 c4) can now put carbon and nitrogen into an aboveground **live stem** pool.

- **The pool turns over every year.** Stem litterfall runs at the same rate as leaf litterfall: offset litterfall, plus background litterfall where it applies. So a stem pool never lasts more than a year.
- **No live → dead stem turnover** for grass.
- **25% of stem N is retranslocated** at senescence.
- **Stem litter is 25% lignin and 75% cellulose.**
- **htop and tsai are unchanged.**

The feature is switched on only by parameters. A grass PFT gets a stem when it has `woody==0` and `stem_leaf>0`. The default parameter file has `stem_leaf=0` for grasses, so default runs are **bit-for-bit** with ctsm5.4.073. That was confirmed before the NaN fix and is being re-confirmed now.

## Code

- **Where it is:** worktree `~/grass_stem`, branch `grass_stem`, based on `ctsm5.4.073` (05034f489).
- **Commit status:** nothing is committed yet. 15 source files are modified; see `git -C ~/grass_stem diff --stat`.
- **The switch:** `pftcon%grass_stem(ivt)`, set in `pftconMod.F90`.
- **New optional parameters:** `stem_flab`, `stem_fcel`, `stem_flig` and `stem_nretrans`. They are set to 0 when missing from the parameter file.
- **Grass C:N for stem:** the existing `livewdcn` parameter.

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

### Fixes from /code-review (2026-12-18, compiled with DEBUG, not yet run)

1. **Matrix CN with FUN double-counted stem N.** In the matrix branch, `GrassStemLitterfall` adds retranslocated stem N to `free_retransn_to_npool`. The leaf FUN block in `CNOffsetLitterfall` and `CNBackgroundLitterfall` then sets `leafn_to_retransn = paid_retransn_to_npool + free_retransn_to_npool`, so the stem N was counted as leaf N too. **Fix:** both `GrassStemLitterfall` calls now come after the leaf N block, the same order the woody code gets from `CNLivewoodTurnover` running later.
2. **MIMICS left grass stem litter out of the litter lignin:N** (`litr_lig_c_to_n_col` in `SoilBiogeochemCarbonFluxType::Summary`). **Fix:** new optional argument `livestemc_to_litter_patch` (passed from `CNDriverMod` for C, C13 and C14). For grass-stem patches only, stem phenology litterfall is added to both numerator and denominator, with lignin fraction `stem_flig` and litter C:N `livewdcn/(1-stem_nretrans)`. Like leaves and fine roots, only phenology litterfall is counted.

Neither fix affects the NEON site runs: they use `use_matrixcn=.false.` and `CENTURYKoven2013`.

**Tests submitted 2026-12-18 ~17:17, results not yet checked:**
- `tests_1218-171730de`: 8 tests compared with `ctsm5.4.073`, which must all pass bit-for-bit. They are the 5 baseline tests plus f10 MIMICS, 1x1_brazil MIMICS+matrix, and matrix+FUN (`ciso_flexCN_FUN--matrixcnOn`).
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

## Tests

Two testmods exist. They are untracked and not meant for the PR:
- `cime_config/testdefs/testmods_dirs/clm/grassStemParams`: sets `paramfile` to the test file.
- `grassStemAnnual`: grassStemParams plus a monthly PFT-level tape with LIVESTEMC, LIVESTEMN, LEAFC, LEAFN, FROOTC, TLAI, NPP and LITFALLC.

Test roots are under `/glade/derecho/scratch/wwieder/grass_stem_tests/`. The current run is **`tests_1218-093708de`**: the 5 grass-stem tests with both fixes. Its results are **not checked yet**.

| Test root | Contents | Notes |
|---|---|---|
| `tests_1218-075353de` | 5 baseline tests, compared against `ctsm5.4.073` | After the NaN fix: **all PASS** incl. BASELINE. List: `grass_stem_bfb_tests.txt` |
| `tests_1218-075403de` | 5 grass-stem tests, no compare | ERP coldStart Crop (matrix off and on), ERP I1850Clm60Bgc ciso, ERP gnu noFUN_flexCN, SMS_Ly3 grassStemAnnual. After the NaN fix: 4 PASS; SMS_Ly3 FAIL (cpool drain) |

To check: `cat <testroot>/*/TestStatus | grep -v PASS`. Then look at the monthly LIVESTEMC cycle in the SMS_Ly3 `h1` output.

The earlier runs `tests_1218-061053de` (baseline, all PASS) and `tests_1218-065222de` (grass-stem, 3 FAIL from the NaN bug and the LITFALL namelist typo) are from before the fix.

The test list files live in a session scratchpad that may be cleaned. If they're gone, rebuild them from the table above. Submit with:

```
cd ~/grass_stem && ./run_sys_tests -f <list> [-c ctsm5.4.073 --skip-generate | --skip-compare --skip-generate] \
  --testroot-base /glade/derecho/scratch/wwieder/grass_stem_tests --account P93300041
```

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
- `compare_sites.py` only knows `base`/`gstem`. It needs a `gstemfire` series added for three-way plots.

## HIST end-of-record fix (applies to all sites)

`KONZ_base.hist` (job 8587263) ran 2018–2024 but aborted on the very last half-hour step, with `shr_stream_findBounds ERROR: rDateIn >= rDategvd limit true`. HIST forcing streams default to `taxmode=limit`, and interpolating the final step needs a 1 Jan data point after the record ends. The abort lost the 2025-01-01 restart and the December 2024 monthly `h2` sample.

- **Fix:** `<stream>:taxmode = extend` **and** `<stream>:dtlimit = 1.e30` (CDEPS refuses `extend` without it, which made the first retries, jobs 8588024 and 8588365, abort at startup) for every `NEON*` stream in `user_nl_datm_streams` of all 8 HIST cases, checked in `CaseDocs/datm.streams.xml`. `setup_site_cases.sh` now adds it automatically.
- **Rerun:** `KONZ_base.hist` was continued from the 2024-01-01 restart for 12 months as job 8589171 (with `KONZ_gstem.hist`, full 2018–2024, as job 8589172), with `CONTINUE_RUN=TRUE`, `STOP_N=12` and `DRV_RESTART_POINTER=rpointer.cpl.2024-01-01-00000`. A crashed run leaves the pointer stale, so `case.submit` refuses to continue without that setting. Output for 2018–2023 is from the original run.

## Deferred decision: forced annual stem shed

**Finding (SMS_Ly3 in `tests_1218-093708de`, per-patch monthly LIVESTEMC, 2001–2002).** Stem turnover follows leaf turnover exactly. PFT 12 (seasonal-deciduous) sheds its stem fully every year in about 95% of patches. For PFT 13 and 14 (stress-deciduous), only about 52% of patches shed fully. In the rest, mostly tropical or subtropical (median latitude 15–30°), the grass never goes dormant: after one leaf lifespan it switches to continuous background litterfall (`bglfr`, with the `lgsf` ramp in `CNStressDecidPhenology`), and the stem never reaches zero. In 2002, 47 C3 and 38 C4 patches kept at least half of their peak stem C all year.

**Context.** The standing pool persists, but the carbon in it is young. With `leaf_long` = 0.31 yr (C3) and 0.14 yr (C4), only about 4% of C3 stem C and essentially no C4 stem C survives past a year. A forced shed would mainly change the shape of the annual cycle and add a once-a-year litter pulse in aseasonal grasslands. The NEON sites (KONZ, CPER, NOGP, BARR) all senesce fully each year, so they don't exercise this case.

**Decision (2026-12-18):** a forced annual shed is wanted, but its implementation is deferred until the default-plan results (the four NEON sites, and global runs if possible) have been looked at.

**Options considered:**
1. **Annual shed driven by `days_active` (recommended).** `days_active` counts days since last dormancy, is on the restart file (`CNVegStateType`), and grows without limit in never-dormant patches. Each time it crosses a multiple of 365, shed the stem over an `ndays_off`-long (15-day) window. The rate is chosen so the pool empties by the window's end, and the last step drops the remainder. This would go in the background-litterfall branch of `CNBackgroundLitterfall`, which already calls `GrassStemLitterfall`, so the 25% N retranslocation, the litter chemistry, and the matrix and isotope paths come for free. No new state, and BFB with default params. Downside: in aseasonal grasslands the shed date is wherever the 365-day clock lands.
2. **Dedicated "days since last stem shed" counter.** Reset whenever the stem fully empties (normal offset or forced shed), with a forced shed at 365 days. It doesn't depend on `days_active` semantics, but needs a new restart variable (plus initial-condition handling) and probably a history field. Same behavior as 1 in practice.
3. **Climate-timed shed.** Shed at a hemisphere-specific date or at the start of the driest or coldest period, from a running mean of soil moisture or temperature. More realistic timing, but more code and parameters, and it still needs option 1 or 2 as a backstop for aseasonal sites. A later refinement.
4. **Faster stem turnover only** (a separate stem longevity). Rejected: the pool still never reaches zero, and it breaks the "stem turnover matches leaf turnover" decision.

**Testing for whichever option is chosen:** the BFB baseline list and the 5 grass-stem tests. SMS_Ly3 should show every PFT 13/14 patch reaching about zero stem once a year. Check, rather than assume, that the NEON-site results barely change.

## Open items / next steps

1. **Tests:** `tests_1218-093708de` (grass-stem tests with both fixes) all PASS, including SMS_Ly3. Still to do: optionally rerun the baseline list to confirm the cpool fix is BFB.
2. **Watch the KONZ, CPER, NOGP and BARR chains.** Each AD ends with a `<SITE>_X.ad.clm2.r.0218-01-01-00000.nc` restart file, and postAD then starts automatically.
3. **Analyze the results**, comparing base and gstem HIST at each site. Each NEON surface dataset is 100% one grass PFT: KONZ and CPER are C4 (PFT 14), NOGP is C3 (PFT 13), BARR is C3 arctic (PFT 12). Use `/glade/work/wwieder/grass_stem_analysis/compare_sites.py {ad|postad} [SITE ...]` for the annual comparisons. It writes per-site plots plus `allsites_<stage>_summary.png`. Check:
   - LIVESTEMC annual cycle per PFT: it should go to about 0 after senescence each year.
   - LEAFC/TLAI change, since stem growth takes carbon from leaves.
   - NPP, LITFALLC, litter and soil C, TOTECOSYSC.
   - Fluxes against NEON tower data.
4. **Look at the NEON results, then consider new runs on `audit-all_grass-stem`.**
   - **Review first:** the HIST results at KONZ, CPER, NOGP and BARR (base vs gstem, plus gstemfire at KONZ and CPER), including fluxes against the NEON tower data. Use these to decide whether further runs are worth it.
   - **The branch:** `audit-all_grass-stem` (worktree `~/audit-all_grass-stem`) has the three grass-stem commits from this branch on top of `audit-all-fixes`, which bundles the audit bug fixes, 165 commits beyond ctsm5.4.073.
   - **Why rerun:** all current NEON runs are built from `~/grass_stem` (ctsm5.4.073 plus grass stem only), so they don't include the audit fixes. New base and gstem chains on `audit-all_grass-stem` would show the grass-stem effect with those fixes in place.
   - **What new runs need:**
     - new case directories, so the current results are kept for comparison;
     - new builds, since the source tree is different;
     - `SRC` in `setup_site_cases.sh` (currently `/glade/u/home/$USER/grass_stem`) pointed at the new worktree;
     - the same forcing choices: NOGP with PRISM 2018–2021, BARR with 2020–2024;
     - the HIST `taxmode`/`dtlimit` settings, which the script already adds.
   - **Keep the branches in sync:** `audit-all_grass-stem` has its own copy of this file. Any further grass-stem code changes made here need to be carried over to that branch too.
5. **Decide on the forced annual stem shed** once the default-plan results are in; see "Deferred decision" above.
6. **Setup scripts share executables** between base and gstem via `--keepexe`. That is correct now that all code has both fixes, but any later code change means rebuilding before rerunning. Use `setup_site_cases.sh` (CPER directory) for new sites.
7. **Before a PR:**
   - Add the new parameters to the official parameter file with values that keep current behavior.
   - Consider a grass-stem test in `aux_clm`.
   - Remove the testmods that point at `/glade/work`.
   - Commit.
8. **Known gaps, not changed:**
   - Patch-shrink, gross unrepresented land-use change and wood harvest treat grass live stem through existing paths: conversion flux, atmosphere, trees only.
   - `gresp_storage_to_xfer` is done only for woody PFTs. This is a pre-existing quirk.
   - CLM45default and Li2014 fire changes are compile-checked only.
   - Fire: Li2016, Li2021 and Li2024 (the CLM6 default, `li2024crujra`) don't override `CNFireFluxes`; they inherit the grass-stem handling in `CNFireBaseMod`. Li2014 has its own patched copy. Li2024 fuel load (`totvegc - rootc + litter`) includes grass stem automatically.
   - **Grass stem fire parameters:** grass `cc_lstem`/`fm_lstem` were unused before. In the original test file PFT 14 has 0.8/0.8 against leaf 0.6/0.2. Decision (2026-12-18): use the leaf values for PFT 14, being tested in the gstemfire runs (see that section). Carry this into the official parameter file if adopted.
