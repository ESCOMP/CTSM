# Grass aboveground stem allocation — implementation plan

Branch `grass_stem`, base ctsm5.4.073 (05034f489).

## Design decisions (agreed 2026-12-18)

| Item | Decision |
|---|---|
| Pools | Live stem only (`livestemc/n` + storage + xfer). No deadstem, no coarse root. |
| Lifetime | Stem turnover matches leaf turnover exactly: offset litterfall + background litterfall (bglfr). No extra hard cap. Storage pools carry over as for leaves. |
| N at senescence | 25% of stem N retranslocated (`livestemn_to_retransn`), 75% to litter |
| PFTs | 12 (C3 arctic), 13 (C3 non-arctic), 14 (C4) |
| htop / tsai | Unchanged |
| Stem litter chemistry | 0% labile, 75% cellulose, 25% lignin, all 3 PFTs |
| stem:leaf (`stem_leaf`) | 0.05, 0.3, 0.6 for PFT 12, 13, 14 (fixed). To be replaced by an LAI-dependent ratio; see "Dynamic grass stem:leaf ratio" below. |
| Stem C:N (`livewdcn`) | 70 for PFT 12–14 (test param file only) |
| Default behavior | PR must be bit-for-bit with the default param file; new values live only in a test param file until we decide to move forward |

Grass phenology (ctsm60_params.c260518): PFT 12 season_decid; PFT 13, 14 stress_decid;
leaf_long 0.32 / 0.31 / 0.14 yr.

## Switch

`pftcon%grass_stem(ivt)` (logical array) = PFT in nc3_arctic_grass..nc3irrig (grasses 12–14 and generic crops 15–16, since 2026-12-19) `.and. woody==0 .and. stem_leaf>0`.
Existing param files have stem_leaf=0 for grasses → bit-for-bit with old params.
New pft params read with optional read (default 0 / off) so old param files still work:
- `stem_nretrans` (pft) — fraction stem N retranslocated at senescence (0.25 for 12–14)
- `stem_flab`, `stem_fcel`, `stem_flig` (pft) — grass stem litter fractions (0, 0.75, 0.25)
- Startup check: grass_stem ⇒ livewdcn>0, stem_f* sum to 1, 0<=stem_nretrans<1.

## Steps

1. **pftconMod**: new params + `has_grass_stem` + consistency checks.
2. **Allocation** (NutrientCompetitionFlexibleCNMod, NutrientCompetitionCLM45defaultMod,
   CNAllocationMod::calc_allometry): grass branch with f2=0, f4=1:
   `c_allometry=(1+g1a)(1+f1+f3)`, `n_allometry=1/cnl+f1/cnfr+f3/cnlw`;
   set `cpool_to_livestemc(_storage)`, `npool_to_livestemn(_storage)`, matrix_alloc.
3. **Storage/xfer phenology**: extend woody gates to grass livestem in CNOnsetGrowth,
   CNSeasonDecid/CNStressDecid storage→xfer, CNCStateUpdate1, CNNStateUpdate1.
4. **Senescence**:
   - Offset (CNOffsetLitterfall, non-crop branch): livestem drops on the leaf offset
     schedule (offset_counter ramp) → 100% of displayed stem gone by end of offset.
   - Background litterfall (CNBackgroundLitterfall): livestem at bglfr, same as leaf.
   - Do NOT add grass to CNLivewoodTurnover (no livestem→deadstem).
   - N: livestemn_to_retransn = fr_stem_retrans × stem N leaving; rest to litter.
5. **Litter routing** (CNLitterToColumn): grass livestem litter uses sf_* instead of lf_f
   (crops unchanged).
6. **Mortality/fire/LUC**: for grass patches, route m_livestemc_to_litter (gap),
   m_livestemc_to_litter_fire to litter pools (sf_* fractions, leaf_prof) not CWD;
   zero livestem→deadstem fire flux for grasses (send to litter instead).
   Check dynConsBiogeochem / dyn harvest livestem → CWD paths too.
7. **Respiration**: livestem MR (CNMRespMod) and GR (CNGRespMod) for grass.
8. **Matrix CN** (CNVegMatrixMod + all matrix_update_* calls in the above): grass
   livestem alloc, phenology-to-litter, retrans, fire/gap-to-litter transfers.
9. **History/diagnostics**: existing LIVESTEMC/N fields suffice; confirm
   livestemn_to_retransn history field activated as needed.
10. **Params**: default param file unchanged. Test param file (in /glade/work/$USER, not inputdata) =
    ctsm60_params.c260518 + grass stem_leaf 0.05/0.3/0.6, livewdcn 70, stem_nretrans 0.25, stem_f* 0/0.75/0.25.
    Built: /glade/work/wwieder/grass_stem_params/ctsm60_params_grass_stem.c261218.nc

## Testing (submit only after approval)

- Old param file: aux_clm subset vs ctsm5.4.073 baseline → must be BFB.
- New param file (usermod): ERS/SMS Clm60Bgc, matrixcn on, FUN on/off,
  decomposition spinup test, fire on; check C/N balance.
- Science: single-point grassland (NEON KONZ C4, CPER C3/C4, arctic site for PFT 12):
  stem:leaf, aboveground biomass, litter inputs, livestemc never > 1 yr old.

## Dynamic grass stem:leaf ratio as a function of LAI (implemented 2026-12-19, not yet tested)

Implemented as described below, with instantaneous TLAI, a maximum `stem_leaf` of 1.0 for all PFTs, and the generic crops (PFTs 15 c3_crop and 16 c3_irrigated) included. They are stress-deciduous non-woody PFTs with `fcur` = 0 like the grasses, and are not prognostic crops, so they take the same allocation, phenology, fire and land-use paths. The shared function is `pftcon%GrassStemLeaf(ivt, tlai)`.

Test parameter files (PFTs 12–16: `stem_leaf` 1.0, `stem_leaf_lai_low` 0.5, `stem_leaf_lai_high` 2.5, `livewdcn` 70, `stem_flab`/`stem_fcel`/`stem_flig` 0/0.75/0.25, `stem_nretrans` 0.25), made with `/glade/work/wwieder/grass_stem_params/make_grass_stem_dyn_params.py`:
- `/glade/work/wwieder/grass_stem_params/ctsm60_params_grass_stem_dyn.c261219.nc`, used by the `grassStemParams` testmod.
- `/glade/work/wwieder/clm6_bug_fixes/paramfiles/clm6bugRecal0012_grass_stem_dyn.nc`, for global runs alongside cal0012.

**Why.** With a fixed `stem_leaf` (0.05 / 0.3 / 0.6), the global f19 AD test lost about 19 grass cells that survive in the cal0012 HIST run (see LMWG_dev #198). Almost all were sparse, semi-arid C3 grass. Sparse grass should put little or nothing into stem, while dense grass can afford a stem.

**Rule.** For grass-stem PFTs, the stem:leaf allocation ratio `f3` depends on the patch's total LAI (`tlai`):

| TLAI | f3 |
|---|---|
| ≤ `stem_leaf_lai_low` (0.5) | 0 |
| between the two thresholds | rises linearly |
| ≥ `stem_leaf_lai_high` (2.5) | `stem_leaf` (1.0) |

That is, `f3 = stem_leaf * min(1, max(0, (tlai - lai_low) / (lai_high - lai_low)))`.

**Parameters.**
- **`stem_leaf`** keeps its name but, for grasses, becomes the maximum ratio. It is 1.0 for PFTs 12–14 in the test file. It is still the on/off switch: `grass_stem` = grass `.and.` `stem_leaf > 0`.
- **Two new optional per-PFT parameters:** `stem_leaf_lai_low` and `stem_leaf_lai_high` (m²/m²).
  - They are set to 0 when missing.
  - When both are 0, the grass keeps the fixed `stem_leaf`, so the existing test parameter files still give today's results.
- **Startup check:** for a grass-stem PFT that uses them, `0 ≤ lai_low < lai_high`.
- **Default parameter file:** unchanged (grass `stem_leaf` = 0), so default runs stay bit-for-bit.

**Which LAI.** `canopystate_inst%tlai_patch`, the one-sided LAI not buried by snow, per unit patch area. It is updated in `CNVegStructUpdate` at the end of each step, so allocation sees the previous step's value. That value is the same in every allocation call within a step. It is 0 at cold start and read from the restart file.

**Timing.** Grasses have `fcur` = 0, so all new growth goes to storage and is displayed at the next onset. The ratio set during one growing season therefore shapes next season's stem and leaf, weighted toward the time of peak growth. Because stem allocation rises with LAI and takes carbon from leaves, it partly limits itself: a grass that never gets past `lai_low` puts nothing into stem.

**Code changes.**
1. **pftconMod:** read `stem_leaf_lai_low` and `stem_leaf_lai_high` as optional parameters (default 0), add the startup check, and add one shared function that returns the grass `f3` from (ivt, tlai). Every routine below must call the same function, so the C and N allometry and the actual allocation always use the same `f3`.
2. **CNAllocationMod::calc_allometry:**
   - Add `canopystate_inst` to its argument list and pass it from the one call in `CNDriverMod`.
   - In the `f3` block, use the function for grass-stem PFTs. The `stem_leaf == -1` dynamic rule for trees stays as it is.
   - This sets `c_allometry` and `n_allometry`, and so the plant N demand.
3. **NutrientCompetitionFlexibleCNMod::calc_plant_cn_alloc:** `canopystate_inst` is already an argument. Use the function where `f3` is set (about line 401). The same `f3` is passed on to `calc_npool_to_components_flexiblecn`.
4. **NutrientCompetitionCLM45defaultMod:** the same change where `f3` is set (about line 269). `canopystate_inst` is already passed in.
5. **No other changes needed:**
   - Phenology, state updates, respiration, fire and litter all work from the stem fluxes and pools, not from `stem_leaf`.
   - `CNVegetationFacade::get_croot_carbon_patch` uses `stem_leaf` only in satellite-phenology mode, multiplied by `croot_stem`, which is 0 for grasses.
6. **Diagnostics:** no new history field is needed. The realized ratio is (`CPOOL_TO_LIVESTEMC` + `CPOOL_TO_LIVESTEMC_STORAGE`) / (`CPOOL_TO_LEAFC` + `CPOOL_TO_LEAFC_STORAGE`).

**Expected behavior, rough, from the default-plan runs.**

| Where | Peak TLAI | Stem:leaf at peak |
|---|---|---|
| BARR | about 0.5 | about 0 |
| CPER | about 1.2–1.4 | about 0.35–0.45 |
| NOGP | about 1.3–1.6 | about 0.4–0.55 |
| KONZ | 2.5 or more | 1.0 |
| Global grass cells with max LAI < 0.5 | — | 0, so they should behave like the control |

KONZ and other dense grasslands get a higher ratio than the current 0.6, so expect a larger leaf and GPP reduction there.

**Testing.**
- The bit-for-bit baseline list against ctsm5.4.073.
- The grass-stem tests with a new test parameter file: `stem_leaf` 1.0 and LAI thresholds 0.5 / 2.5 for PFTs 12–14, otherwise as now.
- Rerun the NEON gstem chains and a global 30-yr AD case, then compare max LAI, GPP, TOTVEGC and newly dead cells against 189 and 198.

## Status (2026-12-18)

Code steps 1–8 implemented (uncommitted, not yet compiled). Implementation notes:
- Senescence via `GrassStemLitterfall(p, rate)` in CNPhenologyMod: offset rate = leafc_to_litter/leafc,
  all remaining stem on last offset step; background rate = bglfr. Stem N leaves at actual stem C:N.
- Matrix + FUN: retranslocated stem N added to free_retransn_to_npool as for woody (CNLivewoodTurnover).
- Fire: per-patch fm_ls_lit / fm_ls_dead (grass: fm_lstem / 0). Gap, fire, isotope routing: grass stem → litter (stem_f, leaf_prof).
- Not changed: patch-shrink (livestem → conv flux, same as other live pools), gross unrep (→ atm), wood harvest (trees only),
  CNDV, biomass heat storage stem_biomass.
- Pre-existing quirk noted: gresp_storage_to_xfer only for woody, so grass gresp_xfer is drawn down without refill (affects leaves today too).
