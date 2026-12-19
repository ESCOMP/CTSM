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
| stem:leaf (`stem_leaf`) | 0.05, 0.3, 0.6 for PFT 12, 13, 14 |
| Stem C:N (`livewdcn`) | 70 for PFT 12–14 (test param file only) |
| Default behavior | PR must be bit-for-bit with the default param file; new values live only in a test param file until we decide to move forward |

Grass phenology (ctsm60_params.c260518): PFT 12 season_decid; PFT 13, 14 stress_decid;
leaf_long 0.32 / 0.31 / 0.14 yr.

## Switch

`pftcon%grass_stem(ivt)` (logical array) = PFT in nc3_arctic_grass..nc4_grass `.and. woody==0 .and. stem_leaf>0`.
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

## Status (2026-12-18)

Code steps 1–8 implemented (uncommitted, not yet compiled). Implementation notes:
- Senescence via `GrassStemLitterfall(p, rate)` in CNPhenologyMod: offset rate = leafc_to_litter/leafc,
  all remaining stem on last offset step; background rate = bglfr. Stem N leaves at actual stem C:N.
- Matrix + FUN: retranslocated stem N added to free_retransn_to_npool as for woody (CNLivewoodTurnover).
- Fire: per-patch fm_ls_lit / fm_ls_dead (grass: fm_lstem / 0). Gap, fire, isotope routing: grass stem → litter (stem_f, leaf_prof).
- Not changed: patch-shrink (livestem → conv flux, same as other live pools), gross unrep (→ atm), wood harvest (trees only),
  CNDV, biomass heat storage stem_biomass.
- Pre-existing quirk noted: gresp_storage_to_xfer only for woody, so grass gresp_xfer is drawn down without refill (affects leaves today too).
