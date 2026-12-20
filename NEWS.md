# FLOSS (development): growth morphs in the app, selectivity treatments with morphs

* Selectivity treatments now work with growth morphs: `build_om(gtg = , treatment = )` gives the morphs each
  fleet's selectivity at length by period (old curve before the treatment year, new curve from it), in the morph
  dynamics, catch at length, length samples, SPR by year and the morph reference points (last year's selectivity).
  The previous error ("selectivity treatments are not yet supported with growth morphs") is gone.
* `build_om(refpts = c("age", "gtg"))`: with morphs, `om$stock@refpts` (used for status) is now from FLBRP on the
  realised exploitation pattern by default, as without morphs (`"gtg"` gives the morph equilibrium values, the
  previous behaviour). Both sets stay in `om$gtg$refpts_flbrp` and `om$gtg$refpts`; for the reef species they
  differ by less than 10%. `gtg = list(n = 1)` means no morphs (the standard OM).
* `gtg_eq_curves()`: equilibrium SSB, recruitment and yield of the morph stock along the realised fleet pattern.
  `plot_eq(gtg = TRUE)` draws them (dashed, with the morph MSY as diamonds) over the FLBRP curves.
* Morph reference points: MSY is found on a grid before refining, so low-steepness stocks (blacktip reef shark) no
  longer return Bmsy = 0.
* Shiny app: Growth morphs (1 = none, default 15) and CV of Linf in Step 3 Settings, used for the operating model
  and for treatments; Equilibrium tab option to show the growth-morph equilibrium; morph settings in the exported
  settings file.

# FLOSS (development): FLicc inputs

* `flicc_inputs()`, `write_flicc()` and `export_data(format = "flicc")`: FLicc-ready inputs per species. Length
  frequencies are annual (seasons summed) with gear and len in cm. Aged fish come by class, the life history has
  FLicc names with `a` in kg and `L50`/`L95` from the OM ogive, and catch is by gear. This fixes the FLOSS to
  FLicc conversion issues (len_mm, source, seasons, pooled species, survey, units).
* `bio_alk()`: age-length samples as `FLPars` by year of `FLPar` age x len (unit = sex when sexed), the FLRef/FLCore
  format read by `FLicc::alk_flicc()`.
* `alk_sample_sex()`: age-length samples by sex from `om_sex()`, a list `F`, `M` of `FLPars`.
* Article "From FLOSS to FLicc": CSV and FLR routes, age-length keys, raising options, sexed data and LBSPR inputs.

# FLOSS 0.6.1

* `amat_from_lm()`: age at 50% maturity from the length at maturity, inverting the growth curve. `species()` computes
  `tm` from `lm` when `tm` is missing or `NA`, so that the operating model (maturity at age) matures fish at `lm`.
* Shiny app: the age at 50% maturity is computed from the length at maturity, Linf, k and t0 and updates live
  (read-only), so maturity at age and at length always agree.
* Reef species (FishLife life histories; FishLife gives no t0):
  - t0 = -0.1 for the three teleosts (was -1, which put age-0 fish at 15-24 cm mid-year, at the peak of the trap
    selectivity, so age 0 was nearly fully selected). Blacktip reef shark keeps t0 = -1 (born large).
  - Age at maturity from FishLife's Lm for all species (FishLife's Lm and tm disagree): rabbitfish 1.56 (was 2.22),
    emperor 3.85 (4.85), snapper 3.01 (3.07), shark 5.83 (8.46).
  - Rabbitfish relq retuned (traps 0.58, gillnet 0.18, linefish 0.02; was 1.39, 0.42, 0.05) so that it stays just
    above Fmsy (F/Fmsy about 1.2 in 2025) as before; emperor and snapper trajectories are nearly unchanged.
  - Reproduce 0.6.0 OMs with the species files of FLOSS 0.6.0.
* `fishery(Escale)`: overall effort multiplier (default 1), applied to every fleet and year; `reef_3fleets` and
  `reef_fishery()` use 1.1, so all reef species are fished about 10% harder (2025 F/Fmsy: rabbitfish 1.29, emperor
  1.24, snapper 0.84). App: "Overall effort level" next to the effort scale between iterations.
* Sex-structured OM with growth morphs: `om_sex(..., gtg = gtg_sex(stk, gtg_settings()))` tracks growth-type groups
  separately for females and males (own Linf, k, maturity), with Beverton-Holt recruitment from female SSB split
  50:50. Catch numbers come from the morph catch, so a projection at constant Fmsy returns Bmsy and MSY exactly.
  `refpts_sex_gtg()` gives morph-equilibrium Fmsy, Bmsy, MSY, B0, R0, Fcrash and Fspr30/40; `eq_sex_gtg()` the
  two-sex per-recruit and equilibrium values; `sr_sex(gtg = )` sets B0 from the morph SBPR0. `truth_sex()` (SPR) and
  `lfd_sex()` (fleet catch and survey length samples by sex) use the morphs when present.

# FLOSS 0.6.0

* Growth morphs (growth-type groups) in the operating model: `build_om(gtg = gtg_settings())` tracks morphs that
  differ in Linf through each cohort's fleet F history (length-selective mortality, Rosa Lee effect); the FLStock
  stays standard. Length and age samples come from the morphs in each fleet's catch. `gtg_settings(n, cv)` takes the
  total CV of Linf (within-morph CV = cv / sqrt(n), after M. Taylor's FLR platoon code). `gtg_lfq()` gives the true
  catch at length; `gtg_brp()` the morph-equilibrium reference points from steepness and R0. Plots:
  `plot_gtg_linf()` (design M. Taylor), `plot_gtg_growth()`, `plot_gtg_selectivity()`, `plot_gtg_lenage()`,
  `plot_gtg_lfq()`, `plot_gtg_spr()`. Guide: `floss_guide("growth-morphs")`.
* `fishery(Escale_cv, management)`: a lognormal effort scale per iteration (common to all fleets and species) and
  management changes (effort steps by fleet and year).
* New defaults (reproduce earlier OMs with FLOSS 0.5.8):
  - `reef_3fleets`: `Escale_cv = 0.25`; management change cutting gillnet and linefish effort to 50% and 55% in two
    steps (1998, 2002).
  - Rabbitfish relq traps 1.39, gillnet 0.42. Emperor relq gillnet 1.2; traps peak at 22 cm (sd_left 6, sd_right 15);
    linefish L50 38, L95 48 cm. Snapper relq gillnet 0.7, linefish 0.9; traps peak at 22 cm (sd_left 6).
    Recruitment variability (sigmaR) unchanged.
* `as_flr()` passes maturity L50 = L(tm) and L95 = L(tm + 1) as used by the OM.
* Guides render equations as MathML (no MathJax needed).

