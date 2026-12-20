test_that("growth morphs: FLStock matches morph dynamics and SPR is length-based", {
  fy <- load_fishery("reef_3fleets")
  sp <- load_species("siganus_sutor"); sp$lh$sigR <- 0.01
  om <- build_om(sp, fy, nsim = 1, gtg = gtg_settings(n = 9))
  expect_s4_class(om$stock, "FLStockR")
  expect_true(all(is.finite(c(om$gtg$spr))))
  expect_true(all(c(om$gtg$spr) > 0 & c(om$gtg$spr) <= 1))
  # catch shares by fleet use fleet-specific catch weights
  cw <- catch_fleet(om, "wt")
  expect_equal(names(cw), fy$fleets)
  # morph SPR at F = 0 is 1
  G <- om$gtg$G
  expect_equal(FLOSS:::gtg_spr(G, setNames(rep(0, 3), fy$fleets)), 1)
  # standard OM unchanged when gtg = NULL
  om0 <- build_om(sp, fy, nsim = 1)
  expect_null(om0$gtg)
})

test_that("gtg_settings partitions the CV of Linf exactly", {
  s <- gtg_settings(n = 15, cv = 0.1)
  expect_equal(s$cv_res, 0.1 / sqrt(15))
  expect_equal(s$cv_between^2 + s$cv_res^2, 0.1^2)
  expect_error(gtg_settings(cv = 0.1, cv_res = 0.2))
  sp <- load_species("siganus_sutor")
  G <- FLOSS:::gtg_setup(sp, "traps", s)
  # weighted SD of the morph Linf grid equals the between-morph CV (the grid is rescaled for truncation)
  m <- sum(G$recP * G$linf_g)
  expect_equal(sqrt(sum(G$recP * (G$linf_g - m)^2)) / sp$lh$linf, s$cv_between)
})

test_that("true catch-at-length matches the morph keys and catch at age", {
  fy <- load_fishery("reef_3fleets")
  sp <- load_species("siganus_sutor"); sp$lh$sigR <- 0.01
  om <- build_om(sp, fy, nsim = 2, gtg = gtg_settings(n = 9))
  lq <- gtg_lfq(om, seasons = 4, iters = 2)
  expect_equal(names(lq), fy$fleets)
  expect_equal(dim(lq[[1]])[c(4, 6)], c(4L, 1L))
  # all of each fleet's catch numbers within the length range are allocated to lengths
  cn <- catch_fleet(om, "n")
  y <- dimnames(om$stock)$year[10]
  for (f in fy$fleets)
    expect_equal(sum(lq[[f]][, y]), sum(cn[[f]][, y, , , , 2]), tolerance = 0.02)
})

test_that("gtg_brp reproduces the OM's morph reference points and responds to steepness", {
  fy <- load_fishery("reef_3fleets")
  sp <- load_species("lutjanus_bohar"); sp$lh$sigR <- 0.01
  om <- build_om(sp, fy, nsim = 1, gtg = gtg_settings(n = 9))
  r <- gtg_brp(om)
  expect_equal(c(r["Fmsy"]), om$gtg$refpts[["Fmsy"]], tolerance = 1e-6)
  expect_equal(c(r["Bmsy"]), om$gtg$refpts[["Bmsy"]], tolerance = 1e-6)
  # same SRR expressed as h and R0
  r2 <- gtg_brp(om, h = c(r["h"]), R0 = c(r["R0"]))
  expect_equal(c(r2["Bmsy"]), c(r["Bmsy"]), tolerance = 1e-4)
  # species spec: higher steepness -> higher Fmsy, lower Bmsy/B0; B scales with R0
  lo <- gtg_brp(sp, h = 0.6); hi <- gtg_brp(sp, h = 0.9)
  expect_gt(c(hi["Fmsy"]), c(lo["Fmsy"]))
  expect_lt(c(hi["BmsyB0"]), c(lo["BmsyB0"]))
  expect_equal(c(gtg_brp(sp, h = 0.6, R0 = 1000)["Bmsy"]), 1000 * c(lo["Bmsy"]), tolerance = 1e-6)
})

test_that("selectivity treatments work with growth morphs", {
  fy <- load_fishery("reef_3fleets")
  sp <- load_species("siganus_sutor"); sp$lh$sigR <- 0.01
  yrs <- fishery_years(fy); from <- yrs[length(yrs)] - 10
  new <- selectivity("logistic", L50 = 0.7 * sp$lh$linf, L95 = 0.8 * sp$lh$linf)
  tr <- treatment(selectivity = list(fleet = "traps", from = from, sel = new))
  g <- gtg_settings(n = 9)
  om0 <- build_om(sp, fy, nsim = 1, gtg = g)
  om1 <- build_om(sp, fy, nsim = 1, gtg = g, treatment = tr)
  G <- om1$gtg$G
  # period of each year and the selectivity used in it
  expect_equal(G$regime$traps, ifelse(yrs >= from, 2L, 1L))
  expect_equal(G$regime$gillnet, rep(1L, length(yrs)))
  yl <- length(yrs)
  expect_equal(FLOSS:::gtg_year(G, yl)$sel_fun$traps(50), FLOSS:::sel_len_spec(new, 50, 1.5 * max(G$linf_g)))
  expect_identical(FLOSS:::gtg_year(G, 1)$sel$traps, om0$gtg$G$sel$traps)
  # same history before the change, different after
  y_before <- ac(from - 2); y_after <- ac(yrs[yl])
  expect_equal(c(om1$f_fleet$traps[, y_before]), c(om0$f_fleet$traps[, y_before]), tolerance = 1e-8)
  sa0 <- c(om0$f_fleet$traps[, y_after]) / max(c(om0$f_fleet$traps[, y_after]))
  sa1 <- c(om1$f_fleet$traps[, y_after]) / max(c(om1$f_fleet$traps[, y_after]))
  expect_gt(max(abs(sa1 - sa0)), 0.2)
  # traps now catch larger fish: mean length in the true traps catch rises after the change
  lq0 <- gtg_lfq(om0, fleets = "traps", seasons = 1, years = c(y_before, y_after))$traps
  lq1 <- gtg_lfq(om1, fleets = "traps", seasons = 1, years = c(y_before, y_after))$traps
  ml <- function(q, y) { L <- an(dimnames(q)$len); sum(L * c(q[, y])) / sum(c(q[, y])) }
  expect_equal(ml(lq1, y_before), ml(lq0, y_before), tolerance = 1e-6)
  expect_gt(ml(lq1, y_after), ml(lq0, y_after) + 2)
  # reference points use the last year's selectivity; morph refpts reproduced by gtg_brp()
  expect_equal(c(gtg_brp(om1)["Fmsy"]), om1$gtg$refpts[["Fmsy"]], tolerance = 1e-6)
  expect_false(isTRUE(all.equal(om1$gtg$refpts[["Fmsy"]], om0$gtg$refpts[["Fmsy"]])))
})

test_that("one growth morph is the standard operating model", {
  fy <- load_fishery("reef_3fleets")
  sp <- load_species("siganus_sutor"); sp$lh$sigR <- 0.01
  om1 <- build_om(sp, fy, nsim = 1, gtg = list(n = 1))
  om0 <- build_om(sp, fy, nsim = 1)
  expect_null(om1$gtg)
  expect_equal(c(ssb(om1$stock)), c(ssb(om0$stock)))
})

test_that("morph equilibrium curves peak at the morph Fmsy", {
  fy <- load_fishery("reef_3fleets")
  sp <- load_species("lutjanus_bohar"); sp$lh$sigR <- 0.01
  om <- build_om(sp, fy, nsim = 1, gtg = gtg_settings(n = 9))
  d <- gtg_eq_curves(om, n = 201)
  expect_equal(d$F[which.max(d$yield)], om$gtg$refpts[["Fmsy"]], tolerance = 0.03)
  expect_equal(max(d$yield), om$gtg$refpts[["MSY"]], tolerance = 1e-3)
  expect_equal(d$ssb[1], om$gtg$refpts[["B0"]], tolerance = 1e-6)
})

test_that("morph reference points are found for a low-steepness stock", {
  fy <- load_fishery("reef_3fleets")
  sp <- load_species("carcharhinus_melanopterus"); sp$lh$sigR <- 0.01
  om <- build_om(sp, fy, nsim = 1, gtg = gtg_settings(n = 9))
  rp <- om$gtg$refpts
  expect_gt(rp[["Bmsy"]], 0.2 * rp[["B0"]])
  expect_gt(rp[["MSY"]], 0)
  expect_equal(rp[["Fmsy"]], c(om$gtg$refpts_flbrp["Fmsy"]), tolerance = 0.3)
})
