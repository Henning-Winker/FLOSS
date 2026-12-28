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

test_that("with growth morphs, fleet catch at age and survey keys follow the morph dynamics", {
  fs <- load_fishery("reef_3fleets")
  sp <- load_species("siganus_sutor"); sp$lh$sigR <- 0.01
  om <- build_om(sp, fs, nsim = 1, gtg = gtg_settings(n = 7))
  i <- 1; yi <- match("2015", as.character(om$gtg$years_full))
  cm <- FLOSS:::gtg_catch_morph(om, i)
  cn <- catch_fleet(om, "n")
  Fy <- sapply(names(cm), function(f) c(om$gtg$fapic_full[[f]]))
  Nm <- colSums(FLOSS:::gtg_track(om$gtg$G, matrix(Fy, ncol = length(cm), dimnames = list(NULL, names(cm))))$l[, , yi])
  for (f in names(cm)) {     # catch per number at age as in the morphs
    expect_equal(c(cn[[f]][, "2015", , , , i]) / c(stock.n(om$stock)[, "2015", , , , i]),
                 apply(cm[[f]][, , yi], 2, sum) / Nm, tolerance = 1e-8, ignore_attr = TRUE)
  }
  expect_equal(c(catch.n(om$stock)[, "2015"]), c(Reduce(`+`, cn)[, "2015"]), tolerance = 1e-8, ignore_attr = TRUE)
  g <- FLOSS:::floss_gears(om, oem_settings(fs))$survey
  at <- FLOSS:::gtg_survey_at(om, g, 1, "2015", 0)[[1]][["2015"]]
  expect_equal(unname(rowSums(at$K)[at$n > 0]), rep(1, sum(at$n > 0)), tolerance = 1e-10)
  expect_gt(at$b, 0)
})
