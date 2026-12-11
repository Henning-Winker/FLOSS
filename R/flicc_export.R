# Data in the formats FLicc reads: length frequencies by gear (cm, annual), age-length samples (FLPars by year,
# FLRef/FLCore convention), life-history parameters (FLicc names, weight in kg) and catch by gear.

#' Age-length samples as FLPars (FLRef format)
#'
#' Counts of aged fish by age and length class from the biological samples, one `FLPar` (age x len, with
#' `unit` = sex when the samples are sexed) per year, collected in an `FLPars` named by year: the format of
#' FLRef's `alk.sample()`, read by FLicc's `alk_flicc()`. Lengths are lower limits of the classes (cm), on the
#' grid of the length samples.
#'
#' @param data a `floss_data`, or a per-fish table in the `bio.csv` format (e.g. from [bio_sex()], with `sex`).
#' @param species one species.
#' @param iter one iteration.
#' @param source gear(s) (fleets or `"survey"`); default all, pooled.
#' @param bin class width (cm); default that of the length samples (1 cm for a table).
#' @return `FLPars` named by year (empty years dropped).
#' @export
bio_alk <- function(data, species = NULL, iter = 1, source = NULL, bin = NULL) {
  if (is.data.frame(data)) {                      # a per-fish table (bio.csv format, e.g. bio_sex())
    if (is.null(bin)) bin <- 1
    data <- list(bio = data, lfd = NULL)
  }
  species <- species %||% unique(data$bio$species)[1]
  b <- data$bio
  b <- b[b$species == species & b$iter == iter & !is.na(b$age), ]
  if (!is.null(source)) b <- b[b$source %in% source, ]
  if (!nrow(b)) stop("no aged fish for ", species, " (iteration ", iter, ")")
  bw <- bin %||% (lfd_bin_mm(data, species) / 10)
  L <- floor(b$len_mm / 10 / bw) * bw
  lens <- seq(min(L), max(L), by = bw)
  ages <- seq(min(b$age), max(b$age))
  sx <- if ("sex" %in% names(b)) as.character(b$sex) else rep("unique", nrow(b))
  us <- intersect(c("F", "M", "U", "unique"), unique(sx))
  sexed <- !identical(us, "unique")
  out <- lapply(sort(unique(b$year)), function(y) {
    i <- b$year == y
    tab <- table(factor(b$age[i], ages), factor(L[i], lens), factor(sx[i], us))
    if (sexed) {
      a <- array(as.numeric(tab), c(length(ages), length(lens), length(us), 1),
                 dimnames = list(age = ages, len = lens, unit = us, iter = 1))
    } else {
      a <- array(as.numeric(tab), c(length(ages), length(lens), 1),
                 dimnames = list(age = ages, len = lens, iter = 1))
    }
    FLPar(a, units = "NA")
  })
  FLPars(stats::setNames(out, sort(unique(b$year))))
}

#' Tables and FLR objects for FLicc
#'
#' Converts the observations of one species and iteration into what FLicc's readers take, solving the issues
#' found when moving FLOSS exports to FLicc:
#'
#' * `lfd`: long table `gear`, `year`, `len` (lower class limit, **cm**), `n`, summed over seasons (annual),
#'   one species; the survey keeps the gear name `survey` (give it to `fiticc()` in `settings$surveys`, or drop it);
#' * `alk`: aged fish, `gear`, `year`, `age`, `len` (cm), `n` (counts by class);
#' * `lhpar`: FLicc names (`linf`, `k`, `t0`, `M`, `L50`, `L95`, `a`, `b`) with `a` in **kg** (FLOSS uses g) and
#'   `L50`/`L95` the maturity ogive of the OM (`l50_cm`, `l95_cm`; not the library's `lm_cm`);
#' * `catch`: catch (t) by gear and year, for `catch_by_gear` (FLQuants) or for raising (`FLicc::raise_lfd()`).
#'
#' With `flr = TRUE` the same as FLR objects: `lfd` (`FLQuants` by gear), `alk` (list by gear of `FLPars` by
#' year, [bio_alk()]), `lhpar` (`FLPar`), `catch` (`FLQuants`) and `catch_by_gear` (shares).
#'
#' @param data a `floss_data`.
#' @param species one species (default the first).
#' @param iter one iteration.
#' @param flr return FLR objects instead of tables.
#' @return a named list.
#' @seealso [write_flicc()], [as_flr()]
#' @export
flicc_inputs <- function(data, species = NULL, iter = 1, flr = FALSE) {
  species <- species %||% unique(data$catch$species)[1]
  if (length(species) != 1 || length(iter) != 1) stop("one species and one iteration")
  l <- lfd_annual(data$lfd[data$lfd$species == species & data$lfd$iter == iter, ])
  lfd <- data.frame(gear = l$source, year = l$year, len = l$len_mm / 10, n = l$n)
  gord <- unique(c(data$settings$fishery$fleets, "survey", lfd$gear))       # fleets first, then the survey
  lfd <- lfd[order(match(lfd$gear, gord), lfd$year, lfd$len), ]; rownames(lfd) <- NULL
  b <- data$bio[data$bio$species == species & data$bio$iter == iter & !is.na(data$bio$age), ]
  bw <- lfd_bin_mm(data, species) / 10
  alk <- if (nrow(b)) {
    a <- data.frame(gear = b$source, year = b$year, age = b$age, len = floor(b$len_mm / 10 / bw) * bw)
    if ("sex" %in% names(b)) a$sex <- b$sex
    stats::aggregate(n ~ ., cbind(a, n = 1), sum)
  } else NULL
  lh <- data$lhpars[data$lhpars$species == species, ]
  L50 <- if (!is.null(lh$l50_cm)) lh$l50_cm else lh$lm_cm
  L95 <- if (!is.null(lh$l95_cm)) lh$l95_cm else 1.1 * L50
  lhp <- data.frame(linf = lh$linf_cm, k = lh$k, t0 = lh$t0, M = lh$M, L50 = L50, L95 = L95,
                    a = lh$a / 1000, b = lh$b)
  ct <- data$catch[data$catch$species == species & data$catch$iter == iter, ]
  catch <- data.frame(gear = ct$fleet, year = ct$year, catch_t = ct$catch_t)
  if (!flr) return(list(species = species, iter = iter, lfd = lfd, alk = alk, lhpar = lhp, catch = catch))
  f <- as_flr(data, species, iter)
  gears <- unique(b$source)
  list(species = species, iter = iter, lfd = f$lfd,
       alk = stats::setNames(lapply(gears, function(g) bio_alk(data, species, iter, g)), gears),
       lhpar = f$lhpar[c("linf", "k", "t0", "M", "L50", "L95", "a", "b")], catch = f$catch,
       catch_by_gear = f$catch_by_gear)
}

#' Write FLicc input files
#'
#' One folder per species (file-system-safe name) with `lfd.csv`, `alk.csv`, `lhpar.csv`, `catch.csv` from
#' [flicc_inputs()] and a short README. In FLicc:
#' `lfd <- lfd_flicc("lfd.csv")`, `lhpar <- lhpar_flicc("lhpar.csv", a_units = "kg")`,
#' `alk <- alk_flicc("alk.csv", gears = "linefish")`.
#'
#' @param data a `floss_data`.
#' @param dir output folder.
#' @param species species (default all).
#' @param iter one iteration.
#' @return the folder, invisibly.
#' @export
write_flicc <- function(data, dir, species = NULL, iter = 1) {
  species <- species %||% unique(data$catch$species)
  for (s in species) {
    x <- flicc_inputs(data, s, iter)
    sub <- file.path(dir, gsub("[^A-Za-z0-9]+", "_", s))
    dir.create(sub, recursive = TRUE, showWarnings = FALSE)
    for (t in c("lfd", "alk", "lhpar", "catch")) if (!is.null(x[[t]]))
      utils::write.csv(x[[t]], file.path(sub, paste0(t, ".csv")), row.names = FALSE)
    writeLines(c(paste0("FLicc inputs: ", s, ", iteration ", iter),
                 "lfd.csv    gear, year, len (lower class limit, cm), n: annual (seasons summed)",
                 "alk.csv    aged fish: gear, year, age, len (cm), n",
                 "lhpar.csv  linf, k, t0, M, L50, L95 (OM maturity), a (kg, L in cm), b",
                 "catch.csv  catch (t) by gear and year (catch_by_gear, raising)",
                 "",
                 "library(FLicc)",
                 "lhpar <- lhpar_flicc(\"lhpar.csv\", a_units = \"kg\")",
                 "lfd   <- lfd_flicc(\"lfd.csv\", lhpar = lhpar, drop = \"survey\")",
                 "alk   <- alk_flicc(\"alk.csv\", gears = \"linefish\")"),
               file.path(sub, "README.txt"))
  }
  invisible(dir)
}

#' Age-length samples by sex from a sex-structured operating model
#'
#' Aged fish from a fleet's catch of an [om_sex()] model: numbers caught at age by sex through the mid-year
#' age-length keys of each sex ([alk_floss()]), sampled jointly over sex, age and length (multinomial, `n` fish
#' a year). The result is a list named by sex (`F`, `M`) of `FLPars` by year, each an `FLPar` of counts
#' age x len: the FLRef format of age-length samples, by sex, as read by FLicc's `alk_flicc()`.
#'
#' @param om [om_sex()] result.
#' @param fleet fleet name.
#' @param n aged fish per year (both sexes).
#' @param years years.
#' @param iter iteration.
#' @return list `F`, `M` of `FLPars`.
#' @export
alk_sample_sex <- function(om, fleet, n = 200, years = tail(om$years, 5), iter = 1) {
  st <- om$stock; lens <- om$lens
  ages <- as.numeric(dimnames(st)$age)
  yy <- as.character(years)
  ca <- lapply(c(F = "F", M = "M"), function(s) {
    sf <- om$sel_fleet[[fleet]][, 1, s, , , 1, drop = TRUE]
    f_fl <- outer(c(sf), c(om$fapic[, yy, , , , iter]))
    z <- harvest(st)[, yy, s, , , iter, drop = TRUE] + m(st)[, yy, s, , , iter, drop = TRUE]
    stock.n(st)[, yy, s, , , iter, drop = TRUE] * f_fl / z * (1 - exp(-z))
  })
  K <- lapply(c(F = "F", M = "M"), function(s) alk_floss(om$lh[[s]], ages, lens, 0.5))
  out <- list(F = list(), M = list())
  for (j in seq_along(yy)) {
    p <- c(c(ca$F[, j] * K$F), c(ca$M[, j] * K$M))           # age x len, F then M
    x <- stats::rmultinom(1, n, p / sum(p))[, 1]
    na <- length(ages) * length(lens)
    for (s in c("F", "M")) {
      v <- if (s == "F") x[seq_len(na)] else x[na + seq_len(na)]
      out[[s]][[yy[j]]] <- FLPar(array(v, c(length(ages), length(lens), 1),
                                       dimnames = list(age = ages, len = lens, iter = 1)), units = "NA")
    }
  }
  lapply(out, FLPars)
}

#' Biological samples by sex from a sex-structured operating model
#'
#' Per-fish samples from a fleet's catch or a survey of an [om_sex()] model, in the format of the biological
#' samples of FLOSS (`bio.csv`: one row per fish, `len_mm`, `age`, `wt_g`) with a `sex` column (F, M). Fish are
#' drawn jointly over sex, age and length, so the sex ratio at length is in the data; a share `p_aged` is aged
#' (the others have `age = NA`).
#'
#' With growth morphs (`om_sex(gtg = )`), ages and lengths come from the morphs in each sex's catch, by month
#' of capture (`season` = month), or in the survey at its time: the lengths at age carry the selectivity of the
#' sampled gear and the removal of fast growers by fishing, as for real ageing samples. Without morphs, the
#' catch at age is spread over length by the mid-year age-length key of each sex weighted by the gear's
#' selectivity at length.
#'
#' Read into FLicc with `alk_flicc(x, gears = fleet)` (ages by sex), or into FLR keys with [bio_alk()]
#' (`unit` = sex).
#'
#' @param om [om_sex()] result.
#' @param fleet fleet name (or `NULL` with `survey_sel`).
#' @param n fish per year (both sexes).
#' @param years years.
#' @param iter iteration.
#' @param p_aged share of the fish aged.
#' @param species species label.
#' @param survey_sel survey selectivity at length ([selectivity()]), for samples from a survey.
#' @param timing survey time (fraction of the year).
#' @param source label of the gear in the output (default the fleet name, or "survey").
#' @return a data frame: `species`, `iter`, `year`, `season`, `source`, `fish_id`, `sex`, `len_mm`, `age`, `wt_g`.
#' @export
bio_sex <- function(om, fleet = NULL, n = 200, years = utils::tail(om$years, 5), iter = 1, p_aged = 1,
                    species = "sexed stock", survey_sel = NULL, timing = 0.5, source = NULL) {
  if (is.null(fleet) && is.null(survey_sel)) stop("give a fleet or a survey selectivity (survey_sel)")
  st <- om$stock; lens <- om$lens; bw <- if (length(lens) > 1) lens[2] - lens[1] else 1
  ages <- as.numeric(dimnames(st)$age)
  yy <- as.character(years)
  src <- source %||% (fleet %||% "survey")
  mid <- lens + bw / 2
  # joint numbers by sex: list over years of arrays age x length x step
  joint <- function(s, y) {
    if (!is.null(om$gtg)) return(gtg_sex_age_len(om, s, y, iter, lens, fleet = fleet, survey_sel = survey_sel,
                                                  timing = timing))
    if (!is.null(fleet)) {
      sf <- om$sel_fleet[[fleet]][, y, s, , , 1, drop = TRUE]
      f_fl <- c(sf) * c(om$fapic[, y, , , , iter])
      z <- c(harvest(st)[, y, s, , , iter]) + c(m(st)[, y, s, , , iter])
      ca <- c(stock.n(st)[, y, s, , , iter]) * f_fl / z * (1 - exp(-z))
      K <- alk_floss(om$lh[[s]], ages, lens, 0.5)
      K <- sweep(K, 2, sel_len_floss(om$sel[[fleet]] %||% attr(st, "sel")[[fleet]], mid), `*`)
      K <- K / pmax(rowSums(K), 1e-300)
      return(array(ca * K, c(length(ages), length(lens), 1)))
    }
    z <- c(harvest(st)[, y, s, , , iter]) + c(m(st)[, y, s, , , iter])
    na <- c(stock.n(st)[, y, s, , , iter]) * exp(-timing * z)
    K <- alk_floss(om$lh[[s]], ages, lens, timing)
    array(sweep(na * K, 2, sel_len_floss(survey_sel, mid), `*`), c(length(ages), length(lens), 1))
  }
  do.call(rbind, lapply(yy, function(y) {
    J <- list(F = joint("F", y), M = joint("M", y))
    ns <- dim(J$F)[3]
    grid <- expand.grid(age = seq_along(ages), len = seq_along(lens), step = seq_len(ns), sex = c("F", "M"),
                        stringsAsFactors = FALSE)
    p <- c(c(J$F), c(J$M))
    i <- sample(nrow(grid), n, replace = TRUE, prob = p / sum(p))
    g <- grid[i, ]
    L <- lens[g$len] + stats::runif(n) * bw
    sx <- g$sex
    w <- vapply(seq_len(n), function(k) om$lh[[sx[k]]]$a * L[k]^om$lh[[sx[k]]]$b, 0)
    age <- ages[g$age]; age[stats::runif(n) > p_aged] <- NA
    season <- if (ns > 1) as.integer(g$step) else if (is.null(fleet)) as.integer(max(1, ceiling(timing * 12))) else 1L
    data.frame(species = species, iter = iter, year = as.integer(y), season = season, source = src,
               fish_id = seq_len(n), sex = sx, len_mm = round(L * 10), age = age, wt_g = round(w * 1000, 1))
  }))
}
