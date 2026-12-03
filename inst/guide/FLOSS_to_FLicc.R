# =====================================================================================================================
# From FLOSS to FLicc: CSV tables, FLR objects, age-length keys and raising, as an R script
# ---------------------------------------------------------------------------------------------------------------------
# Takes data simulated with FLOSS into FLicc, step by step: export to CSV and FLR objects, length
# frequencies, aged fish and life history, the same inputs through FLR (FLQuants, FLPar, FLPars),
# a multi-gear FLicc fit, age-length keys, raising samples to the catch, sexed data and LBSPR inputs.
#
# Generated from inst/guide/floss-to-flicc.Rmd with knitr::purl(documentation = 2) (dev/make_guide_scripts.R): the guide text
# is kept as #' comments, section headings as "#' #" lines, and every code chunk is marked
# "## ---- <chunk name> ----". Chunks the guide shows but does not run (eval = FALSE) are commented out with "## ".
#
# Requirements: FLOSS and FLicc with their FLR dependencies; ggplot2; LBSPR for the last step.
# Install: install.packages(c("FLCore", "ggplotFL", "FLBRP", "FLasher", "FLife", "FLRef"),
#                           repos = "https://flr.r-universe.dev")
#          remotes::install_github("Henning-Winker/FLOSS")
# Run section by section (RStudio: Ctrl+Enter, or Ctrl+Alt+T for the current chunk). Objects are reused in later
# sections, so run from the top. The rendered guide: https://henning-winker.github.io/FLOSS/
# =====================================================================================================================

## ----setup-f2f, include = FALSE-----------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", message = TRUE, warning = FALSE,
                      fig.width = 8, fig.height = 4, dpi = 110)
suppressMessages({library(FLOSS); library(FLicc); library(ggplot2)})
kable <- function(x, ...) knitr::kable(x, row.names = FALSE, ...)
heat <- function(d, x, y, fill = "n", xlab = x, ylab = y) {
  ggplot(d, aes(.data[[x]], .data[[y]], fill = .data[[fill]])) + geom_tile(colour = "white", linewidth = 0.2) +
    scale_fill_gradient(low = "grey95", high = "#0072B2", name = fill) + labs(x = xlab, y = ylab) + theme_bw()
}

#' 
#' This page takes data simulated with FLOSS into FLicc. It goes one step at a time, with a short explanation
#' and a picture of what each data file holds. The data can travel in two ways:
#' 
#' * **CSV files**: plain tables that anyone can open in Excel. This is how trainees and colleagues usually
#'   exchange data.
#' * **FLR objects**: `FLQuants` (length frequencies), `FLPar` (parameters) and `FLPars` (age-length keys), saved in
#'   an `.rds` file.
#' 
#' Both ways must give the same FLicc inputs, and step 6 checks that they do.
#' 
#' **You need** FLOSS (branch `flicc-io`) and FLicc (branch `floss-io`). On the FLicc side, five functions read
#' the data:
#' 
#' | Function | Reads | Gives |
#' |---|---|---|
#' | `lfd_flicc()` | length frequencies: CSV, table or `FLQuants` | `FLQuants` by gear |
#' | `lhpar_flicc()` | life-history parameters: CSV or table | `FLPar` |
#' | `alk_flicc()` | aged fish: CSV, table, `FLPar`, `FLPars` | age-length keys for `fiticc(alk = )` |
#' | `raise_lfd()` | length frequencies plus catch | the samples raised to catch numbers |
#' | `lbspr_flicc()` | LBSPR objects | FLicc inputs and settings |
#' 
#' # Step 1. Simulate a fishery
#' 
#' One call simulates four reef species caught by three fleets (traps, gillnet, linefish), plus a survey.
#' `nsim = 2, iters = 1` keeps it quick: one dataset.
#' 
## ----sim----------------------------------------------------------------------
sim <- simulate_fishery(nsim = 2, iters = 1, seed = 1)
d <- sim$data
d
sp <- "Lutjanus bohar"          # the species we take to FLicc

#' 
#' # Step 2. Export to files
#' 
#' `export_data()` writes one folder per dataset (`iter_01`, ...). `format = "flicc"` adds a `flicc/` folder with
#' FLicc-ready tables, one sub-folder per species.
#' 
## ----export-------------------------------------------------------------------
out <- file.path(tempdir(), "floss_export")
export_data(d, out, format = c("csv", "rds", "flicc"), answer_key = FALSE)

#' 
#' The folder looks like this:
#' 
#' ```
#' floss_export/
#' ├── README.txt, settings.yaml
#' └── iter_01/
#'     ├── catch.csv  effort.csv  cpue.csv  survey.csv     catch and indices (all species)
#'     ├── lfd.csv                                         length samples   (all species, by season, mm)
#'     ├── bio.csv                                         one row per sampled fish (length, age, weight)
#'     ├── lhpars.csv                                      life history     (all species, a in g)
#'     ├── floss_flr.rds                                   the same data as FLR objects, by species
#'     └── flicc/
#'         └── Lutjanus_bohar/                             one folder per species, ready for FLicc
#'             ├── lfd.csv     gear, year, len (cm), n          annual
#'             ├── alk.csv     gear, year, age, len (cm), n     aged fish, counted by length class
#'             ├── lhpar.csv   linf, k, t0, M, L50, L95, a (kg), b
#'             ├── catch.csv   gear, year, catch_t
#'             └── README.txt
#' ```
#' 
## ----paths--------------------------------------------------------------------
csv <- file.path(out, "iter_01")                          # raw FLOSS export
ff  <- file.path(csv, "flicc", "Lutjanus_bohar")          # FLicc-ready tables

#' 
#' # Step 3. What is in the CSV files
#' 
#' ## Length frequencies: `lfd.csv`
#' 
#' This is a **long** table: one row per species, year, season, gear and length class, giving the number of fish
#' measured.
#' 
## ----lfd-raw------------------------------------------------------------------
lfd_raw <- read.csv(file.path(csv, "lfd.csv"))
kable(head(lfd_raw[lfd_raw$species == sp, ], 4))

#' 
#' | Column | Meaning | Note for FLicc |
#' |---|---|---|
#' | `species` | species name | FLicc fits **one** species: select it |
#' | `year` | year | |
#' | `season` | season of sampling (1-4) | FLicc is annual: seasons are **summed** |
#' | `source` | gear (fleet) or `survey` | this is the gear column; the survey is not a fishery |
#' | `len_mm` | lower limit of the length class, **mm** | FLicc uses **cm** |
#' | `n` | number of fish measured | |
#' 
#' The FLicc-ready `flicc/<species>/lfd.csv` has already done these steps: one species, seasons summed, lengths
#' in cm, and a column named `gear`.
#' 
## ----lfd-flicc----------------------------------------------------------------
kable(head(read.csv(file.path(ff, "lfd.csv")), 4))

#' 
#' For FLicc, each gear becomes a grid of **length class × year**. This grid is one `FLQuant`, and an `FLQuants`
#' holds one per gear. Each cell is one row of the long table.
#' 
## ----lfd-picture, fig.height = 3.6--------------------------------------------
x <- read.csv(file.path(ff, "lfd.csv")); x$year <- factor(x$year)
heat(x[x$gear %in% c("traps", "linefish"), ], "year", "len", xlab = "Year", ylab = "Length class (cm)") +
  facet_wrap(~gear) + ggtitle("Long table (gear, year, len, n) -> one len x year grid per gear") +
  scale_x_discrete(breaks = c("2016", "2019", "2022", "2025"))

#' 
#' ## Aged fish: `bio.csv` and `alk.csv`
#' 
#' `bio.csv` has **one row per fish**: its length in mm and its age. The age is `NA` when the fish was measured but
#' not aged.
#' 
## ----bio-raw------------------------------------------------------------------
kable(head(read.csv(file.path(csv, "bio.csv")), 4))

#' 
#' The FLicc-ready `alk.csv` counts the aged fish by gear, year, age and length class (cm):
#' 
## ----alk-flicc----------------------------------------------------------------
kable(head(read.csv(file.path(ff, "alk.csv")), 4))

#' 
#' Per gear and year this gives a grid of **age × length class**: the age-length key sample.
#' 
## ----alk-picture, fig.height = 3.4--------------------------------------------
a <- read.csv(file.path(ff, "alk.csv"))
heat(a[a$gear == "linefish" & a$year == 2025, ], "len", "age", xlab = "Length class (cm)", ylab = "Age") +
  ggtitle("Aged linefish, 2025: one age x length grid per year")

#' 
#' ## Life history: `lhpars.csv` and `lhpar.csv`
#' 
## ----lh-raw-------------------------------------------------------------------
kable(read.csv(file.path(csv, "lhpars.csv"))[, 1:10])
kable(read.csv(file.path(ff, "lhpar.csv")))

#' 
#' | FLOSS `lhpars.csv` | FLicc `lhpar` | Note |
#' |---|---|---|
#' | `linf_cm`, `k`, `t0`, `M` | `linf`, `k`, `t0`, `M` | |
#' | `l50_cm`, `l95_cm` | `L50`, `L95` | maturity used by the operating model (`lm_cm` only if these are missing) |
#' | `a` (grams), `b` | `a` (**kg**), `b` | FLicc: weight in kg = a L^b, L in cm, so a / 1000 |
#' 
#' # Step 4. Read the length frequencies from CSV
#' 
#' `lfd_flicc()` reads either file. With the raw export, it needs the species. It reports every change it makes.
#' 
## ----read-lfd-----------------------------------------------------------------
lh_a  <- lhpar_flicc(file.path(csv, "lhpars.csv"), species = sp)
lfd_a <- lfd_flicc(file.path(csv, "lfd.csv"), species = sp, lhpar = lh_a)

#' 
#' What it did:
#' 
#' 1. It kept *Lutjanus bohar* only.
#' 2. It converted `len_mm` to cm.
#' 3. It summed the seasons.
#' 4. It flagged the survey.
#' 5. It checked the lengths against Linf, because `lhpar` was given.
#' 
#' Reading the FLicc-ready file gives the same:
#' 
## ----read-lfd2----------------------------------------------------------------
lfd_a2 <- lfd_flicc(file.path(ff, "lfd.csv"), verbose = FALSE)
all.equal(lapply(lfd_a, c), lapply(lfd_a2[names(lfd_a)], c))

#' 
#' **The checks stop on the usual mistakes:**
#' 
## ----checks, error = TRUE-----------------------------------------------------
try({
lfd_flicc(file.path(csv, "lfd.csv"))                      # 1. several species in the file
x <- lfd_raw[lfd_raw$species == sp, ]
names(x)[names(x) == "len_mm"] <- "len"                    # 2. mm labelled as cm
lfd_flicc(x, lhpar = lh_a, verbose = FALSE)
lfd_flicc(data.frame(len = 10:12, year = 2020, n = 5, unit = "traps"))   # 3. 'unit' used for the gear
})

#' 
#' The older reader, `lfd_long_to_wide()` followed by `FLQuantLen()`, now also accepts these columns and sums the
#' seasons. `lfd_flicc()` does both steps in one and adds the checks.
#' 
#' # Step 5. Read the life history from CSV
#' 
## ----read-lh------------------------------------------------------------------
lh_a
lhpar_flicc(file.path(ff, "lhpar.csv"), a_units = "kg")     # FLicc-ready file: a already in kg

#' 
#' # Step 6. The same through FLR objects
#' 
#' The `.rds` file holds, for each species, the output of `as_flr()`:
#' 
#' * `lfd`: `FLQuants`, one per gear, length × year in cm, summed over seasons;
#' * `lhpar`: `FLPar`, with `a` in kg;
#' * `catch`: `FLQuants` of catch by gear.
#' 
#' `lfd_flicc()` also checks `FLQuants`.
#' 
## ----flr----------------------------------------------------------------------
f <- readRDS(file.path(csv, "floss_flr.rds"))[[sp]]
names(f$lfd)                                   # one FLQuant per gear
sapply(f$lfd, function(q) dim(q)[1:2])         # length classes x years
f$lfd$traps[as.character(seq(30, 38, 2)), as.character(2021:2025)]   # a corner of the traps grid
lfd_b <- lfd_flicc(f$lfd, lhpar = f$lhpar, verbose = FALSE)
c(lengths_same = isTRUE(all.equal(lapply(lfd_a, c), lapply(lfd_b[names(lfd_a)], c))),
  lifehistory_same = isTRUE(all.equal(c(lh_a), c(f$lhpar[dimnames(lh_a)$params]), tolerance = 1e-6)))

#' 
#' `flicc_inputs(d, sp, flr = TRUE)` gives the same objects straight from the simulation, with the age-length keys
#' added (step 8).
#' 
#' # Step 7. Fit FLicc
#' 
#' The three fleets are fitted together, each with its own selectivity. Each gear's catch weights it. We use the
#' last five years.
#' 
## ----fit----------------------------------------------------------------------
fi    <- flicc_inputs(d, sp, flr = TRUE)
gears <- c("traps", "gillnet", "linefish")
sel   <- c("dsnormal", "normal", "logistic")                 # selectivity by gear
yrs   <- as.character(2021:2025)
lfd5  <- FLQuants(lapply(lfd_a[gears], function(q) q[, yrs]))
cat5  <- FLQuants(lapply(fi$catch[gears], function(q) q[, yrs]))
set   <- list(CVL = 0.1, obs_model = "mn")
fit_a <- fiticc(lfd5, stocklen(lfd5, lh_a), sel_fun = sel, catch_by_gear = cat5, settings = set, verbose = FALSE)
plot_spr(fit_a, ci = TRUE)

#' 
#' # Step 8. Ages: age-length keys
#' 
#' FLR keeps aged fish as **one `FLPar` per year** with dimensions `age × len` (counts). These are collected in an
#' **`FLPars` named by year**. This is the format of FLRef (`alk.sample()`, `iALK()`) and FLCore. When the fish are
#' sexed, the sex goes into the `unit` dimension (F, M, U), or a list named `F`, `M` holds one `FLPars` per sex.
#' 
#' ```
#' FLPars  (one per gear)
#'  ├── "2021": FLPar  age x len (x unit = F, M)   counts of aged fish
#'  ├── "2022": FLPar  ...
#'  └── ...
#' ```
#' 
#' `alk_flicc()` reads every form: the per-fish `bio.csv`, the counted `alk.csv` and the `FLPars`. All three give
#' the same fish:
#' 
## ----alk----------------------------------------------------------------------
k_bio <- alk_flicc(file.path(csv, "bio.csv"), gears = "linefish", species = sp)   # one row per fish, mm
k_csv <- alk_flicc(file.path(ff, "alk.csv"), gears = "linefish")                  # counts by class, cm
k_flp <- alk_flicc(fi$alk$linefish, gears = "linefish")                           # FLPars by year
kable(data.frame(source = c("bio.csv", "alk.csv", "FLPars"), years = c(length(k_bio), length(k_csv), length(k_flp)),
                 fish = sapply(list(k_bio, k_csv, k_flp), function(k) sum(sapply(k, function(z) sum(z$data$n))))))
key <- fi$alk$linefish[["2025"]]
dim(key); key[3:6, as.character(seq(40, 50, 2))]

#' 
#' With the keys, FLicc estimates growth (Linf, k) together with the length compositions:
#' 
## ----alk-fit------------------------------------------------------------------
k5 <- k_csv[sapply(k_csv, `[[`, "year") %in% as.numeric(yrs)]
fit_g <- fiticc(lfd5, stocklen(lfd5, lh_a), sel_fun = sel, catch_by_gear = cat5, settings = set, alk = k5,
                verbose = FALSE)
kable(rbind(data.frame(what = "true (FLOSS)", linf = c(lh_a["linf"]), k = c(lh_a["k"])),
            data.frame(what = "estimated (FLicc)", linf = fit_g$growth[["linf"]], k = fit_g$growth[["k"]])), digits = 3)

#' 
#' # Step 9. Raising length samples to the catch
#' 
#' **What raising means.** A length sample has a fixed number of fish, for example 300 per gear and year. It tells
#' us the *shape* of the gear's length composition, not *how many* fish the gear caught. Raising multiplies the
#' sample so that its weight equals the gear's catch:
#' 
#' $$N(L) = n(L) \times \frac{\text{catch (t)}}{\text{weight of the sample}}, \qquad
#' \text{weight of the sample} = \sum_L n(L)\,a L^b$$
#' 
#' There are three options in FLicc:
#' 
#' | Option | How | When |
#' |---|---|---|
#' | 1. Not raised, by gear (default) | samples as they are; `catch_by_gear` gives each gear's share | the usual multi-gear fit |
#' | 2. Raised, by gear | `raise_lfd()`, then `lfdess()` back to a sample size | samples from several strata (seasons, ports) combined into one year |
#' | 3. Raised and pooled | `combine_lfd()`: raise each gear and add them up into one fleet | to show the total catch; when the catch by gear is unknown |
#' 
## ----raise--------------------------------------------------------------------
lfd_r  <- raise_lfd(lfd5, cat5, lh_a)                        # option 2: catch numbers by gear
kable(head(attr(lfd_r, "raising"), 3), digits = 3)           # raising factor = catch / sample weight
ess    <- sapply(lfd5, function(q) mean(apply(q, 2, sum)))   # fish measured per year, by gear
lfd_re <- lfdess(lfd_r, ess.g = ess)                         # back to the sample size for the likelihood
lfd_p  <- combine_lfd(lfd5, catch_by_gear = cat5, lhpar = lh_a, ess.n = 500)   # option 3

#' 
## ----raise-plot, fig.height = 3.2---------------------------------------------
pl <- rbind(data.frame(as.data.frame(lfd5$traps[, "2025"]), what = "a) traps: sample (fish measured)"),
            data.frame(as.data.frame(lfd_r$traps[, "2025"]), what = "b) traps: raised (catch numbers)"),
            data.frame(as.data.frame(lfd_p[[1]][, "2025"]), what = "c) all gears raised and pooled"))
pl$what <- factor(pl$what, unique(pl$what))
ggplot(pl, aes(as.numeric(as.character(len)), data)) + geom_col(width = 1.8, fill = "grey40") +
  facet_wrap(~what, scales = "free_y") + labs(x = "Length (cm)", y = NULL) + theme_bw()

#' 
#' In a) and b) the shape is the same and only the scale changes. In c) the gears are mixed.
#' 
## ----raise-fit, fig.height = 3.6----------------------------------------------
fit_r <- fiticc(lfd_re, stocklen(lfd_re, lh_a), sel_fun = sel, catch_by_gear = cat5, settings = set, verbose = FALSE)
fit_p <- fiticc(lfd_p, stocklen(lfd_p, lh_a), sel_fun = "dsnormal", catch_by_gear = 1, settings = set,
                verbose = FALSE)
spr <- function(fit, nm) data.frame(option = nm, spr_ci_flicc(fit)[, c("year", "spr", "lwr", "upr")])
tab <- rbind(spr(fit_a, "1 not raised, by gear"), spr(fit_r, "2 raised, by gear"), spr(fit_p, "3 raised and pooled"))
kable(tab[tab$year == max(tab$year), ], digits = 3)
ggplot(tab, aes(as.numeric(year), spr, colour = option, linetype = option)) +
  geom_ribbon(aes(ymin = lwr, ymax = upr, fill = option), alpha = 0.12, colour = NA) +
  geom_line(linewidth = 0.9) + scale_linetype_manual(values = c(1, 2, 1)) +
  scale_colour_manual(values = c("#0072B2", "#E69F00", "grey30")) +
  scale_fill_manual(values = c("#0072B2", "#E69F00", "grey30")) +
  labs(x = "Year", y = "SPR", colour = NULL, fill = NULL, linetype = NULL,
       subtitle = "Options 1 and 2 are identical (dashed on solid)") +
  theme_bw() + theme(legend.position = "bottom")

#' 
#' Options 1 and 2 give the same answer, because raising by gear changes only the totals and `lfdess()` sets them
#' back. Option 3 is a different model: one selectivity for a mixture of gears.
#' 
#' # Step 10. Sexed data
#' 
#' The reef fishery above is not sexed. The sex-structured operating model of FLOSS (`om_sex()`; see *A
#' sex-structured operating model*) gives sexed data in the same formats, with one extra column or dimension for
#' sex.
#' 
## ----sex-om-------------------------------------------------------------------
lh   <- lh_sex(list(linf = 60, k = 0.15, t0 = -0.3, a = 1e-5, b = 3, L50 = 35, M = 0.3),
               linf = 45, k = 0.25, L50 = 28)                         # females larger than males
selx <- list(Trawl = selectivity("dnormal", Lpeak = 34, sd_left = 6, sd_right = 20))
stk  <- stock_sex(lh, selx, tmax = 20, years = 2001:2025)
sr   <- sr_sex(stk, s = 0.7, R0 = 1e6)
om   <- om_sex(stk, sr, fapic = fapic_fudc(2001:2025, 1, fref = refpts_sex(stk, sr)["Fmsy"], sigmaF = 0.1))

#' 
#' **Length frequencies by sex.** In a CSV the sex is one more column (`F`, `M`, or `U` for unsexed). In an
#' `FLQuant` it is the `unit` dimension.
#' 
## ----sex-lfd------------------------------------------------------------------
lfd_x <- FLQuants(Trawl  = lfd_sex(om, "Trawl", n = 400, years = 2021:2025),             # unsexed: unit U
                  Survey = lfd_sex(om, survey_sel = selectivity("logistic", L50 = 12, L95 = 16), n = 250,
                                   sexed = TRUE, years = 2021:2025))                     # sexed: unit F, M
long <- do.call(rbind, lapply(names(lfd_x), function(g) { z <- as.data.frame(lfd_x[[g]])
  data.frame(gear = g, year = z$year, len = as.numeric(as.character(z$len)), sex = z$unit, n = z$data) }))
kable(head(long[long$gear == "Survey" & long$n > 0, ], 4))
lfd_xs <- lfd_flicc(lfd_x)                       # from FLQuants
lfd_xc <- lfd_flicc(long, verbose = FALSE)       # from the long table with a sex column
all.equal(lapply(lfd_xs, c), lapply(lfd_xc, c))

#' 
#' **Aged fish by sex.** `bio_sex()` gives the same one-row-per-fish table as `bio.csv`, plus a `sex` column.
#' `bio_alk()` turns it into `FLPars` with `unit` = sex. `alk_sample_sex()` gives a list `F`, `M` of `FLPars`.
#' `alk_flicc()` reads all three.
#' 
## ----sex-alk------------------------------------------------------------------
b <- bio_sex(om, "Trawl", n = 300, p_aged = 0.5)
kable(head(b, 4))
k1 <- alk_flicc(b, gears = "Trawl")                               # per-fish table with sex
k2 <- alk_flicc(bio_alk(b, source = "Trawl"), gears = "Trawl")    # FLPars, unit = F, M
k3 <- alk_flicc(alk_sample_sex(om, "Trawl", n = 150, years = 2021:2025), gears = "Trawl")   # list F, M (a new sample)
sapply(list(per_fish = k1, FLPars_unit = k2, list_by_sex = k3), function(k) tapply(k[[1]]$data$n, k[[1]]$data$sex, sum))   # aged fish by sex, first year

#' 
#' FLicc reads aged fish by sex, but it does not yet estimate growth separately by sex: the sexes are pooled
#' for growth.
#' 
#' # Step 11. LBSPR inputs
#' 
#' LBSPR is a special case of FLicc: one gear, logistic selectivity, and each year fitted on its own.
#' `lbspr_flicc()` turns LBSPR's two objects (`LB_pars`, `LB_lengths`) into FLicc inputs with LBSPR's settings.
#' 
## ----lbspr, eval = requireNamespace("LBSPR", quietly = TRUE)------------------
suppressMessages(library(LBSPR))
pars <- new("LB_pars", verbose = FALSE)
pars@Linf <- 100; pars@L50 <- 66; pars@L95 <- 70; pars@MK <- 1.5; pars@L_units <- "mm"
pars@BinWidth <- 5; pars@BinMin <- 0; pars@BinMax <- 130; pars@Walpha <- 0.001; pars@Wbeta <- 3
len <- new("LB_lengths", LB_pars = pars, file = system.file("LFreq_MultiYrHead.csv", package = "LBSPR"),
           dataType = "freq", header = TRUE, verbose = FALSE)
x <- lbspr_flicc(pars, len, M = 0.3)        # LBSPR only knows M/K: give M (or k)
x$lhpar
str(x$settings)
fit_lb <- fiticc(x$lfd, stocklen(x$lfd, x$lhpar, m_model = "constant"), sel_fun = x$sel_fun, catch_by_gear = 1,
                 settings = x$settings, by_year = TRUE, verbose = FALSE)
lb <- LBSPRfit(pars, len, verbose = FALSE)
kable(data.frame(year = len@Years, SPR_FLicc = spr_ci_flicc(fit_lb)$spr, SPR_LBSPR = lb@SPR), digits = 3)

#' 
#' What the conversion does:
#' 
#' * **Length classes.** LBSPR stores class mid-points and FLicc uses lower limits, so the classes are shifted
#'   down by half a class. The counts equal those of FLicc's `data(lbspr_test)`.
#' * **Units.** mm are converted to cm, and `Walpha` in g to kg.
#' * **M and k.** SPR depends only on M/K.
#' 
#' SPR is about 0.03 lower in FLicc than in LBSPR. The FLicc user guide shows the same gap. It comes from an
#' inconsistency in LBSPR's code, which uses class start and class centre in different places.
#' 
#' # Checklist and common problems
#' 
#' | Check | How FLicc handles it |
#' |---|---|
#' | One species | `lfd_flicc(species = )`; FLOSS `write_flicc()` writes one folder per species |
#' | Lengths in cm, lower class limits | `len_mm` is converted; mid-points need `len_type = "mid"`; checked against Linf |
#' | Gear column | `gear`, `qname`, `fleet` or `source` |
#' | Annual data | extra columns (season, area) are summed, with a message |
#' | Survey | flagged; pass it to `fiticc()` as `settings$surveys`, or `drop = "survey"` |
#' | Sex | a `sex` column, or `unit` holding F/M/U; `unit` holding anything else stops |
#' | Weight in kg | `lhpar_flicc()` converts `a` from g |
#' | Maturity | `l50_cm`/`l95_cm` (the operating model's ogive), not `lm_cm` |
#' | Ages | `bio.csv` (`len_mm`, `age`, `NA` dropped), `alk.csv`, `FLPar`/`FLPars`, lists by sex |
#' | Raising | not needed for a multi-gear fit; when used, `lfdess()` sets the totals back to a sample size |
