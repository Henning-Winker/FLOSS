# =====================================================================================================================
# FLOSS: a reef operating model from saved specs, as an R script
# ---------------------------------------------------------------------------------------------------------------------
# Rebuilds the multi-gear reef operating model (traps, gillnet, linefish; four species) from the
# species and fishery specs shipped with FLOSS.
#
# Generated from inst/guide/reef-om.Rmd with knitr::purl(documentation = 2) (dev/make_guide_scripts.R): the guide text
# is kept as #' comments, section headings as "#' #" lines, and every code chunk is marked
# "## ---- <chunk name> ----". Chunks the guide shows but does not run (eval = FALSE) are commented out with "## ".
#
# Requirements: FLOSS and its FLR dependencies.
# Install: install.packages(c("FLCore", "ggplotFL", "FLBRP", "FLasher", "FLife", "FLRef"),
#                           repos = "https://flr.r-universe.dev")
#          remotes::install_github("Henning-Winker/FLOSS")
# Run section by section (RStudio: Ctrl+Enter, or Ctrl+Alt+T for the current chunk). Objects are reused in later
# sections, so run from the top. The rendered guide: https://henning-winker.github.io/FLOSS/
# =====================================================================================================================

#' 
#' This vignette rebuilds the multi-gear reef operating model (traps, gillnet,
#' linefish; four species) from the specs shipped with FLOSS.
#' 
## -----------------------------------------------------------------------------
library(FLOSS)

#' 
#' # 1 Fishery
#' 
#' The fishery is species-independent: fleets, years and nominal effort.
#' 
## -----------------------------------------------------------------------------
fy <- load_fishery("reef_3fleets")
fy

#' 
## ----fig.height = 6-----------------------------------------------------------
plot_effort(fy, nsim = 50)

#' 
#' # 2 Species
#' 
## -----------------------------------------------------------------------------
species_library()[, c("id", "common_name", "msy", "source")]
sp <- load_species("lutjanus_bohar")
sp

#' 
#' Selectivity by fleet, from `FLRef::sel_la()`:
#' 
## ----fig.height = 3.5---------------------------------------------------------
FLRef::plot_sel_la(species_sel(sp), age_by = 2, len_by = 10)

#' 
#' # 3 Operating models
#' 
#' All species share the same effort realisation; `nsim` is kept small here.
#' 
## -----------------------------------------------------------------------------
oms <- build_oms(species_library()$id, fy, nsim = 10)
oms$lutjanus_bohar

#' 
#' The equilibrium is calibrated so that MSY equals the target; MSY under the
#' realised mix of fleets is close to it:
#' 
## -----------------------------------------------------------------------------
t(sapply(oms, function(o) c(target = o$species$msy,
  calibrated = FLCore::an(FLBRP::refpts(o$brp)["msy", "yield"]),
  realised = c(o$stock@refpts["MSY"]))))

#' 
## ----fig.height = 6-----------------------------------------------------------
plot_om(oms)

#' 
## ----fig.height = 3-----------------------------------------------------------
plot_fleets(oms$lutjanus_bohar)
plot_fleets(oms$lutjanus_bohar, "catch")

#' 
#' # 4 Effort creep
#' 
#' With 2% efficiency increase per year in the linefish fleet, nominal effort is
#' unchanged but fishing mortality, and depletion, increase:
#' 
## ----fig.height = 6-----------------------------------------------------------
fy_creep <- reef_fishery(creep = c(traps = 0, gillnet = 0, linefish = 0.02))
plot_effort(fy_creep, nsim = 50, efficiency = TRUE)

#' 
## -----------------------------------------------------------------------------
om_creep <- build_om(sp, fy_creep, nsim = 10)
om_creep

