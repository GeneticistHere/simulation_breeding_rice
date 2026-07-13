# =============================================================================
# full_simulation.R
# Faithful reconstruction of the AlphaSimR simulation from:
#   Viana, DoVale & Fritsche-Neto (2026) "Using Stochastic Simulations to Shed
#   Light on How to Deploy Speed Breeding and Genomic Selection in
#   Self-Pollinated Recurrent Breeding Programs." Plant Breeding 145:625-636.
#
# Transcribed and verified page-by-page from the authors' shared Script.pdf
# (docs/original_script/Script.pdf). Variable names, seeds, selection
# intensities and scheme logic reproduce the original exactly, including a few
# author-specific quirks (noted inline).
#
# Output: writes "output_rice_all.txt" (one row per scheme x replicate x cycle,
# plus the Cycle-0 baseline rows). Run 00_install_packages.R first.
#
# NOTE ON RUNTIME: 9 schemes x 100 replicates x 10 cycles, each cycle genotyping
# thousands of individuals. Expect long runtimes; uses a 10-thread cluster.
# =============================================================================

(start.time <- Sys.time())
library(AlphaSimR)
library(foreach)
library(doParallel)

################### Parameters #############
nQTL          <- 360
add           <- 0.22
segSites      <- 1644
chip.size.1   <- 540
replicates    <- 100
r             <- 1:replicates
cycles        <- 10

# Heritabilities by breeding stage
#        F2,    F3,    F4,    F5,    F6,    F7
h2 <- c(0.03, 0.15, 0.40, 0.60, 0.70, 0.80)
H2 <- c(0.06, 0.20, 0.45, 0.63, 0.72, 0.81)

# crossing block
n.parents     <- 40
n.crosses     <- 160
progenie.size <- 100

###########################
# crop history of evolution
###########################
set.seed(08112016)

history <- runMacs(nInd = 1000,
                   nChr = 12,
                   segSites = segSites / 12,
                   inbred = TRUE,
                   species = "GENERIC",
                   split = NULL,
                   ploidy = 2L)

# then, add the simulation parameters to the simulated population
SP = SimParam$new(history)

# Lets add a trait, considering gamma distribution for QTL effect; A + D effects
SP$restrSegSites(nQTL/12, chip.size.1/12)
SP$addTraitAD(nQtlPerChr = nQTL / 12, gamma = TRUE, mean = 0, var = 1,
              meanDD = add, varDD = 0.5)

# add a SNP chip to our population
SP$addSnpChip(chip.size.1/12)

# after the historical population (mimic the crop evolution), it is time to
# simulate the first years of a breeding program, like a warm-up process.
# setting the heritability of the trait, narrow and broad sense
SP$setVarE(h2 = h2[4], H2 = H2[4])
firstPop <- newPop(rawPop = history, isDH = TRUE, simParam = SP)

##########################################
# simulating the founders
##########################################
# select the first parents, full inbreed
set.seed(29121983)

founders <- selectInd(firstPop, nInd = n.parents, trait = 1, use = "pheno",
                      gender = "B", selectTop = TRUE, returnPop = TRUE,
                      candidates = NULL, simParam = SP)

############################################################
# simulating 3 generations of rice trad breeding == burn-in
############################################################
cat("Burn-in", "\n")

# intensity of selection
nSelF3 <- 11200
nSelF4 <- 1280
nSelF5 <- 40
nSelF6 <- 24
nSelF7 <- 1

pop.trad <- founders
perform  <- data.frame()

for (i in 1:3) {
  cat("Processing the cycle", i, "\n")

  # Breeding Crosses (Year 1)
  f1 <- randCross(pop = pop.trad, nCrosses = n.crosses, nProgeny = 1, simParam = SP)

  # Single Plant Selection (Year 2)
  SP$setVarE(h2 = h2[1], H2 = H2[1])
  f2 <- self(pop = f1, nProgeny = progenie.size, simParam = SP)
  f2sel <- selectInd(pop = f2, nInd = nSelF3, trait = 1, "pheno", gender = "B",
                     selectTop = TRUE, simParam = SP)

  # Progeny Row Stage 1 (Year 3)
  # NOTE (author quirk, kept faithfully): f3 is selfed from f2, not f2sel.
  SP$setVarE(h2 = h2[2], H2 = H2[2])
  f3 <- self(pop = f2, nProgeny = 1, simParam = SP)
  f3sel <- selectInd(pop = f3, nInd = nSelF4, trait = 1, "pheno", gender = "B",
                     selectTop = TRUE, simParam = SP)

  # Preliminary Yield Test (Year 4)
  SP$setVarE(h2 = h2[3], H2 = H2[3])
  f4 <- self(pop = f3sel, nProgeny = 1, simParam = SP)
  f4sel <- selectInd(pop = f4, nInd = nSelF5, trait = 1, "pheno", gender = "B",
                     selectTop = TRUE, simParam = SP)

  # Advanced Test (URN - Year 5)
  SP$setVarE(h2 = h2[4], H2 = H2[4])
  f5 <- self(pop = f4sel, nProgeny = 1, simParam = SP)
  f5sel <- selectInd(pop = f5, nInd = nSelF6, trait = 1, "pheno", gender = "B",
                     selectTop = TRUE, simParam = SP)

  # Advanced Yield (CA - Years 6-7)
  SP$setVarE(h2 = h2[5], H2 = H2[5])
  f6 <- self(pop = f5sel, nProgeny = 1, simParam = SP)
  f6sel <- selectInd(pop = f6, nInd = nSelF7, trait = 1, "pheno", gender = "B",
                     selectTop = TRUE, simParam = SP)

  # Foundation Increase (Year 8)
  SP$setVarE(h2 = h2[6], H2 = H2[6])
  variety <- self(pop = f6sel, nProgeny = 1, simParam = SP)

  # then, select the best one regardless of the family
  newparents <- f5
  pop.trad   <- newparents

  best_i  <- which.max(variety@gv[, 1])
  perform <- rbind(perform, data.frame(
    population    = as.numeric(meanG(pop.trad)),
    PM_max        = as.numeric(max(pop.trad@gv)),
    PM_min        = as.numeric(min(pop.trad@gv)),
    F2_mean       = as.numeric(meanG(f2)),
    cultivar      = as.numeric(variety@gv[best_i, 1]),
    variety_Pheno = as.numeric(variety@pheno[best_i, 1])))
}

perform

#########################
# creating the first and small TS to be updated - a population of 1152 - 3 chips
#########################
cat("TS", "\n")
# cross everyone
SP$setVarE(h2 = h2[4], H2 = H2[4])
TS0 <- randCross(pop = pop.trad, nCrosses = 30, nProgeny = 40, simParam = SP)[1:1152]

# recombining the offspring
TS00 <- newPop(rawPop = TS0, simParam = SP)

# obtaining full inbred lines by DH tech
TS000  <- makeDH(pop = TS00, nDH = 1, useFemale = TRUE, simParam = SP)
markers <- RRBLUP2(pop = TS000, traits = 1, use = "pheno", snpChip = 1, simParam = SP)

# Evaluate accuracy
TS000 = setEBV(TS000, markers, simParam = SP)
(Ac.GS <- as.numeric(cor(gv(TS000), ebv(TS000))))
capture.output(c(Ac.GS = Ac.GS), file = "GS.accuracies.txt")

# storage the first results
# results C0
resultsC0 <- data.frame(
  method = c("Trad.", "Trad_GS", "Speed Breeding + GS_Trad", "Speed Breeding + GS_F2",
             "Speed Breeding + GS_R_F2 + 25", "Speed Breeding + GS_R_F2 + 50",
             "Speed Breeding + GS_R_F2 + 100", "Speed Breeding + GS_R_F2 + 200",
             "Speed Breeding + GS_R_F2 + 400"),
  rep     = 1,
  cycle   = 0,
  PM      = as.numeric(meanG(pop.trad)),
  PM_max  = as.numeric(max(pop.trad@gv)),
  PM_min  = as.numeric(min(pop.trad@gv)),
  F2_mean = as.numeric(meanG(f2)),
  Va      = as.numeric(varA(pop.trad)),
  Ac      = Ac.GS,
  Variety = perform[3, 5],
  Years   = c(5)
)

# ---- selection intensities for the MAIN schemes -----------------------------
nSelF3 <- 11200
nSelF4 <- 1200
nSelF5 <- 160
nSelF6 <- 40
nSelF7 <- 1

# ---- parallel backend -------------------------------------------------------
nThreads <- 10
cl <- parallel::makeCluster(nThreads)
doParallel::registerDoParallel(cl)
parallel::clusterEvalQ(cl, library(AlphaSimR))
parallel::clusterExport(cl, varlist = c(
  "SP", "pop.trad", "n.crosses", "progenie.size", "cycles",
  "h2", "H2", "nSelF3", "nSelF4", "nSelF5", "nSelF6", "nSelF7"
), envir = environment())


############################################################
# Scheme 1: Traditional Method  (TR_PEM_PSUn) - phenotypic, 5-year cycle
############################################################
cat("Trad.", "\n")

res.Trad <- foreach(rep = r,
                    .packages = "AlphaSimR",
                    .combine = rbind,
                    .errorhandling = "stop") %dopar% {

  cat("Processing Repetition:", rep, "\n")

  pop.base <- pop.trad
  out_rep  <- data.frame()

  for (i in 1:cycles) {
    cat("Processing cycle", i, "Trad.", "\n")

    f1 <- randCross(pop = pop.base, nCrosses = n.crosses, nProgeny = 1, simParam = SP)

    SP$setVarE(h2 = h2[1], H2 = H2[1])
    f2 <- self(pop = f1, nProgeny = progenie.size, simParam = SP)
    f2sel <- selectInd(pop = f2, nInd = nSelF3, trait = 1, "pheno", gender = "B",
                       selectTop = TRUE, simParam = SP)

    SP$setVarE(h2 = h2[2], H2 = H2[2])
    f3 <- self(pop = f2sel, nProgeny = 1, simParam = SP)
    f3sel <- selectInd(pop = f3, nInd = nSelF4, trait = 1, "pheno", gender = "B",
                       selectTop = TRUE, simParam = SP)

    SP$setVarE(h2 = h2[3], H2 = H2[3])
    f4 <- self(pop = f3sel, nProgeny = 1, simParam = SP)
    f4sel <- selectInd(pop = f4, nInd = nSelF5, trait = 1, "pheno", gender = "B",
                       selectTop = TRUE, simParam = SP)

    SP$setVarE(h2 = h2[4], H2 = H2[4])
    f5 <- self(pop = f4sel, nProgeny = 1, simParam = SP)
    f5sel <- selectInd(pop = f5, nInd = nSelF6, trait = 1, "pheno", gender = "B",
                       selectTop = TRUE, simParam = SP)

    Ac.PS <- as.numeric(cor(gv(f5sel), pheno(f5sel)))

    SP$setVarE(h2 = h2[5], H2 = H2[5])
    f6 <- self(pop = f5sel, nProgeny = 1, simParam = SP)
    f6sel <- selectInd(pop = f6, nInd = nSelF7, trait = 1, "pheno", gender = "B",
                       selectTop = TRUE, simParam = SP)

    SP$setVarE(h2 = h2[6], H2 = H2[6])
    variety <- self(pop = f6sel, nProgeny = 1, simParam = SP)

    newparents <- f6
    pop.base   <- newparents

    out_rep <- rbind(out_rep, data.frame(
      method  = "Trad.",
      rep     = rep,
      cycle   = i,
      PM      = as.numeric(meanG(pop.base)),
      PM_max  = as.numeric(max(pop.base@gv)),
      PM_min  = as.numeric(min(pop.base@gv)),
      F2_mean = as.numeric(meanG(f2)),
      Va      = as.numeric(varA(pop.base)),
      Ac      = Ac.PS,
      Variety = as.numeric(gv(variety)),
      Years   = 5
    ))
  }
  out_rep
}
out.Trad <- res.Trad


############################################################
# Scheme 2: Traditional Method + GS  (TR_PEM_GSF3) - GS at F3, 5-year cycle
############################################################
cat("Trad_GS", "\n")

out.Trad_GS <- data.frame()

res.Trad_GS <- foreach(rep = r,
                       .packages = "AlphaSimR",
                       .combine = rbind,
                       .errorhandling = "stop") %dopar% {

  cat("Processing Repetition:", rep, "\n")

  pop.base <- pop.trad
  TS       <- TS000
  popList  <- list(TS)
  snps     <- markers

  out <- data.frame()

  for (i in 1:cycles) {
    cat("Processing cycle", i, "Trad_GS", "\n")

    f1 <- randCross(pop = pop.base, nCrosses = n.crosses, nProgeny = 1, simParam = SP)

    SP$setVarE(h2 = h2[1], H2 = H2[1])
    f2 <- self(pop = f1, nProgeny = progenie.size, simParam = SP)
    f2sel <- selectInd(pop = f2, nInd = nSelF3, trait = 1, "pheno", gender = "B",
                       selectTop = TRUE, simParam = SP)

    SP$setVarE(h2 = h2[2], H2 = H2[2])
    f3 <- self(pop = f2sel, nProgeny = 1, simParam = SP)

    # GS at F3
    f3.gs <- setEBV(pop = f3, solution = snps, value = "bv", simParam = SP)
    f3sel <- selectInd(pop = f3.gs, nInd = nSelF4, trait = 1, "ebv", gender = "B",
                       selectTop = TRUE, simParam = SP)
    Ac.GS <- as.numeric(cor(gv(f3.gs), ebv(f3.gs)))

    SP$setVarE(h2 = h2[3], H2 = H2[3])
    f4 <- self(pop = f3sel, nProgeny = 1, simParam = SP)
    f4sel <- selectInd(pop = f4, nInd = nSelF5, trait = 1, "pheno", gender = "B",
                       selectTop = TRUE, simParam = SP)

    SP$setVarE(h2 = h2[4], H2 = H2[4])
    f5 <- self(pop = f4sel, nProgeny = 1, simParam = SP)
    f5sel <- selectInd(pop = f5, nInd = nSelF6, trait = 1, "pheno", gender = "B",
                       selectTop = TRUE, simParam = SP)

    SP$setVarE(h2 = h2[5], H2 = H2[5])
    f6 <- self(pop = f5sel, nProgeny = 1, simParam = SP)
    f6sel <- selectInd(pop = f6, nInd = nSelF7, trait = 1, "pheno", gender = "B",
                       selectTop = TRUE, simParam = SP)

    SP$setVarE(h2 = h2[6], H2 = H2[6])
    variety <- self(pop = f6sel, nProgeny = 1, simParam = SP)

    #### updating the TS and marker effects
    TSi <- f4
    popList <- c(popList, TSi)
    if (length(popList) <= 3) {
      TS <- mergePops(popList)
    }
    if (length(popList) > 3) {
      TS <- mergePops(popList[(length(popList) - 2):length(popList)])
    }
    snps <- RRBLUP2(pop = TS, traits = 1, use = "pheno", snpChip = 1,
                    simParam = SP, maxIter = 20)

    newparents <- f6
    pop.base   <- newparents

    out <- rbind(out, data.frame(
      method  = "Trad_GS",
      rep     = rep,
      cycle   = i,
      PM      = as.numeric(meanG(pop.base)),
      PM_max  = as.numeric(max(pop.base@gv)),
      PM_min  = as.numeric(min(pop.base@gv)),
      F2_mean = as.numeric(meanG(f2)),
      Va      = as.numeric(varA(pop.base)),
      Ac      = Ac.GS,
      Variety = as.numeric(gv(variety)),
      Years   = 5
    ))
  }
  out
}
out.Trad_GS <- res.Trad_GS


############################################################
# Scheme 3: Speed Breeding + GS_Trad  (SB_SSD_GSF3) - GS at F3, SSD, 3-year cycle
############################################################
cat("Speed Breeding + GS_Trad", "\n")

out.Speed_Breeding_GS_Trad <- data.frame()

res.Speed_Breeding_GS_Trad <- foreach(rep = r,
                                       .packages = "AlphaSimR",
                                       .combine = rbind,
                                       .errorhandling = "stop") %dopar% {

  cat("Processing Repetition:", rep, "\n")

  pop.base <- pop.trad
  TS       <- TS000
  popList  <- list(TS)
  snps     <- markers

  out <- data.frame()

  for (i in 1:cycles) {
    cat("Processing cycle", i, "Speed Breeding + GS_Trad", "\n")

    f1 <- randCross(pop = pop.base, nCrosses = n.crosses, nProgeny = 1, simParam = SP)

    SP$setVarE(h2 = h2[1], H2 = H2[1])
    f2 <- self(pop = f1, nProgeny = progenie.size, simParam = SP)
    f2sel <- selectInd(pop = f2, nInd = nSelF3, trait = 1, "pheno", gender = "B",
                       selectTop = TRUE, simParam = SP)

    SP$setVarE(h2 = h2[2], H2 = H2[2])
    f3 <- self(pop = f2sel, nProgeny = 1, simParam = SP)

    # GS at F3 (hard cut to nSelF6)
    f3.gs <- setEBV(pop = f3, solution = snps, value = "bv", simParam = SP)
    f3sel <- selectInd(pop = f3.gs, nInd = nSelF6, trait = 1, "ebv", gender = "B",
                       selectTop = TRUE, simParam = SP)
    Ac.GS <- as.numeric(cor(gv(f3.gs), ebv(f3.gs)))

    # SSD from F4 to F6
    SP$setVarE(h2 = h2[3], H2 = H2[3])
    f4 <- self(pop = f3sel, nProgeny = 1, simParam = SP)
    SP$setVarE(h2 = h2[4], H2 = H2[4])
    f5 <- self(pop = f4, nProgeny = 1, simParam = SP)
    SP$setVarE(h2 = h2[5], H2 = H2[5])
    f6 <- self(pop = f5, nProgeny = 1, simParam = SP)
    f6sel <- selectInd(pop = f6, nInd = nSelF7, trait = 1, "pheno", gender = "B",
                       selectTop = TRUE, simParam = SP)

    SP$setVarE(h2 = h2[6], H2 = H2[6])
    variety <- self(pop = f6sel, nProgeny = 1, simParam = SP)

    #### updating the TS and marker effects
    TSi <- f4
    popList <- c(popList, TSi)
    if (length(popList) <= 3) {
      TS <- mergePops(popList)
    }
    if (length(popList) > 3) {
      TS <- mergePops(popList[(length(popList) - 2):length(popList)])
    }
    snps <- RRBLUP2(pop = TS, traits = 1, use = "pheno", snpChip = 1,
                    simParam = SP, maxIter = 20)

    newparents <- f6
    pop.base   <- newparents

    out <- rbind(out, data.frame(
      method  = "Speed Breeding + GS_Trad",
      rep     = rep,
      cycle   = i,
      PM      = as.numeric(meanG(pop.base)),
      PM_max  = as.numeric(max(pop.base@gv)),
      PM_min  = as.numeric(min(pop.base@gv)),
      F2_mean = as.numeric(meanG(f2)),
      Va      = as.numeric(varA(pop.base)),
      Ac      = Ac.GS,
      Variety = as.numeric(gv(variety)),
      Years   = 3
    ))
  }
  out
}
out.Speed_Breeding_GS_Trad <- res.Speed_Breeding_GS_Trad


############################################################
# Scheme 4: Speed Breeding + GS_F2  (SB_SSD_GSF2) - GS at F2, no recovery, 2-year
############################################################
cat("Speed Breeding + GS_F2", "\n")

out.Speed_Breeding_GS_F2 <- data.frame()

res.Speed_Breeding_GS_F2 <- foreach(rep = r,
                                     .packages = "AlphaSimR",
                                     .combine = rbind,
                                     .errorhandling = "stop") %dopar% {

  cat("Processing Repetition:", rep, "\n")

  pop.base <- pop.trad
  TS       <- TS000
  popList  <- list(TS)
  snps     <- markers

  out <- data.frame()

  for (i in 1:cycles) {
    cat("Processing cycle", i, "Speed Breeding GS_F2", "\n")

    f1 <- randCross(pop = pop.base, nCrosses = n.crosses, nProgeny = 1, simParam = SP)

    SP$setVarE(h2 = h2[1], H2 = H2[1])
    f2 <- self(pop = f1, nProgeny = progenie.size, simParam = SP)

    # GS at F2
    f2.gs <- setEBV(pop = f2, solution = snps, value = "bv", simParam = SP)
    f2sel <- selectInd(pop = f2.gs, nInd = nSelF6, trait = 1, "ebv", gender = "B",
                       selectTop = TRUE, simParam = SP)
    Ac.GS <- as.numeric(cor(gv(f2.gs), ebv(f2.gs)))

    # SSD F3 until F5
    SP$setVarE(h2 = h2[2], H2 = H2[2])
    f3 <- self(pop = f2sel, nProgeny = 1, simParam = SP)
    SP$setVarE(h2 = h2[3], H2 = H2[3])
    f4 <- self(pop = f3, nProgeny = 1, simParam = SP)
    SP$setVarE(h2 = h2[4], H2 = H2[4])
    f5 <- self(pop = f4, nProgeny = 1, simParam = SP)
    f5sel <- selectInd(pop = f5, nInd = nSelF6, trait = 1, "pheno", gender = "B",
                       selectTop = TRUE, simParam = SP)

    SP$setVarE(h2 = h2[5], H2 = H2[5])
    f6 <- self(pop = f5sel, nProgeny = 1, simParam = SP)
    f6sel <- selectInd(pop = f6, nInd = nSelF7, trait = 1, "pheno", gender = "B",
                       selectTop = TRUE, simParam = SP)

    SP$setVarE(h2 = h2[6], H2 = H2[6])
    variety <- self(pop = f6sel, nProgeny = 1, simParam = SP)

    #### updating the TS and marker effects
    TSi <- f4
    popList <- c(popList, TSi)
    if (length(popList) <= 3) {
      TS <- mergePops(popList)
    }
    if (length(popList) > 3) {
      TS <- mergePops(popList[(length(popList) - 2):length(popList)])
    }
    snps <- RRBLUP2(pop = TS, traits = 1, use = "pheno", snpChip = 1,
                    simParam = SP, maxIter = 20)

    newparents <- f6
    pop.base   <- newparents

    out <- rbind(out, data.frame(
      method  = "Speed Breeding + GS_F2",
      rep     = rep,
      cycle   = i,
      PM      = as.numeric(meanG(pop.base)),
      PM_max  = as.numeric(max(pop.base@gv)),
      PM_min  = as.numeric(min(pop.base@gv)),
      F2_mean = as.numeric(meanG(f2)),
      Va      = as.numeric(varA(pop.base)),
      Ac      = Ac.GS,
      Variety = as.numeric(gv(variety)),
      Years   = 2
    ))
  }
  out
}
out.Speed_Breeding_GS_F2 <- res.Speed_Breeding_GS_F2


############################################################
# Schemes 5-9: Speed Breeding + GS_R_F2  (SB_SSD_GSF2R) - GS at F2 WITH F2/F3
# population-size recovery. Identical to Scheme 4 except f3 is selfed with
# nProgeny = <recovery> to restore population size, and the method label.
# Recovery levels coded by the authors: 400, 200, 100, 50, 25.
############################################################

# Helper to run one recovery variant (keeps the 5 near-identical blocks DRY
# while reproducing the exact original logic).
run_GS_R_F2 <- function(recovery, method_label) {
  foreach(rep = r,
          .packages = "AlphaSimR",
          .combine = rbind,
          .errorhandling = "stop",
          # foreach's automatic export doesn't reach the global env from inside
          # a function, so name the objects the workers need explicitly.
          .export = c("TS000", "markers", "pop.trad", "n.crosses",
                      "progenie.size", "cycles", "h2", "H2",
                      "nSelF3", "nSelF4", "nSelF5", "nSelF6", "nSelF7",
                      "SP", "recovery", "method_label")) %dopar% {

    cat("Processing Repetition:", rep, "\n")

    pop.base <- pop.trad
    TS       <- TS000
    popList  <- list(TS)
    snps     <- markers

    out <- data.frame()

    for (i in 1:cycles) {
      cat("Processing cycle", i, "Speed Breeding GS_R_F2", "\n")

      f1 <- randCross(pop = pop.base, nCrosses = n.crosses, nProgeny = 1, simParam = SP)

      SP$setVarE(h2 = h2[1], H2 = H2[1])
      f2 <- self(pop = f1, nProgeny = progenie.size, simParam = SP)

      # GS at F2
      f2.gs <- setEBV(pop = f2, solution = snps, value = "bv", simParam = SP)
      f2sel <- selectInd(pop = f2.gs, nInd = nSelF6, trait = 1, "ebv", gender = "B",
                         selectTop = TRUE, simParam = SP)
      Ac.GS <- as.numeric(cor(gv(f2.gs), ebv(f2.gs)))

      # Restore the size of F2 and SSD until F5
      SP$setVarE(h2 = h2[2], H2 = H2[2])
      f3 <- self(pop = f2sel, nProgeny = recovery, simParam = SP)
      SP$setVarE(h2 = h2[3], H2 = H2[3])
      f4 <- self(pop = f3, nProgeny = 1, simParam = SP)
      SP$setVarE(h2 = h2[4], H2 = H2[4])
      f5 <- self(pop = f4, nProgeny = 1, simParam = SP)
      f5sel <- selectInd(pop = f5, nInd = nSelF6, trait = 1, "pheno", gender = "B",
                         selectTop = TRUE, simParam = SP)

      SP$setVarE(h2 = h2[5], H2 = H2[5])
      f6 <- self(pop = f5sel, nProgeny = 1, simParam = SP)
      f6sel <- selectInd(pop = f6, nInd = nSelF7, trait = 1, "pheno", gender = "B",
                         selectTop = TRUE, simParam = SP)

      SP$setVarE(h2 = h2[6], H2 = H2[6])
      variety <- self(pop = f6sel, nProgeny = 1, simParam = SP)

      #### updating the TS and marker effects
      TSi <- f4
      popList <- c(popList, TSi)
      if (length(popList) <= 3) {
        TS <- mergePops(popList)
      }
      if (length(popList) > 3) {
        TS <- mergePops(popList[(length(popList) - 2):length(popList)])
      }
      snps <- RRBLUP2(pop = TS, traits = 1, use = "pheno", snpChip = 1,
                      simParam = SP, maxIter = 20)

      newparents <- f6
      pop.base   <- newparents

      out <- rbind(out, data.frame(
        method  = method_label,
        rep     = rep,
        cycle   = i,
        PM      = as.numeric(meanG(pop.base)),
        PM_max  = as.numeric(max(pop.base@gv)),
        PM_min  = as.numeric(min(pop.base@gv)),
        F2_mean = as.numeric(meanG(f2)),
        Va      = as.numeric(varA(pop.base)),
        Ac      = Ac.GS,
        Variety = as.numeric(gv(variety)),
        Years   = 2
      ))
    }
    out
  }
}

cat("Speed Breeding + GS_R_F2", "\n")
out.Speed_Breeding_GS_R_F2_400 <- run_GS_R_F2(400, "Speed Breeding + GS_R_F2 + 400")
out.Speed_Breeding_GS_R_F2_200 <- run_GS_R_F2(200, "Speed Breeding + GS_R_F2 + 200")
out.Speed_Breeding_GS_R_F2_100 <- run_GS_R_F2(100, "Speed Breeding + GS_R_F2 + 100")
out.Speed_Breeding_GS_R_F2_50  <- run_GS_R_F2(50,  "Speed Breeding + GS_R_F2 + 50")
out.Speed_Breeding_GS_R_F2_25  <- run_GS_R_F2(25,  "Speed Breeding + GS_R_F2 + 25")

parallel::stopCluster(cl)

######################## Saving the outputs ########################
cat("saving the output", "\n")

output <- rbind(resultsC0, out.Trad, out.Trad_GS, out.Speed_Breeding_GS_Trad,
                out.Speed_Breeding_GS_F2,
                out.Speed_Breeding_GS_R_F2_25, out.Speed_Breeding_GS_R_F2_50,
                out.Speed_Breeding_GS_R_F2_100, out.Speed_Breeding_GS_R_F2_200,
                out.Speed_Breeding_GS_R_F2_400)

write.table(output, "output_rice_all.txt")

(end.time <- Sys.time())
cat("Total runtime:\n"); print(end.time - start.time)
