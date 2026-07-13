# =============================================================================
# parameters.R
# Global parameters for the rice speed-breeding + genomic-selection simulation
# Transcribed verbatim from the authors' Script.pdf (Viana, DoVale & Fritsche-Neto,
# Plant Breeding 2026). Values confirmed from pages 1-5 of the original script.
# =============================================================================

# ---- Core genetic architecture ----------------------------------------------
nQTL          <- 360      # total QTL (30 per chromosome x 12 chromosomes)
add           <- 0.22     # mean degree of dominance (meanDD in addTraitAD)
segSites      <- 1644     # total segregating sites
chip.size.1   <- 540      # SNP chip size (markers)
replicates    <- 100      # Monte-Carlo replicates per scheme
r             <- 1:replicates
cycles        <- 10       # breeding cycles simulated per replicate

# ---- Heritability by breeding stage (narrow-sense h2 and broad-sense H2) -----
#            F2     F3     F4     F5     F6     F7
h2 <- c(0.03,  0.15,  0.40,  0.60,  0.70,  0.80)
H2 <- c(0.06,  0.20,  0.45,  0.63,  0.72,  0.81)

# ---- Crossing block ----------------------------------------------------------
n.parents     <- 40       # parents per cycle
n.crosses     <- 160      # crosses per cycle
progenie.size <- 100      # progeny per cross at F2

# ---- Founder genome (MaCS coalescent) ---------------------------------------
# set.seed(08112016) before runMacs; set.seed(29121983) before founder selection
FOUNDER_SEED  <- 08112016
FOUNDER_NIND  <- 1000
FOUNDER_NCHR  <- 12
FOUNDER_PLOIDY <- 2L
FOUNDER_SPECIES <- "GENERIC"

# ---- Selection intensities: BURN-IN (3 pedigree cycles) ----------------------
BURNIN_nSelF3 <- 11200
BURNIN_nSelF4 <- 1280
BURNIN_nSelF5 <- 40
BURNIN_nSelF6 <- 24
BURNIN_nSelF7 <- 1

# ---- Selection intensities: MAIN SCHEMES ------------------------------------
nSelF3 <- 11200
nSelF4 <- 1200
nSelF5 <- 160
nSelF6 <- 40
nSelF7 <- 1

# ---- Training set (initial) --------------------------------------------------
TS_nCrosses   <- 30       # crosses to build initial TS
TS_nProgeny   <- 40       # progeny per cross
TS_size       <- 1152     # final TS size (30 x 40, truncated to 1152)

# ---- Parallelization ---------------------------------------------------------
nThreads      <- 10

# ---- Scheme labels (9 total: 5 in main paper + 4 recovery-proportion variants)
scheme_labels <- c(
  "Trad.",                          # TR_PEM_PSUn  (phenotypic only)
  "Trad_GS",                        # TR_PEM_GSF3  (GS at F3)
  "Speed Breeding + GS_Trad",       # SB_SSD_GSF3  (GS at F3)
  "Speed Breeding + GS_F2",         # SB_SSD_GSF2  (GS at F2, no recovery)
  "Speed Breeding + GS_R_F2 + 25",  # SB_SSD_GSF2R sensitivity: 25% recovery
  "Speed Breeding + GS_R_F2 + 50",  # 50% recovery
  "Speed Breeding + GS_R_F2 + 100", # 100% recovery (baseline GSF2R)
  "Speed Breeding + GS_R_F2 + 200", # 200% recovery
  "Speed Breeding + GS_R_F2 + 400"  # 400% recovery
)
