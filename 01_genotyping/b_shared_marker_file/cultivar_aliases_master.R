# ============================================================
# MASTER CULTIVAR ALIAS TABLE
# Built from Margaret's authoritative selection-code / variety-
# name pairs. Use THIS everywhere a cultivar_aliases vector is
# needed (build_master_phenotype.R, the GWAS trial scripts, the
# .qmd documents) -- do not maintain separate copies, which is
# exactly how the PrimeArkHorizon/APF-268 duplicate bug happened.
#
# Canonical name = the "A-"/"APF-" selection code, since PF-status
# classification logic (startsWith(NAME, "APF") etc.) depends on it.
# Applied via dplyr::recode() as an EXACT match on cleaned NAME
# values, BEFORE any aggregation -- always apply before grouping,
# never after, to avoid creating duplicate-NAME rows.
# ============================================================

cultivar_aliases <- c(
  # -- Named cultivars with a distinct selection code --
  "Comanche"            = "A-527",
  "Cherokee"            = "A-531",
  "Cheyenne"            = "A-544",
  "Shawnee"             = "A-730",
  "Choctaw"             = "A-876",
  "Navaho"              = "A-1172T",
  "Kiowa"               = "A-1380",
  "Arapaho"             = "A-1536T",
  "Chickasaw"           = "A-1647",
  "Apache"              = "A-1798T",
  "Ouachita"            = "A-1905T",
  "Natchez"             = "A-2241T",
  "Stella"              = "A-2312",
  "Osage"               = "A-2362T",
  "Caddo"               = "A-2428T",
  "Ponca"               = "A-2538T",
  "Sweet-Ark Immaculate"= "A-2718T",
  "Sweet Ark Immaculate"= "A-2718T",   # spacing variant, just in case
  "Immaculate"          = "A-2718T",   # shortened form seen in raw data
  "Superlicious"        = "A-2500TN",

  # -- APF-series cultivars (dual/alternate names preserved) --
  "Prime Jan"           = "APF-8",
  "Prime-Jan"           = "APF-8",
  "Prime Jim"           = "APF-12",
  "Prime-Jim"           = "APF-12",
  "Black Magic"         = "APF-77",
  "APF-122/Madeline"    = "APF-122",
  "Madeline"            = "APF-122",
  "Sharon's Delight"    = "APF-132",
  "Prime-Ark Freedom"   = "APF-153T",
  "PrimeArkFreedom"     = "APF-153T",
  "Prime-Ark Traveler"  = "APF-190T",
  "PrimeArkTraveler"    = "APF-190T",
  "Stark Black Gem"     = "APF-205T",
  "APF-236T/Baby Cakes" = "APF-236TN",
  "Baby Cakes"          = "APF-236TN",
  "BabyCakes"           = "APF-236TN",
  "Licensed - Ozeki Black" = "APF-238T",
  "Ozeki Black"         = "APF-238T",
  "Prime-Ark Horizon"   = "APF-268",
  "PrimeArkHorizon"     = "APF-268"

  # -- NOT aliased on purpose (no selection code exists; these
  #    already appear under one consistent name in both datasets):
  #    Lochness, Celestial (ORUS 4670-1), Eclipse (ORUS 2816-4),
  #    Galaxy (ORUS 2711-1), Thunderhead (ORUS 4999-2),
  #    Twilight (ORUS 4370-1), Tupy, Von
)

cat("[ALIAS TABLE] Loaded", length(cultivar_aliases), "cultivar name mappings.\n")
