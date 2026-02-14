# config/config_public.R
# Public, data-safe configuration for the ITS + Fusarium pipeline
# Edit these values for your local environment; do NOT commit private paths.

cfg <- list(
  seed = 123,
  paths = list(
    # Input paths (set these locally)
    its_seqtab_rds = "PATH/TO/ITS_seqtab_vsearch_nochim.rds",    # samples x ASVs (counts); rownames = SampleID
    its_taxa_rds   = "PATH/TO/ITS_taxa_unite.rds",               # ASVs x ranks; rownames = ASV IDs matching seqtab colnames
    toxin_xlsx     = "PATH/TO/toxin_metadata.xlsx",              # must contain SampleID, Location, Treatment, toxin columns

    # Optional FASTQ processing (if you want to include DADA2 steps)
    fastq_dir      = "PATH/TO/fastq/",
    unite_db_fasta = "PATH/TO/UNITE_release.fasta",              # e.g., UNITE release used for ITS taxonomy
    out_dir        = "outputs"                                   # all outputs written here
  ),
  design = list(
    sites_keep = c("Backweston","Limavady"),  # sites used for treated vs untreated contrasts
    id_col = "SampleID",
    location_col = "Location",
    treatment_col = "Treatment",
    toxins = c("deoxynivalenol","zearalenone","T2+HT2","beauvericin","enniatins")
  ),
  transforms = list(
    clr_pseudocount = 1,
    hellinger_pseudocount = 1e-6
  ),
  stats = list(
    permanova_perm = 999,
    ellipse_level_pca = 0.68,
    ellipse_level_pcoa = 0.68,
    wilcox_exact = FALSE
  ),
  network = list(
    core_topN = 20,
    rho_threshold = 0.40
  ),
  blast = list(
    pident_min = 99  # % identity cutoff for "high confidence" Fusarium species assignments
  ),
  dada2 = list(
    truncLen = c(240,200),
    maxN = 0,
    maxEE = c(2,2),
    truncQ = 2,
    minOverlap = 12,
    chimera_method = "consensus"
  )
)
