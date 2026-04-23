# Example analysis scripts

This folder contains path-sanitized example scripts for the main statistical
analyses. Inputs are represented with generic placeholders under `data/`, and
outputs are written under `results/`.

## Workflow

- `R/01_roi_association_models.R` fits ROI-wise association models between
  inflammatory markers and cortical phenotypes, using standardized variables,
  heteroskedasticity-consistent standard errors and multiple-testing summaries.

- `python/02_ahba_pls_modeling.py` aligns a cortical association map with
  AHBA regional gene-expression data, fits the PLS model, evaluates spatial
  significance with spin permutations and exports bootstrap gene-weight
  statistics.

- `python/03_pls_gene_list_export.py` exports PLS1 positive and negative gene
  lists using the manuscript threshold of `|Z| > 3` and BH-FDR-corrected
  `P < 0.01`.

- `R/04_cell_layer_enrichment.R` tests cell-type and cortical-layer marker
  enrichment with a restricted gene background, 5,000 permutations, one-sided
  empirical enrichment `P` values and BH correction within each panel.

- `python/05_spin_permutation_similarity.py` computes spatially corrected
  similarity between cortical maps using precomputed spin permutations.

- `R/06_sem_path_models.R` fits observed-variable structural equation models
  for PRS, inflammation, cortical index, cognition and mental-health burden,
  using robust estimation and bootstrap indirect-effect intervals.

- `shell/07_gwas_prs_commands.sh` provides placeholder PLINK2 and PRSice-2
  commands for genome-wide association testing and polygenic score construction.

- `python/08_surface_atlas_alignment.py` parses FreeSurfer annotation and
  surface geometry files, extracts parcel centroids, builds centroid-distance
  matrices and harmonizes atlas labels.

- `python/09_pet_receptor_surface_mapping.py` maps group-level PET
  receptor/transporter images to fsaverage parcels and runs spin-based
  inference, BH-FDR correction, multivariable regression, distance-dependent
  cross-validation and dominance analysis.

## Configuration

Shared thresholds and analysis settings are stored in
`config/example_config.yml`, including the primary Desikan-Killiany atlas,
the a2009s sensitivity atlas, CRP exclusion threshold, PLS threshold, spin and
gene-set permutation counts, bootstrap count and PRS `P`-value thresholds.

## Inputs

The scripts assume analysis-ready tables with harmonized participant or region
identifiers. Example paths are placeholders only. Expected inputs include
regional cortical association tables, AHBA expression matrices, marker-gene
tables, precomputed spin indices, FreeSurfer fsaverage resources, group-level
PET receptor/transporter maps, GWAS summary-statistic inputs and covariate
tables for the statistical models.

## Privacy

No participant-level data, local usernames, private directory names or raw
data file names are included.
