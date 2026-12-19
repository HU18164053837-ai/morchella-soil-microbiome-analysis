# Computational reinforcement materials (v5.4)

This archive supplements the frozen v5.3 processed-data analysis and v5.3.1 visualization release. It includes four final figures (PDF, editable SVG and 600 dpi TIFF), captions, manuscript-cited TSVs, supporting outputs, and Python analysis and plotting scripts.

## Supplementary note file locations

- Note S2: [competitive BLAST results](../v5.3/Competitive_BLAST_129487572/).
- Note S3 core: [frozen permutation and taxon tables](Core_Note_S3/).
- Note S3 reinforcement: TSVs in this directory.

## Reproduction

Use a working copy of the repository and install requirements.txt using Python 3.12.16. From this directory run python figures.py to regenerate the four figures from supplied tables. Run python modules1_2_null.py ait, python modules1_2_null.py dm, python module3_benchmark.py, python module4_diversity.py, python module6_coupling.py, and python module7_soil.py to reproduce the corresponding numerical analyses using sibling v5.3 and v5.3.1 inputs. Processed soil input and units are supplied. The original laboratory workbook is part of the author archive.

For module5_guilds.py, download [FungalTraits Supplementary Table S1](https://static-content.springer.com/esm/art%3A10.1007%2Fs13225-020-00466-2/MediaObjects/13225_2020_466_MOESM4_ESM.xlsx) into this directory as FungalTraits_Polme2020_TableS1.xlsx and check its SHA-256 against Input_Audit.tsv. The [pinned GloBI transcription](https://github.com/globalbioticinteractions/fungaltraits/blob/edac5137e67e2a30b0ae18881248bcd14cf78f0a/polme2020-s1-fungal-traits-genera.csv) is used in the original-workbook audit. Original audit scripts and report builder require access to the author archive (MORCHELLA_SOIL_WORKBOOK and MORCHELLA_AUDIT_ROOT). Obtain FungalTraits from upstream under its own terms.

Verify SHA256SUMS.txt before executing scripts that regenerate tables or figures. The original 21 reinforcement files retain their contents.

Greenhouse stage and sequencing run remain confounded. The nine matched positions are nested in three greenhouses. Public cohorts lack verified cross-stage pairing. The empirically calibrated DM model and synthetic benchmark describe the limits of the two references. Reproducibility uses processed input matrices. The v5.3 licensing scope applies to author-controlled content and upstream data.
