# DMD final article companion repository

This repository is a curated subset of the larger DMD analysis workspace. It contains only files connected to the final article version located in the source project under `article/Dóra Review/Final`, plus the finalized supplementary package and the analysis scripts/processed objects used to generate or validate the final figures and tables.

## Main contents

- `article/Dóra Review/Final/`: final manuscript-with-figures DOCX and final figure PNGs.
- `article/Dóra Review/BALÁZSNAK - Supplementary Fileok/`: finalized supplementary results, legends, tables, data files, and combined supplementary PDF.
- `Final Figures/`: final composed figure panels and selected plot objects used by `_Final Figuers.new.Rmd`.
- `DMD_WGS_kraken2_standard/`: selected processed WGS taxonomic, PERMANOVA, MaAsLin2, and host-effect outputs used in the final article.
- `DMD_16S_lenfilt.vs.WGS_kraken2_standard.mean/`: selected processed cross-platform comparison objects used for final figure assembly.
- `DMD_megahit_SQM_R1.2_KEGG/`: selected functional-profiling outputs; very large RDS objects are excluded from normal GitHub tracking.
- `DMD_16S_PICRUST2_VS_WGS_Comparison/`: final PICRUSt2-vs-mWGS benchmarking summary files and figure output.
- Root `*.R` and `*.Rmd` files: analysis notebooks and helper functions retained for provenance/reuse.

## Reproducibility notes

The scripts are copied from the working analysis project and keep their original relative paths where practical. Run notebooks from the repository root. Some notebooks also reference local helper libraries such as `C:/GitHub/Rlyeh/R` and `C:/GitHub/minitax/R`; these external helper repositories are not bundled here.

Large raw sequencing data, database folders, full intermediate pipeline outputs, and archive files are intentionally excluded. The final supplementary TSV/XLSX files are included and should be treated as the authoritative compact data release for the article.

## Large files not included

See `EXCLUDED_LARGE_FILES.tsv`. In particular, `DMD_megahit_SQM_R1.2_KEGG/Fig6_pathway.rds` is larger than GitHub's normal 100 MB file limit and was not copied. If exact regeneration of the final functional plot object is required, store that file with Git LFS or deposit it externally.

