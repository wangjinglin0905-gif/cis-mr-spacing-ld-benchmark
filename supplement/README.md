# Reproducing the MRM instrument-selection benchmark

## Start with the reported data

From the root of the extracted Additional file 1, run the following with Python 3.11 or later. The first command needs only the standard library. It recomputes every matched-benchmark slope, independence-model SE and reference-propagated SE from the shipped summary coefficients, retained alleles and signed correlations. The second requires NumPy and rebuilds the summary and contrast tables.

```powershell
python analysis/07_replay_aggregates.py supplement
python analysis/03_summarize.py
```

The primary design is fixed in `../01_analysis_plan.md`; its hash and the frozen sample hash are recorded in `run_identity.json`. The 352 sampled probes and historical panel have separate cohort labels in all output tables. The three diagnostic strata of the paper are the historical case, the outcome-blind blood replay, and the new paired cortical benchmark. The 10-Mb follow-up and the nested Finnish covariance check were added after inspection of the primary results.

## Table dictionary

| Files | Unit and use |
|---|---|
| probes.tsv, attrition.tsv | One sampled or indexed probe per row. Center is GRCh37 bp. Successive counts refer to gene–variant records, including candidate sets with no eligible variants. |
| aligned_candidates.tsv.gz | One probe–SNP record after harmonization to all four outcomes. The GRCh37 coordinate is bp, the cortical effect and SE are bx and sx, p is the printed SMR exposure P, and ea/oa are effect/other alleles. The EUR effect-allele frequency is eur_eaf. Columns ending in _b and _s are aligned disease log odds and SEs per effect allele. The first-order slopes use the original cortical expression-effect scale. |
| instruments.tsv | One retained rsID per probe, strategy and acceptance rank. Coordinates are GRCh37. Lead, last, all and ld correspond to lead only, last accepted position, every accepted position and native PLINK clumping. |
| signed_ld.tsv.gz | One pair in the union of selected instruments within a probe, oriented to the listed effect alleles. The diagonal is one. Values are dosage correlations. They are used for covariance propagation; they do not replace the PLINK selection algorithm. |
| estimates.tsv | One probe–endpoint–strategy estimate. theta is the log odds slope. se_ind and se_ref are the two SEs of that same slope. se_ratio is se_ref/se_ind. gaussian_coverage is a conditional analytic quantity. Blank maximum r² indicates that there was no pair. |
| contrasts.tsv | One probe–endpoint comparison. Absolute slope difference for clumping versus strict spacing is divided by the lead-only SE. The comparison is paired and descriptive. |
| summary.json | Counts and summaries by new/case stratum. Five-element arrays give minimum, 25th percentile, median, 75th percentile and maximum. |
| population_check.tsv, independent_checks.json | Independent genotype decoding and slope/SE checks. The Finnish SE is blank when at least one fixed instrument becomes monomorphic. Finnish participants are nested in the European reference. |
| clump_pair_diagnostic.tsv, window_check.tsv | Distances and unwindowed dosage r² for primary clump pairs; post hoc native clumping at 10 Mb for every estimable probe. An empty maximum r² is expected for a single index. |
| input_fingerprints.tsv, run_identity.json | Full local hashes of the 66 BrainMeta inputs, four FinnGen files, LD trio, executables, design and probe list. FinnGen object MD5s are checked separately. |
| Figure1_selection.png, Figure1_selection.pdf | Raster and vector versions of the figure; drawn from contrasts.tsv and estimates.tsv. |
| historical/ | Historical blood replay, case-study results, original plan, scripts and source identification. |
| native_clump_membership.tsv.gz | One candidate assignment per window and probe, transcribed from each original PLINK .clumped report. is_index = 1 denotes an index. No individual genotypes are included. |
| outcome_manifest.tsv | Four phenotype codes, release-specific case and control counts, and exact FinnGen R12 source objects. |

## Repeat from source

Use a fresh work directory for intermediates. The analysis scripts resolve their result directory relative to their own location. `MRM_WORK` can be set to an absolute writable location. The bundled data are sufficient for the aggregate replay above. To rebuild the common candidate frame and native clumps, the following specific inputs are needed.

- BrainMeta cortical cis-eQTL v2 has 22 sets of BESD, ESI and EPI files. Place the existing files under `MRM_DATA/BrainMeta_cis_eqtl_summary/` using the release filenames. SMR 1.3.1 queries the published tables. [BrainMeta and SMR release page](https://yanglab.westlake.edu.cn/software/smr/index.html) · [BrainMeta publication](https://doi.org/10.1038/s41588-022-01154-4)
- Use the four FinnGen R12 release files in `MRM_DATA`. The local aliases are g6_migraine.gz, f5_depressio.gz, koa.gz and ra.gz. Map them respectively to G6_MIGRAINE, F5_DEPRESSIO, M13_ARTHROSIS_KNEE and M13_RHEUMA. Exact objects and published MD5s are in `historical/source_objects.json`. [FinnGen data access](https://www.finngen.fi/en/access_results)
- Set `MRM_REF` to the common prefix of the European PLINK BED/BIM/FAM files and `MRM_PLINK` and `MRM_SMR` to the two executables. Native PLINK v1.90b7.1, 64-bit (18 October 2023), supplied the index sets. The local panel contains 1,836,406 markers in 503 founders. All 503 identifiers were verified against the phase 3 release. The exact original producer of the prefiltered marker binary has not been independently established; matching all three hashes is necessary for a byte-identical raw-input rerun. The shipped aggregate route reproduces the reported slopes and SEs without this binary. [PLINK clumping](https://www.cog-genomics.org/plink/1.9/postproc#clump) · [IGSR phase 3](https://www.internationalgenome.org/data-portal/data-collection/phase3)
- Set `MRM_SAMPLE_MAP` to the official sample-to-population table. Its SHA-256 is recorded in `independent_checks.json`. The local public data library registered the file as `Phase3_20130502_sample_panel`. [Public phase 3 sample table](https://1000genomes.s3.amazonaws.com/release/20130502/integrated_call_samples_v3.20130502.ALL.panel)

```powershell
python analysis/01_extract.py sample
python analysis/01_extract.py exposure
python analysis/01_extract.py outcomes
python analysis/02_benchmark.py
python analysis/03_summarize.py
python analysis/04_verify.py
python analysis/06_window_check.py
python analysis/07_replay_aggregates.py supplement
Rscript analysis/05_figure.R supplement
```

The sample step writes a fresh local timing record. The distributed copy records the original design lock. No new study participant was recruited and the shared supplement contains no individual genotypes. The supplement is self-contained for replaying the matched estimates.
