# Historical target panel and blood replay

This directory contains the historical results for the motivating case and blood replay. The primary matched cortical benchmark and its instructions are one directory above.

## Blood replay

The October 2018 initial eQTLGen significant cis-eQTL release was queried without disease outcomes. The archived release is identified in source_identity.json and run.json. The current eQTLGen page describes later updates. [eQTLGen releases](https://www.eqtlgen.org/cis-eqtls.html)

The analysis specification is original_blood_plan.md. The 15,804 nonpanel genes each have two ranking records in nonpanel_genes.tsv. The main and chromosome-specific counts are in summary.tsv and chromosomes.tsv. independent_check.json records an independent comparison with the source. ranking_diagnostic.json documents the post hoc investigation of ties.

To reproduce the blood replay from the root of the extracted supplement using the original compressed input and a new result directory, run the following commands. Set the example input and result paths for your machine.

```powershell
python supplement/historical/replay.py C:/mr_work/eqtl_sig.gz work/blood_replay supplement/historical/original_blood_plan.md
python supplement/historical/check_replay.py C:/mr_work/eqtl_sig.gz work/blood_replay
python supplement/historical/ranking_diagnostic.py C:/mr_work/eqtl_sig.gz work/blood_replay
```

## Original case and literature context

target_coverage.tsv and compound_target_links.tsv document the historical panel. selected_variants.tsv gives instruments and coefficients. spacing_and_lead_56_tests.tsv has 56 gene–outcome comparisons for each of three rules. CYP2D6_window_diagnostic.tsv compares window sizes and the lead variant. The case/mr directory holds the cortical extract and the scripts used to define the original rule. In a fresh working directory, run recheck.py with absolute paths to case and to the folder containing the four FinnGen R12 files. Its results are written to outputs/evidence beneath that working directory. source_objects.json records the release IDs and the four matching object checksums.

