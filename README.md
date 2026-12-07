# Instrument selection and precision in cis-Mendelian randomization

Physical distance and linkage disequilibrium in cis-Mendelian randomization: an empirical comparison of instrument selection and precision

Jinglin Wang, Lu Han, Fei Li, Zaili Yang, Zhifeng Ma and Qian Yang.

Version 1.0.0. [Archived release](https://doi.org/10.5281/zenodo.24911081) · [GitHub release](https://github.com/wangjinglin0905-gif/cis-mr-spacing-ld-benchmark/releases/tag/v1.0.0).

The data, scripts and documentation in this archive accompany the empirical comparison of physical spacing and linkage disequilibrium clumping. The original analysis was conducted on 6 December 2026. This archive includes the native clump assignments and the supporting results underlying the main tables and figure.

From this directory, with Python 3.11 or later, run:

```
python analysis/07_replay_aggregates.py supplement
```

This command needs the Python standard library. It reconstructs 5,392 strategy-specific slopes and both standard errors for each slope: 5,200 in the sampled cortical stratum and 192 in the matched historical stratum. For the data dictionary, source-data routes, and additional commands see [Reproduction details](supplement/README.md). See [historical analysis](supplement/historical/README.md) for the earlier case and blood replay. The file SHA256SUMS.txt identifies each archive member except the manifest itself.

The reported European panel has 503 verified phase 3 participants and 1,836,406 markers. The producer and filtering of that marker set could not be confirmed. The supplied native output documents which candidates were assigned to which index at each radius. An independent genotype-level reconstruction of the original selection requires access to the corresponding genotypes.

The R12 release-specific metadata were checked against the [FinnGen R12 manifest](https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_manifest.tsv). PLINK clumping uses haplotype-frequency estimates as described in the [PLINK manual](https://www.cog-genomics.org/plink/1.9/postproc#clump).

The two original, dated design documents are preserved verbatim to retain their recorded hashes. The version string in the sampling prefix is part of the selection algorithm. The historical case scripts document the original implementation, including its spacing error. See [rights and attribution](RIGHTS.md).
