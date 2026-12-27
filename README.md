# TOF exome-wide association analysis

Exploratory analysis of the preoperative pulmonary valve annulus Z-score in tetralogy of Fallot (TOF). The scripts audit an archived PLINK 2 additive linear regression and independently refit a restricted set of tests. The phenotype represents a single baseline measurement per patient. The models do not evaluate postoperative growth.

## Aggregate results

| Analysis | Tests | Genomic inflation factor | Bonferroni cutoff |
| --- | ---: | ---: | ---: |
| Original unadjusted analysis | 325,488 | 0.986 | 1.54 × 10⁻⁷ |
| Post hoc sensitivity analysis | 3,628 | 1.092 | 1.38 × 10⁻⁵ |

Each of the two smallest original P values came from just three observations with an exact fit. Neither record met the minimum allele count. No restricted test crossed the Bonferroni cutoff. No reference homozygotes were recorded at the retained sites, and the analysis did not adjust for ancestry, sex or relatedness. These checks cannot establish a genetic association or recover missing genotypes.

## Figures

![Quantile–quantile plots of the original and restricted tests](figures/Figure_R1_QQ.png)

The diagonal shows expected agreement. Shading represents pointwise 95% limits under independent uniform P values. The panels use different axis ranges.

![Manhattan plots across the 22 autosomes, using GRCh38 coordinates](figures/Figure_R2_Manhattan.png)

Dashed horizontal lines indicate 0.05 divided by each panel's test count. In both figures, orange circles mark three-observation results below the original cutoff. The diamond marks the remaining result below that cutoff.

## Reproduction with authorized data

The repository contains code and aggregate plots only. The study-specific scripts check expected sample counts, variant order and allele coding. They require the private study files listed below. Keep inputs and generated tables outside the repository.

| Directory | Required files |
| --- | --- |
| PLINK | `plink_vcffiltered.bed`, `plink_vcffiltered.bim`, `plink_vcffiltered.fam`, `plink_vcffiltered_wPhen.psam`, `plink_vcffiltered_wPhen.pvar`, `filtered_nopca.zscore.glm.linear` |
| Clinical | `Phenotype.txt`, `TOF_local.csv`, `TOF_zcores.csv` |

Set `PLINK_DIR`, `CLINICAL_DIR` and `OUTPUT_DIR` to the corresponding private directories. Run from the repository root in a Python 3.10 environment with assertions enabled.

```bash
python3 -m pip install numpy==1.26.4 pandas==2.3.3 scipy==1.15.3 matplotlib==3.10.1 Pillow==9.0.1
python3 scripts/reproduce.py "$PLINK_DIR" "$CLINICAL_DIR" "$OUTPUT_DIR"
python3 scripts/refit.py "$PLINK_DIR" "$CLINICAL_DIR" "$OUTPUT_DIR"
```

- [reproduce.py](scripts/reproduce.py) checks phenotype matching, genotype counts, selected regression coefficients and the sensitivity of kinship estimates to missing calls. It writes diagnostic tables and calls [figures.py](scripts/figures.py) to export 300 dpi PNG and TIFF figures.
- [refit.py](scripts/refit.py) selects unique PASS sites with at least 95% completeness, minor allele frequency ≥5% and at least ten minor allele copies. It excludes constant dosages, fits an intercept and alternate-allele dosage using observed genotypes, and checks estimates against PLINK after aligning effect alleles.

Kinship estimates are diagnostic only. The implementation uses the [between-family KING-robust estimator, equation 11](https://pmc.ncbi.nlm.nih.gov/articles/PMC3025716/). See also the [PLINK 2 association model documentation](https://www.cog-genomics.org/plink/2.0/assoc).
