# Differential Gene Expression after Olive Oil and PUFA Intake

Identifying genes and pathways affected by extra virgin olive oil (EVOO) and polyunsaturated fatty acids (PUFA), using public microarray data.

M.Sc. thesis project by **Pankaj Kumar**, Systems Biology and Bioinformatics, Panjab University, Chandigarh (2020–2022). Supervisor: Dr. Ashok Kumar.

## Data

| GEO series | Organism | Samples | Comparison |
|---|---|---|---|
| [GSE84591](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84591) | Human | Blood cells (PBMCs) from 12 metabolic syndrome patients, before and after EVOO intake | After vs before |
| [GSE83543](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE83543) | Mouse | Brain tissue, 5 mice per diet: n-3 PUFA enriched (ERD), balanced (BLD), standard (STD) | ERD vs STD, BLD vs STD |

## Workflow

1. Download expression data from GEO (`GEOquery`)
2. Find differentially expressed genes (`limma`) and take the top 250 for each comparison
3. Convert mouse gene symbols to human with [DAVID](https://david.ncifcrf.gov/)
4. Find genes shared between the datasets with [InteractiVenn](http://www.interactivenn.net/)
5. Run pathway analysis on the shared genes with [Reactome](https://reactome.org/)

Steps 3 to 5 were done on the tools' websites.

## Usage

```bash
Rscript scripts/install_packages.R
Rscript scripts/differential_expression.R
```

Tables and plots are written to `output/`.

## Results

Three genes were shared between the mouse and human top-250 lists:

| Gene | Found in | Top Reactome pathway |
|---|---|---|
| RABEPK | BLD vs STD, ERD vs STD, human | Retrograde transport at the Trans-Golgi-Network |
| RYBP | BLD vs STD, human | Transcriptional Regulation by E2F6 |
| PA2G4 | BLD vs STD, human | Neutrophil degranulation |

![Venn diagram of genes shared between the comparisons](figures/venn_common_genes.png)

Volcano plots: [BLD vs STD](figures/volcano_GSE83543_BLD_vs_STD.png), [ERD vs STD](figures/volcano_GSE83543_ERD_vs_STD.png), [human](figures/volcano_GSE84591.png)

### Limitations

- The top-250 lists are ranked by p-value. Many of the listed genes do not pass an adjusted p-value of 0.05, and fold changes are modest (|log2FC| below 1 in the tables here).
- Pathway analysis used only three genes. The lowest pathway FDR was 0.0504, so the pathways are leads to follow up, not confirmed effects.
- The human samples are paired, but the analysis treats them as independent groups.

## Repository layout

```
scripts/differential_expression.R   Analysis script for both datasets
scripts/install_packages.R          Installs the required R packages
scripts/thesis_annexure_code.R      Original R code from the thesis annexure
results/                            Top 20 up and down genes per comparison, and Reactome pathways
figures/                            Figures from the thesis
docs/                               Full thesis (PDF)
```

`differential_expression.R` is a cleaned-up version of the annexure code. The annexure covers GSE84591 only, so the GSE83543 part was written from the methods described in the thesis. The results above are from the thesis and have not been regenerated with this script.
