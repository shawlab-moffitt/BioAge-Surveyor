# BioAge-Surveyor

The AI version of PATH-SURVEYOR: a browser version of the [PATH-SURVEYOR interactive app](https://github.com/shawlab-moffitt/PATH-SURVEYOR-Suite/tree/main/2-PATH-SURVEYOR-Interactive-App). Pathway survival analysis with no R, no server and no installation. Uploaded data stays in the browser tab.

Open `index.html`, or serve the folder with GitHub Pages. Keep `data/` beside `index.html`.

## Input

| File | Format |
| --- | --- |
| Expression matrix | Tab or comma separated, plain, `.gz` or `.zip`. Gene symbols in the first column, one column per sample |
| Clinical table | One row per sample with a survival time and a 0/1 event |
| Parameter file (optional) | The same two-column file the Shiny app uses. Columns are detected without it |

### From web addresses

Under Data, give the addresses of the three files, or open the page with them in its link. The parameter names are the same as in the Shiny app:

`index.html?expr=<url>&meta=<url>&param=<url>&proj=<name>&feature=<column>&subfeature=<value>`

GitHub file pages, raw GitHub files, files in the same site as the page, and public Google Sheets work. Other servers must send CORS headers that allow web pages to read their files, and the address must be https.

### Public cohorts

Under Data, search cBioPortal for cohorts that have both expression and survival (121 in December 2026, including TCGA and the iAtlas checkpoint cohorts). One sample is kept per patient, primary tumor first. `index.html?study=<cBioPortal study id>` opens one directly.

## The chat

The chat beside the page can run every analysis here, find and load cohorts, and search papers (Europe PMC), genes (MyGene.info), interactions (STRING), drugs (Open Targets) and trials (ClinicalTrials.gov). It shares its code with EASY-highlite. It opens on the right in windows of at least 760 pixels and at the bottom in smaller ones; a button moves it.

It needs a model. OpenAI is preset (`gpt-6-luna`), so only an API key is needed. Claude or a local OpenAI-compatible server also works. The key stays in the tab's memory and is never stored.

The model receives the cohort name, clinical column and group names with counts, gene and pathway names, and summary statistics. The expression matrix, patient rows and sample names are never sent. "What was sent and run" under each answer shows everything. Answers can be wrong.

## What it does

- Scores: ssGSEA, GSVA, combined z-score, PLAGE, single gene, gene ratio, gene set difference, any numeric clinical column, RNA age
- Cell types: ESTIMATE stromal, immune and purity scores, and ten MCP-counter populations, each tested against survival
- Purity adjustment of expression for tumor signal, or for immune and stromal signal
- Splits: median, quartiles, optimal cut, top and bottom, percentile
- Kaplan-Meier curves with risk table, log-rank test, Cox models, proportional hazards check
- Joint, interaction, one-at-a-time and subgroup models with forest plots and residuals
- Ranking of every pathway in a collection by hazard ratio, with adjusted p-values
- Box plots, heatmaps and scatter plots. Figures save as SVG or PNG, tables as TSV

## RNA age by tissue

The RNA age by tissue tab runs all 27 RNAAgeCalc models (26 tissues and all tissues) on the loaded patients. It shows a table of how strongly each RNA age follows recorded age (Pearson r with interval, Spearman r, p and adjusted p) and its association with survival, then a survival curve and a scatter plot for every model. Recorded age is the reference: its median and survival result sit at the top of the table, and its curve comes first. It can also be chosen under Test survival against. The best of 27 models looks better than it is, so choose the tissue from the biology.

## RNA age

Uses the trained models of RNAAgeCalc for 26 tissues and all tissues combined. Test RNA age or age acceleration against survival, or keep it as a clinical variable and adjust a pathway model for it. The models were trained on normal GTEx tissue and expect FPKM. The page shows how well RNA age tracks recorded age in the loaded cohort; check that before interpreting it.

## Purity adjustment and ssGSEA

Adjustment divides every gene in a patient by one number. ssGSEA uses only the order of genes within a patient, so its scores do not change. This is also true of the Shiny app. Use GSVA, z-score, PLAGE or a single gene to see the effect of adjustment. Adjusted scores can start to follow purity itself, and the page reports that correlation.

## Built-in cohorts

The page opens on TCGA AML. The menu at the top right, and the table under Data, open the others. `index.html?cohort=BeatAML` opens one directly.

| ID | Patients | Deaths | Source |
| --- | --- | --- | --- |
| TCGA_AML | 173 | 114 | TCGA, RNA-seq |
| BeatAML | 438 | 242 | BeatAML 2.0, RNA-seq |
| GSE37642_U133A | 417 | 308 | AMLCG 1999, array |
| GSE14468_HOVON | 405 | 261 | HOVON, array, without APL |
| GSE12417_U133A | 162 | 103 | AMLCG normal karyotype, array |
| GSE37642_U133Plus2 | 136 | 98 | AMLCG 1999, array |
| TCGA_LAML | 130 | 78 | TCGA, FPKM; same patients as TCGA_AML |
| GSE12417_U133Plus2 | 78 | 47 | AMLCG normal karyotype, array |
| VEN_HMA | 74 | 50 | Venetoclax and HMA, RNA-seq; no recorded age |
| TCGA_CHOL | 36 | 18 | TCGA bile duct cancer, RNA-seq |

GSE37642 and GSE12417 share patients: 132 on U133A and 55 on Plus 2.0. Each has a column that marks them. Do not count these as independent cohorts. Array values were normalized across studies, so RNA age in years means nothing there. Expression is stored in a compact form; use the source files for publication. The Methods tab describes how each cohort was prepared.

## Highlite

What stands out in the loaded cohort, by fixed rules and without AI: the current score, RNA age across tissues, Hallmark pathways, cell scores and clinical variables against survival, and what to check before trusting it. The idea comes from EASY-highlite.

## Age-associated pathway analysis

Correlates every gene with recorded age (or RNA age), by Spearman or Pearson, with an optional variable to adjust for. Genes are ranked by the correlation and each pathway is tested by preranked enrichment. P-values come from shuffling patients by default, which keeps co-regulated genes together. Shuffling genes, as fgsea does, is available for comparison and gives many more hits. Correlations match R and enrichment scores match fgsea.

## Pathway genes

Tests every gene of a pathway against survival at four cuts: median, optimal (corrected p), top against bottom third, and top against bottom quarter. Colors show the signed log10 p-value of the Cox model on a WikiPathways signaling diagram (918 human pathways), or as tiles for the pathway being tested.

## Report

Select Add to report beside any figure, table or the Highlite summary, then open Report at the top of the page. Items can be reordered, removed and annotated. The report ends with a summary of the results by cohort, cautions and the methods, and downloads as a Word document or a web page. Sample names are left out of the figures. The report lives in the browser tab until it is downloaded.

## Methods

The Methods tab documents every calculation and data source, and writes a methods paragraph for the analysis on the page.

## Agreement with R

Checked on the TCGA cholangiocarcinoma example against GSVA 2.4.9, survival 3.8.12, survminer 0.5.2 and the RNAAgeCalc source.

| Quantity | Largest difference |
| --- | --- |
| ssGSEA, GSVA, z-score, PLAGE scores | below 1e-5 |
| Cox coefficients, standard errors, likelihood ratio, residuals, `cox.zph` | below 1e-5, relative |
| Kaplan-Meier, log-rank, optimal cut-point | below 1e-5, relative |
| ESTIMATE scores, purity, MCP-counter, purity-adjusted expression and scores (two cohorts) | below 1e-6, relative |
| RNA age, FPKM and count input | below 1e-5 years |

PLAGE sign is arbitrary in R; here it follows the average expression of the set. For count input, symbols are matched to gene lengths with an msigdbr symbol table in place of org.Hs.eg.db, so a few genes can differ from the package.

## Not included

The LINCS L1000 and TCGA gene set collections (load those as GMT).

## Credits

ESTIMATE: Yoshihara K, et al. Nat Commun 2013;4:2612. MCP-counter: Becht E, et al. Genome Biol 2016;17:218.

RNAAgeCalc: Ren X, Kuan PF. PLOS ONE 2020;15(8):e0237006. https://doi.org/10.1371/journal.pone.0237006. See `THIRD_PARTY_NOTICES.txt`.

## License

The code is under the BSD 3-Clause License, copyright (c) 2026 Moffitt Cancer Center. See `LICENSE`. The gene sets, signatures, model coefficients and example data in `data/` and inside `index.html` keep the terms of their sources; see `THIRD_PARTY_NOTICES.txt`.
