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

The chat at the bottom of the page can run every analysis here, find and load cohorts, and search papers (Europe PMC), genes (MyGene.info), interactions (STRING), drugs (Open Targets) and trials (ClinicalTrials.gov). It shares its code with EASY-highlite. It can be moved to the right.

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

The RNA age by tissue tab runs all 27 RNAAgeCalc models (26 tissues and all tissues) on the loaded patients. It shows a table of how strongly each RNA age follows recorded age (Pearson r with interval, Spearman r, p and adjusted p) and its association with survival, then a survival curve and a scatter plot for every model. The best of 27 models looks better than it is, so choose the tissue from the biology.

## RNA age

Uses the trained models of RNAAgeCalc for 26 tissues and all tissues combined. Test RNA age or age acceleration against survival, or keep it as a clinical variable and adjust a pathway model for it. The models were trained on normal GTEx tissue and expect FPKM. The page shows how well RNA age tracks recorded age in the loaded cohort; check that before interpreting it.

## Purity adjustment and ssGSEA

Adjustment divides every gene in a patient by one number. ssGSEA uses only the order of genes within a patient, so its scores do not change. This is also true of the Shiny app. Use GSVA, z-score, PLAGE or a single gene to see the effect of adjustment. Adjusted scores can start to follow purity itself, and the page reports that correlation.

## Examples

The page opens on TCGA acute myeloid leukemia: 173 patients with recorded age and overall survival. TCGA bile duct cancer is under Data. In the AML example expression is stored to about 1% precision so the page stays light; use the original files for publication.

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
