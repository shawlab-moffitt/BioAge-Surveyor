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

The chat knows which tab is open and can read its results, so "explain this diagram" works. For a WikiPathways or KEGG diagram it also gets the genes, drugs and links drawn on it. Reading a tab does not change it.

The model receives the cohort name, the open tab and its results, clinical column and group names with counts, gene and pathway names, and summary statistics. The expression matrix, patient rows and sample names are never sent. "What was sent and run" under each answer shows everything. Answers can be wrong.

## What it does

- Scores: ssGSEA, GSVA, combined z-score, PLAGE, single gene, gene ratio, gene set difference, any numeric clinical column, RNA age
- Cell types: ESTIMATE stromal, immune and purity scores, and ten MCP-counter populations, each tested against survival
- Purity adjustment of expression for tumor signal, or for immune and stromal signal
- Splits: median, quartiles, optimal cut, top and bottom, percentile. The page warns when the optimal cut leaves under 10% of patients, or fewer than 5 events, in one group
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

## Gene sets from EASY-Pickings

[EASY-Pickings](https://github.com/shawlab-moffitt/EASY-Pickings) is a choice in every collection menu: Pathway under What to test, Pathway ranking, and Age-associated pathway analysis. A set chosen there also works in Compare cohorts, Clinical models, Pathway genes and the other views, like any other pathway.

- The human sets are read from the `main` branch on GitHub, so a new version there appears here without changing this repository. The page needs `exports/EASY-Pickings.human.gmt`, `exports/EASY-Pickings.cards.tsv` and `VERSION` to keep their names and columns
- When GitHub cannot be reached, and inside Claude, the copy in `data/easypickings.js` (version 0.2) is used. The page says which one it is showing
- The card of the chosen set is shown beside it: what it means, what else could cause it, what it cannot tell, and whether it is a draft or was measured in mouse. The chat reads the same cards
- For a set of genes that go down, a high score means less of what the set describes. A button scores UP minus DN where both exist
- The version, source paper and draft status go into the methods text and the report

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

## Compare cohorts

A pan-cancer view of one marker. The marker chosen under What to test is calculated and tested separately in each study you select, then shown as a forest plot, survival curves and a table.

- Studies can be the built-in cohorts, your own studies loaded in the tab, and the 32 TCGA PanCancer Atlas cancer types, read from cBioPortal when you ask for them
- For TCGA, only the genes of the marker are downloaded, so it works for genes, ratios, recorded age, and pathways scored with the combined z-score or PLAGE. Markers that need every gene (ssGSEA, GSVA, RNA age, cell types) need the study loaded on the Data page
- Nine bladder cancer studies with survival are read live from [BEACON](https://github.com/shawlab-moffitt/BEACON) on Zenodo (see below)
- With three or more studies, hazard ratios are combined with a random-effects model (REML, Hartung-Knapp intervals), overall and by cancer type, with I² and the range expected in a new study
- Each survival curve ends with the follow-up of its study. One shared time axis is available as an option
- Follow-up can be limited to a number of years in every study. Patients followed for longer are censored at that time, in the curves, hazard ratios and combined result
- Each patient counts once, even when two selected studies share patients

### Bladder cancer studies from BEACON

GSE13507, GSE31684, GSE32894, GSE48075, GSE48276, GSE69795, GSE70691, IMvigor210 and BCAN HCRN are read from Zenodo record [15650271](https://doi.org/10.5281/zenodo.15650271) (Shaw T, Grass GD; CC BY 4.0) when you ask for them. Nothing from BEACON is stored in this repository.

- For up to four genes, only the part of each file that holds them is read, which takes a few seconds for all nine studies. A small index in the page says where each gene is
- Pathways, RNA age and cell types need the whole files (464 MB for all nine). They are downloaded once and kept in the browser
- Patients can be limited to muscle-invasive or non-muscle-invasive disease
- **Event coding.** In GSE48075, GSE48276 and GSE70691 the survival event is coded the wrong way round in the BEACON files: patients whose outcome is given as dead or uncensored are marked 0. The page compares the event with that description and reverses it when they disagree, so a corrected file will also work
- The other BEACON studies have no survival data

To load several studies, choose all their expression files and clinical tables together on the Data page. They are matched by the samples they share. Studies stay in the tab until it is closed or reloaded, and nothing is uploaded.

## Age-associated pathway analysis

Correlates every gene with recorded age (or RNA age), by Spearman or Pearson, with an optional variable to adjust for. Genes are ranked by the correlation and each pathway is tested by preranked enrichment. P-values come from shuffling patients by default, which keeps co-regulated genes together. Shuffling genes, as fgsea does, is available for comparison and gives many more hits. Correlations match R and enrichment scores match fgsea.

## Pathway genes

Tests every gene of a pathway against survival at four cuts: median, optimal (corrected p), top against bottom third, and top against bottom quarter. Colors show the signed log10 p-value of the Cox model on a WikiPathways signaling diagram (918 human pathways), or as tiles for the pathway being tested.

KEGG maps work the same way. Thirteen maps, most from 2008, are read from the public repository of the Bioconductor package [KEGGgraph](https://github.com/Accio/KEGGgraph) when opened. For current maps, open your own KGML files, or a zip made by `tools/get_kegg_maps.R`. KEGG is copyright Kanehisa Laboratories and its download service is for academic use, so KEGG map files are not stored here and should not be added to this repository. A box that stands for several related genes is colored by the one with the highest average expression, and the table lists them all.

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

## Tests

```
node --test
```

Run this in the top folder. It needs [Node.js](https://nodejs.org) 20 or later and nothing else, and takes about 15 seconds. The tests read the code out of `index.html`, so they check the page as it is published.

- `tests/statistics.test.js`: survival statistics, group tests, splits and the combined hazard ratios against R
- `tests/scoring.test.js`: pathway scores, RNA age, ESTIMATE, MCP-counter, purity adjustment and enrichment against R, and reading expression files
- `tests/input.test.js`: clinical tables, matching several files, web addresses, KEGG files and BEACON files
- `tests/files.test.js`: scripts, links, references, gene sets and the patient and death counts of the built-in cohorts

The R values are in `tests/reference.json`, made by `Rscript tests/reference.R`, and in `tests/reference_age_cells.json`. The tests do not cover drawing, the chat, or reading from cBioPortal and other sites.

## Not included

The LINCS L1000 and TCGA gene set collections (load those as GMT).

## References

Each PMID was matched to its title, first author and DOI in PubMed on December 30, 2026.

- Agrawal A, et al. WikiPathways 2024: next generation pathway database. Nucleic Acids Res 2024;52(D1):D679-D689. PMID [37941138](https://pubmed.ncbi.nlm.nih.gov/37941138/). doi 10.1093/nar/gkad960
- Barbie DA, et al. Systematic RNA interference reveals that oncogenic KRAS-driven cancers require TBK1. Nature 2009;462(7269):108-12. PMID [19847166](https://pubmed.ncbi.nlm.nih.gov/19847166/). doi 10.1038/nature08460
- Becht E, et al. Estimating the population abundance of tissue-infiltrating immune and stromal cell populations using gene expression. Genome Biol 2016;17(1):218. PMID [27765066](https://pubmed.ncbi.nlm.nih.gov/27765066/). doi 10.1186/s13059-016-1070-5
- Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Series B Stat Methodol 1995;57(1):289-300. Not in PubMed. doi 10.1111/j.2517-6161.1995.tb02031.x
- Bottomly D, et al. Integrative analysis of drug response and clinical outcome in acute myeloid leukemia. Cancer Cell 2022;40(8):850-864.e9. PMID [35868306](https://pubmed.ncbi.nlm.nih.gov/35868306/). doi 10.1016/j.ccell.2022.07.002
- Cancer Genome Atlas Research Network. Genomic and epigenomic landscapes of adult de novo acute myeloid leukemia. N Engl J Med 2013;368(22):2059-74. PMID [23634996](https://pubmed.ncbi.nlm.nih.gov/23634996/). doi 10.1056/NEJMoa1301689
- Grambsch PM, Therneau TM. Proportional hazards tests and diagnostics based on weighted residuals. Biometrika 1994;81(3):515-526. Not in PubMed. doi 10.1093/biomet/81.3.515
- Hothorn T, Lausen B. On the exact distribution of maximally selected rank statistics. Comput Stat Data Anal 2003;43(2):121-137. Not in PubMed. doi 10.1016/S0167-9473(02)00225-6
- Hänzelmann S, et al. GSVA: gene set variation analysis for microarray and RNA-seq data. BMC Bioinformatics 2013;14:7. PMID [23323831](https://pubmed.ncbi.nlm.nih.gov/23323831/). doi 10.1186/1471-2105-14-7
- Kanehisa M, Goto S. KEGG: kyoto encyclopedia of genes and genomes. Nucleic Acids Res 2000;28(1):27-30. PMID [10592173](https://pubmed.ncbi.nlm.nih.gov/10592173/). doi 10.1093/nar/28.1.27
- Kanehisa M, et al. KEGG: biological systems database as a model of the real world. Nucleic Acids Res 2025;53(D1):D672-D677. PMID [39417505](https://pubmed.ncbi.nlm.nih.gov/39417505/). doi 10.1093/nar/gkae909
- Lee E, et al. Inferring pathway activity toward precise disease classification. PLoS Comput Biol 2008;4(11):e1000217. PMID [18989396](https://pubmed.ncbi.nlm.nih.gov/18989396/). doi 10.1371/journal.pcbi.1000217
- Li Z, et al. Identification of a 24-gene prognostic signature that improves the European LeukemiaNet risk classification of acute myeloid leukemia: an international collaborative study. J Clin Oncol 2013;31(9):1172-81. PMID [23382473](https://pubmed.ncbi.nlm.nih.gov/23382473/). doi 10.1200/JCO.2012.44.3184
- Metzeler KH, et al. An 86-probe-set gene-expression signature predicts survival in cytogenetically normal acute myeloid leukemia. Blood 2008;112(10):4193-201. PMID [18716133](https://pubmed.ncbi.nlm.nih.gov/18716133/). doi 10.1182/blood-2008-02-134411
- Obermayer AN, et al. PATH-SURVEYOR: pathway level survival enquiry for immuno-oncology and drug repurposing. BMC Bioinformatics 2023;24(1):266. PMID [37380943](https://pubmed.ncbi.nlm.nih.gov/37380943/). doi 10.1186/s12859-023-05393-y
- Ren X, Kuan PF. RNAAgeCalc: A multi-tissue transcriptional age calculator. PLoS One 2020;15(8):e0237006. PMID [32750074](https://pubmed.ncbi.nlm.nih.gov/32750074/). doi 10.1371/journal.pone.0237006
- Roushangar R, Mias GI. Multi-study reanalysis of 2,213 acute myeloid leukemia patients reveals age- and sex-dependent gene expression signatures. Sci Rep 2019;9(1):12413. PMID [31455838](https://pubmed.ncbi.nlm.nih.gov/31455838/). doi 10.1038/s41598-019-48872-0
- Subramanian A, et al. Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. Proc Natl Acad Sci U S A 2005;102(43):15545-50. PMID [16199517](https://pubmed.ncbi.nlm.nih.gov/16199517/). doi 10.1073/pnas.0506580102
- Tomfohr J, et al. Pathway level analysis of gene expression using singular value decomposition. BMC Bioinformatics 2005;6:225. PMID [16156896](https://pubmed.ncbi.nlm.nih.gov/16156896/). doi 10.1186/1471-2105-6-225
- Verhaak RG, et al. Prediction of molecular subtypes in acute myeloid leukemia based on gene expression profiling. Haematologica 2009;94(1):131-4. PMID [18838472](https://pubmed.ncbi.nlm.nih.gov/18838472/). doi 10.3324/haematol.13299
- Villatoro A, et al. Endogenous IL-1 receptor antagonist restricts healthy and malignant myeloproliferation. Nat Commun 2023;14(1):12. PMID [36596811](https://pubmed.ncbi.nlm.nih.gov/36596811/). doi 10.1038/s41467-022-35700-9
- Vänttinen I, et al. Drivers of clinical resistance to venetoclax and hypomethylating agents in acute myeloid leukemia and strategies for improving efficacy. Hemasphere 2026;10(1):e70282. PMID [41531664](https://pubmed.ncbi.nlm.nih.gov/41531664/). doi 10.1002/hem3.70282
- Wouters BJ, et al. Double CEBPA mutations, but not single CEBPA mutations, define a subgroup of acute myeloid leukemia with a distinctive gene expression profile that is uniquely associated with a favorable outcome. Blood 2009;113(13):3088-91. PMID [19171880](https://pubmed.ncbi.nlm.nih.gov/19171880/). doi 10.1182/blood-2008-09-179895
- Yoshihara K, et al. Inferring tumour purity and stromal and immune cell admixture from expression data. Nat Commun 2013;4:2612. PMID [24113773](https://pubmed.ncbi.nlm.nih.gov/24113773/). doi 10.1038/ncomms3612
- Zhang JD, Wiemann S. KEGGgraph: a graph approach to KEGG PATHWAY in R and bioconductor. Bioinformatics 2009;25(11):1470-1. PMID [19307239](https://pubmed.ncbi.nlm.nih.gov/19307239/). doi 10.1093/bioinformatics/btp167
- Cerami E, et al. The cBio cancer genomics portal: an open platform for exploring multidimensional cancer genomics data. Cancer Discov 2012;2(5):401-4. PMID [22588877](https://pubmed.ncbi.nlm.nih.gov/22588877/). doi 10.1158/2159-8290.CD-12-0095
- Higgins JP, et al. Measuring inconsistency in meta-analyses. BMJ 2003;327(7414):557-60. PMID [12958120](https://pubmed.ncbi.nlm.nih.gov/12958120/). doi 10.1136/bmj.327.7414.557
- Hoadley KA, et al. Cell-of-Origin Patterns Dominate the Molecular Classification of 10,000 Tumors from 33 Types of Cancer. Cell 2018;173(2):291-304.e6. PMID [29625048](https://pubmed.ncbi.nlm.nih.gov/29625048/). doi 10.1016/j.cell.2018.03.022
- IntHout J, et al. The Hartung-Knapp-Sidik-Jonkman method for random effects meta-analysis is straightforward and considerably outperforms the standard DerSimonian-Laird method. BMC Med Res Methodol 2014;14:25. PMID [24548571](https://pubmed.ncbi.nlm.nih.gov/24548571/). doi 10.1186/1471-2288-14-25
- Kim WJ, et al. Predictive value of progression-related gene classifier in primary non-muscle invasive bladder cancer. Mol Cancer 2010;9:3. PMID [20059769](https://pubmed.ncbi.nlm.nih.gov/20059769/). doi 10.1186/1476-4598-9-3
- Riester M, et al. Combination of a novel gene expression signature with a clinical nomogram improves the prediction of survival in high-risk bladder cancer. Clin Cancer Res 2012;18(5):1323-33. PMID [22228636](https://pubmed.ncbi.nlm.nih.gov/22228636/). doi 10.1158/1078-0432.CCR-11-2271
- Sjödahl G, et al. A molecular taxonomy for urothelial carcinoma. Clin Cancer Res 2012;18(12):3377-86. PMID [22553347](https://pubmed.ncbi.nlm.nih.gov/22553347/). doi 10.1158/1078-0432.CCR-12-0077-T
- Choi W, et al. Identification of distinct basal and luminal subtypes of muscle-invasive bladder cancer with different sensitivities to frontline chemotherapy. Cancer Cell 2014;25(2):152-65. PMID [24525232](https://pubmed.ncbi.nlm.nih.gov/24525232/). doi 10.1016/j.ccr.2014.01.009
- McConkey DJ, et al. A Prognostic Gene Expression Signature in the Molecular Classification of Chemotherapy-naïve Urothelial Cancer is Predictive of Clinical Outcomes from Neoadjuvant Chemotherapy: A Phase 2 Trial of Dose-dense Methotrexate, Vinblastine, Doxorubicin, and Cisplatin with Bevacizumab in Urothelial Cancer. Eur Urol 2016;69(5):855-62. PMID [26343003](https://pubmed.ncbi.nlm.nih.gov/26343003/). doi 10.1016/j.eururo.2015.08.034
- Mariathasan S, et al. TGFβ attenuates tumour response to PD-L1 blockade by contributing to exclusion of T cells. Nature 2018;554(7693):544-548. PMID [29443960](https://pubmed.ncbi.nlm.nih.gov/29443960/). doi 10.1038/nature25501
- Shaw T, Grass GD. BEACON Resource Batch 1 (data set, CC BY 4.0). Zenodo 2025;record 15650271. doi 10.5281/zenodo.15650271

Data and code sources are listed in `THIRD_PARTY_NOTICES.txt`.

## License

The code is under the BSD 3-Clause License, copyright (c) 2026 Moffitt Cancer Center. See `LICENSE`. The gene sets, signatures, model coefficients and example data in `data/` and inside `index.html` keep the terms of their sources; see `THIRD_PARTY_NOTICES.txt`.
