# Makes reference.json: the values that statistics.test.js and scoring.test.js compare the page with.
# You only need this to refresh the reference. The tests themselves do not use R.
#
# Run from the top folder of the repository:  Rscript tests/reference.R
# Packages: GSVA, survival, survminer, jsonlite, and fgsea (Bioconductor and CRAN)
#
# It reads the bile duct example and the Hallmark sets out of the app's own files, so both sides start from the same numbers.
suppressMessages({library(GSVA); library(survival); library(survminer); library(jsonlite); library(fgsea)})
quiet <- function(e) suppressMessages(suppressWarnings(e))
gz <- function(s) rawToChar(memDecompress(base64_dec(s), "gzip"))
page <- function(f) paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
pack <- function(f, id) gz(sub(paste0('.*PACK\\("', id, '","([^"]+)"\\).*'), "\\1", page(f)))
tab <- function(s) read.delim(text = s, check.names = FALSE, quote = "")

ex <- tab(pack("data/example_tcga_chol.js", "ex_expr")); ex <- ex[!duplicated(ex[, 1]), ]
m <- as.matrix(ex[, -1]); rownames(m) <- ex[, 1]; colnames(m) <- trimws(colnames(m)); m <- m[order(rownames(m), method = "radix"), ]
cl <- tab(pack("data/example_tcga_chol.js", "ex_clin")); cl <- cl[match(colnames(m), cl[, 1]), ]
hall <- gz(regmatches(page("index.html"), regexpr('(?<="hallmark": ")[A-Za-z0-9+/=]{1000,}', page("index.html"), perl = TRUE)))
gs <- strsplit(strsplit(trimws(hall), "\n")[[1]], "\t"); names(gs) <- sapply(gs, `[`, 1); gs <- lapply(gs, `[`, -1)

time <- cl$OS.time; ev <- cl$OS; age <- cl$age_at_initial_pathologic_diagnosis
sex <- as.integer(cl$gender == "MALE"); stage <- as.integer(cl$ajcc_path_tumor_stage_simplified_v2 == "Stage_III/IV"); stage4 <- factor(cl$ajcc_path_tumor_stage_simplified)
one <- function(p) unname(quiet(gsva(p, verbose = FALSE))[1, ])
test3 <- function(x) unname(c(x["test"], x["df"], x["pvalue"]))
cox <- function(...) {
  X <- cbind(...); d <- list(t = attr(X, "t"))
  f <- coxph(Surv(T0, E0) ~ X); z <- cox.zph(f, terms = FALSE)$table; k <- ncol(X); s <- summary(f)
  list(coef = unname(coef(f)), se = unname(sqrt(diag(vcov(f)))), loglik = f$loglik, lrt = test3(s$logtest),
       wald = c(f$wald.test, k, pchisq(f$wald.test, k, lower.tail = FALSE)), score = test3(s$sctest), concordance = unname(s$concordance[1]),
       martingale = unname(residuals(f, "martingale")), deviance = unname(residuals(f, "deviance")),
       schoenfeld = unname(as.matrix(residuals(f, "scaledsch"))), zph = unname(z))
}
out <- list(versions = c(list(R = as.character(getRversion())), lapply(setNames(nm = c("GSVA", "survival", "survminer", "fgsea")), function(p) as.character(packageVersion(p)))))

for (n in c("HALLMARK_HYPOXIA", "HALLMARK_INTERFERON_GAMMA_RESPONSE", "HALLMARK_G2M_CHECKPOINT")) {
  o <- list(ssgsea = one(ssgseaParam(m, gs[n])), gsva = one(gsvaParam(m, gs[n])), zscore = one(zscoreParam(m, gs[n])), plage = one(plageParam(m, gs[n])))
  s <- o$ssgsea; q <- quantile(s, c(.25, .5, .75)); T0 <- time; E0 <- ev
  cp <- surv_cutpoint(data.frame(t = time, e = ev, s = s), "t", "e", "s", minprop = .01)$cutpoint
  o$cutpoint <- list(cut = cp$cutpoint, stat = cp$statistic)
  g <- list(median = as.integer(s > q[2]), quartile = as.integer(cut(s, c(-Inf, q, Inf))) - 1L, topbottom = ifelse(s <= q[1], 0L, ifelse(s >= q[3], 1L, NA)))
  o$split <- lapply(g, function(k) { i <- !is.na(k); T0 <<- time[i]; E0 <<- ev[i]; d <- survdiff(Surv(T0, E0) ~ k[i])
    list(logrank = c(d$chisq, d$pvalue), cox = do.call(cox, lapply(seq_len(max(k[i])), function(l) as.integer(k[i] == l)))) })
  T0 <- time; E0 <- ev; med <- g$median
  o$continuous <- cox(s); o$adjusted <- cox(med, age, stage, sex); o$interaction <- cox(med, sex, med * sex)
  L <- function(...) coxph(Surv(time, ev) ~ cbind(...))$loglik[2]
  o$anova <- pchisq(2 * c(L(med, stage) - L(med), L(med, stage, med * stage) - L(med, stage)), 1, lower.tail = FALSE)
  T0 <- ceiling(time / 200); o$ties <- cox(med, age); o$ties_logrank <- survdiff(Surv(T0, ev) ~ med)$chisq
  f <- survfit(Surv(time, ev) ~ med); t <- summary(f)$table
  o$km <- list(median = unname(t[, "median"]), lo = unname(t[, "0.95LCL"]), hi = unname(t[, "0.95UCL"]), surv = f$surv, low = f$lower, up = f$upper)
  o$tests <- list(wilcoxon = wilcox.test(s ~ sex)$p.value, welch = t.test(s ~ sex)$p.value, kruskal = kruskal.test(s, g$quartile)$p.value,
                  anova = summary(aov(s ~ stage4))[[1]][1, 5], pearson = unname(c(cor(s, age), cor.test(s, age)$p.value)),
                  spearman = quiet(cor.test(s, age, method = "spearman", exact = FALSE)$p.value), bandwidth = density(s)$bw)
  out[[n]] <- o
}
S <- quiet(gsva(ssgseaParam(m, gs), verbose = FALSE))
out$scan <- lapply(rownames(S), function(n) { x <- summary(coxph(Surv(time, ev) ~ as.integer(S[n, ] > median(S[n, ])))); list(name = n, hr = unname(x$conf.int[1]), p = unname(x$logtest[3])) })
h <- gs$HALLMARK_ANGIOGENESIS; out$hclust <- hclust(dist(m[h[h %in% rownames(m)], ]), "ward.D2")$height
p <- c(.001, .02, .03, .04, .5, .01, .9); out$bh <- list(p = p, q = p.adjust(p, "BH"))

# age-associated pathway analysis: Spearman correlation of log2 CPM with recorded age, then the preranked enrichment score for Pearson.
# Genes above zero in under a fifth of patients are left out, as on the page.
k <- rowSums(m > 0) >= ceiling(.2 * ncol(m)); cpm <- log2(t(t(m) / (colSums(m) / 1e6)) + 1)[k, ]; cpm <- cpm[apply(cpm, 1, sd) > 0, ]
r <- cor(t(cpm), age, method = "spearman")[, 1]; pick <- names(r)[round(seq(1, length(r), length.out = 40))]
out$age <- list(genes = pick, r = unname(r[pick]), tested = length(r))
# Pearson here: Spearman gives many genes exactly the same correlation, and the order of tied genes, which is arbitrary, shifts the score slightly
z <- sort(cor(t(cpm), age)[, 1], decreasing = TRUE)
out$age$es <- lapply(names(gs), function(n) { i <- which(names(z) %in% gs[[n]]); list(name = n, n = length(i), es = fgsea::calcGseaStat(z, i, gseaParam = 1)) })
write_json(out, "tests/reference.json", digits = I(12), auto_unbox = TRUE, na = "null")
