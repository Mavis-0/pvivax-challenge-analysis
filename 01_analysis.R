# Re-analysis of GSE67469: whole-blood response to a controlled Plasmodium vivax challenge.
# 96-transcript Fluidigm RT-qPCR panel, 16 volunteers (7 malaria-naive, 9 pre-exposed), 6 time points.
#
# Usage: Rscript 01_analysis.R <GSE67469_series_matrix.txt.gz> <annotation.txt> <out_dir>
#
# Questions
#   Q1  What changes between pre-challenge (PRE) and diagnosis (DX) when each volunteer is their own control?
#   Q2  When does the response appear across the six time points, and has it gone by month 4?
#   Q3  Is the response at diagnosis different in naive and pre-exposed volunteers?
#   Q4  Does an expression score separate DX from PRE in volunteers the score has never seen
#       (leave-one-subject-out), and can it flag infection before diagnosis (days 5-9)?

suppressPackageStartupMessages({ library(limma); library(ggplot2) })
args <- commandArgs(trailingOnly = TRUE)
f_matrix <- args[1]; f_annot <- args[2]; out <- args[3]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
set.seed(1)

# ---------------------------------------------------------------- 1. load
L <- readLines(gzfile(f_matrix), encoding = "UTF-8")
getrow <- function(key) lapply(strsplit(L[startsWith(L, key)], "\t"), function(v) gsub('"', "", v[-1]))
meta <- data.frame(gsm = getrow("!Sample_geo_accession")[[1]], stringsAsFactors = FALSE)
for (r in getrow("!Sample_characteristics_ch1")) meta[[sub(":.*", "", r[1])]] <- sub("^[^:]*: ", "", r)
b <- which(L == "!series_matrix_table_begin"); e <- which(L == "!series_matrix_table_end")
tab <- read.delim(text = L[(b + 1):(e - 1)], check.names = FALSE, stringsAsFactors = FALSE)
X <- as.matrix(tab[, -1]); rownames(X) <- tab[[1]]

meta <- meta[meta$time != "Control", ]                       # drop the commercial reference RNA
meta$status <- ifelse(grepl("N$", meta$individual), "naive", "pre_exposed")
meta$time <- factor(meta$time, levels = c("PRE", "DAY5", "DAY7", "DAY9", "DX", "MTH4"))
X <- X[, meta$gsm]

# annotation file is Latin-1 with a non-breaking space before each probe ID
raw <- readBin(f_annot, "raw", file.info(f_annot)$size)
txt <- gsub("\u00a0", "", iconv(rawToChar(raw), from = "latin1", to = "UTF-8"))
ann <- read.delim(text = txt, check.names = FALSE, stringsAsFactors = FALSE)[, 1:3]
ann$ID_REF <- trimws(ann$ID_REF)
sym <- ann$Symbol[match(rownames(X), ann$ID_REF)]; axis <- ann$Axis[match(rownames(X), ann$ID_REF)]
sym[is.na(sym)] <- rownames(X)[is.na(sym)]
names(sym) <- names(axis) <- rownames(X)
cat("annotated transcripts:", sum(rownames(X) %in% ann$ID_REF), "of", nrow(X), "\n")

# QC: drop transcripts or samples that are mostly missing
keep_g <- rowMeans(is.na(X)) < 0.2; keep_s <- colMeans(is.na(X)) < 0.2
X <- X[keep_g, keep_s]; meta <- meta[keep_s, ]; sym <- sym[keep_g]; axis <- axis[keep_g]
qc <- sprintf("transcripts %d, samples %d, volunteers %d (naive %d, pre-exposed %d)",
              nrow(X), ncol(X), length(unique(meta$individual)),
              length(unique(meta$individual[meta$status == "naive"])),
              length(unique(meta$individual[meta$status == "pre_exposed"])))
cat(qc, "\n"); print(table(meta$time, meta$status))

# ---------------------------------------------------------------- 2. Q1: PRE vs DX, unpaired vs paired
sub1 <- meta$time %in% c("PRE", "DX")
m1 <- droplevels(meta[sub1, ]); X1 <- X[, sub1]
d1 <- model.matrix(~ time, m1)                                 # coefficient timeDX = DX - PRE
fit_unpaired <- eBayes(lmFit(X1, d1))
dc <- duplicateCorrelation(X1, d1, block = m1$individual)      # same volunteer measured twice
fit_paired <- eBayes(lmFit(X1, d1, block = m1$individual, correlation = dc$consensus.correlation))
tt <- function(fit, coef) { t <- topTable(fit, coef = coef, number = Inf, sort.by = "none"); t$symbol <- sym[rownames(t)]; t$axis <- axis[rownames(t)]; t }
t_un <- tt(fit_unpaired, "timeDX"); t_pa <- tt(fit_paired, "timeDX")
nsig <- function(t, lfc = 0) sum(t$adj.P.Val < 0.05 & abs(t$logFC) > lfc)
q1 <- data.frame(model = c("unpaired (as in the original course project)", "paired (volunteer as block)"),
                 fdr05 = c(nsig(t_un), nsig(t_pa)), fdr05_lfc1 = c(nsig(t_un, 1), nsig(t_pa, 1)),
                 up_at_DX = c(sum(t_un$adj.P.Val < 0.05 & t_un$logFC > 0), sum(t_pa$adj.P.Val < 0.05 & t_pa$logFC > 0)),
                 down_at_DX = c(sum(t_un$adj.P.Val < 0.05 & t_un$logFC < 0), sum(t_pa$adj.P.Val < 0.05 & t_pa$logFC < 0)))
cat("\nQ1 within-volunteer correlation:", round(dc$consensus.correlation, 3), "\n"); print(q1)
write.csv(t_pa[order(t_pa$P.Value), ], file.path(out, "q1_paired_PRE_vs_DX.csv"))
cat("\nTop paired genes (DX - PRE)\n"); print(head(t_pa[order(t_pa$P.Value), c("symbol", "axis", "logFC", "adj.P.Val")], 14))
cat("\nSignificant genes by axis (paired):\n"); print(table(axis = t_pa$axis[t_pa$adj.P.Val < 0.05], direction = ifelse(t_pa$logFC[t_pa$adj.P.Val < 0.05] > 0, "up_at_DX", "down_at_DX")))

# ---------------------------------------------------------------- 3. Q2 + Q3: all time points, naive vs pre-exposed
d2 <- model.matrix(~ 0 + time:status, meta); colnames(d2) <- gsub("time|status|:", "", gsub(":status", "_", colnames(d2)))
dc2 <- duplicateCorrelation(X, d2, block = meta$individual)
fit2 <- lmFit(X, d2, block = meta$individual, correlation = dc2$consensus.correlation)
tp <- c("DAY5", "DAY7", "DAY9", "DX", "MTH4")
con <- c(setNames(sprintf("(%s_naive + %s_pre_exposed)/2 - (PRE_naive + PRE_pre_exposed)/2", tp, tp), paste0(tp, "_vs_PRE")),
         DX_response_naive_minus_pre_exposed = "(DX_naive - PRE_naive) - (DX_pre_exposed - PRE_pre_exposed)")
fit2c <- eBayes(contrasts.fit(fit2, makeContrasts(contrasts = con, levels = d2)))
colnames(fit2c$coefficients) <- colnames(fit2c$t) <- colnames(fit2c$p.value) <- names(con)
q2 <- do.call(rbind, lapply(names(con), function(k) { t <- topTable(fit2c, coef = k, number = Inf)
  data.frame(contrast = k, fdr05 = sum(t$adj.P.Val < 0.05), min_adj_p = signif(min(t$adj.P.Val), 3)) }))
cat("\nQ2/Q3 genes at FDR < 0.05 per contrast\n"); print(q2)
write.csv(q2, file.path(out, "q2_q3_contrasts.csv"), row.names = FALSE)

# ---------------------------------------------------------------- 4. Q4: leave-one-subject-out score
# For each held-out volunteer: pick signature genes from the OTHER volunteers only (paired PRE vs DX),
# score = mean(up genes) - mean(down genes), then score every sample of the held-out volunteer.
auc <- function(pos, neg) { r <- rank(c(pos, neg)); (sum(r[seq_along(pos)]) - length(pos) * (length(pos) + 1) / 2) / (length(pos) * length(neg)) }
ids <- unique(meta$individual); scores <- NULL; sig_sizes <- NULL
for (id in ids) {
  tr <- meta$individual != id & meta$time %in% c("PRE", "DX")
  mt <- droplevels(meta[tr, ]); dt <- model.matrix(~ time, mt)
  dct <- duplicateCorrelation(X[, tr], dt, block = mt$individual)
  ft <- eBayes(lmFit(X[, tr], dt, block = mt$individual, correlation = dct$consensus.correlation))
  t <- topTable(ft, coef = "timeDX", number = Inf, sort.by = "none")
  up <- rownames(t)[t$adj.P.Val < 0.05 & t$logFC > 0]; dn <- rownames(t)[t$adj.P.Val < 0.05 & t$logFC < 0]
  te <- meta$individual == id
  mu <- rowMeans(X[, tr, drop = FALSE], na.rm = TRUE); sdv <- apply(X[, tr, drop = FALSE], 1, sd, na.rm = TRUE)
  Z <- (X[, te, drop = FALSE] - mu) / sdv                       # scale with training statistics only
  s <- (if (length(up)) colMeans(Z[up, , drop = FALSE], na.rm = TRUE) else 0) - (if (length(dn)) colMeans(Z[dn, , drop = FALSE], na.rm = TRUE) else 0)
  scores <- rbind(scores, data.frame(meta[te, c("gsm", "individual", "status", "time")], score = as.numeric(s)))
  sig_sizes <- rbind(sig_sizes, data.frame(held_out = id, n_up = length(up), n_down = length(dn)))
}
pre <- scores$score[scores$time == "PRE"]
q4 <- do.call(rbind, lapply(c("DAY5", "DAY7", "DAY9", "DX", "MTH4"), function(k) {
  x <- scores$score[scores$time == k]
  data.frame(comparison = paste(k, "vs PRE"), n = length(x), n_pre = length(pre), loso_auc = round(auc(x, pre), 3)) }))
# permutation null for the DX AUC: shuffle PRE/DX labels within the scored samples
dxpre <- scores[scores$time %in% c("PRE", "DX"), ]
obs <- auc(dxpre$score[dxpre$time == "DX"], dxpre$score[dxpre$time == "PRE"])
perm <- replicate(5000, { l <- sample(dxpre$time); auc(dxpre$score[l == "DX"], dxpre$score[l == "PRE"]) })
cat("\nQ4 leave-one-subject-out AUC\n"); print(q4)
cat("DX vs PRE permutation p:", signif((sum(perm >= obs) + 1) / (length(perm) + 1), 3), "\n")
cat("signature size across folds: up", range(sig_sizes$n_up), " down", range(sig_sizes$n_down), "\n")
write.csv(q4, file.path(out, "q4_loso_auc.csv"), row.names = FALSE)
write.csv(scores, file.path(out, "q4_loso_scores.csv"), row.names = FALSE)

# ---------------------------------------------------------------- 5. figures
theme_set(theme_minimal(base_size = 12))
t_pa$sig <- ifelse(t_pa$adj.P.Val < 0.05, ifelse(t_pa$logFC > 0, "higher at diagnosis", "lower at diagnosis"), "not significant")
lab <- t_pa[order(t_pa$P.Value)[1:12], ]
p1 <- ggplot(t_pa, aes(logFC, -log10(P.Value), colour = sig)) + geom_point(size = 2) +
  geom_text(data = lab, aes(label = symbol), vjust = -0.8, size = 3, show.legend = FALSE) +
  scale_colour_manual(values = c("higher at diagnosis" = "#c0392b", "lower at diagnosis" = "#2471a3", "not significant" = "grey70")) +
  labs(title = "Diagnosis vs pre-challenge, each volunteer as their own control", x = "log2 fold change (DX - PRE)", y = "-log10 p", colour = NULL)
ggsave(file.path(out, "fig1_volcano_paired.png"), p1, width = 7.5, height = 5, dpi = 160)

p2 <- ggplot(scores, aes(time, score, group = individual, colour = status)) + geom_line(alpha = 0.6) + geom_point(size = 1.6) +
  scale_colour_manual(values = c(naive = "#d35400", pre_exposed = "#1f618d")) +
  labs(title = "Response score over the challenge (each line is one volunteer)",
       subtitle = "Score built without the volunteer it is applied to", x = NULL, y = "response score", colour = NULL)
ggsave(file.path(out, "fig2_score_timecourse.png"), p2, width = 7.5, height = 4.5, dpi = 160)

p3 <- ggplot(q4, aes(factor(comparison, levels = comparison), loso_auc)) + geom_col(fill = "#34495e", width = 0.6) +
  geom_hline(yintercept = 0.5, linetype = 2) + coord_cartesian(ylim = c(0, 1)) +
  labs(title = "Can the score tell a time point from pre-challenge?", subtitle = "Leave-one-subject-out AUC; dashed line = chance", x = NULL, y = "AUC")
ggsave(file.path(out, "fig3_loso_auc.png"), p3, width = 7.5, height = 4, dpi = 160)

writeLines(c(qc, capture.output(print(q1)), capture.output(print(q2)), capture.output(print(q4))), file.path(out, "summary.txt"))
cat("\ndone\n")
