# Usage: Rscript make_pptx.R RUNS
# Rebuilds slides/V2.pptx from the current figure files. Slides 1-3 (tables) come from
# slides/V2_before_figures.pptx; slides 4-9 group the figures, then one slide per
# figure, then one slide with Figures 1 and 2 together.
# Packages: officer, magick, flextable, data.table. Run after scripts 13 and 15 so the
# bold, large-font figures are used.
suppressPackageStartupMessages({library(officer); library(magick); library(data.table); library(flextable)})
args <- commandArgs(TRUE)
runs <- args[1]
res  <- file.path(runs, "results")
f1 <- file.path(res, "2_fig1_class_overlap"); f2 <- file.path(res, "3_fig2_network_tf")
us <- file.path(res, "4_usage_edger")
tmp <- file.path(tempdir(), "tx_slides"); dir.create(tmp, showWarnings = FALSE)

# key = c(file, slide title)
figs <- list(
  `1a` = c(file.path(f1, "figure1a_class_and_tissue_overlap.png"), "Figure 1A. Shared and sex-unique class calls"),
  `1b` = c(file.path(f1, "figure1b_sibling_class_changes.png"), "Figure 1B. Classes of discordant sibling isoforms"),
  `1c` = c(file.path(f1, "figure1c_transcript_biotypes.png"), "Figure 1C. Transcript biotypes across overlap groups"),
  `1d` = c(file.path(f1, "figure1d_unique_tsp_sites.png"), "Figure 1D. Sex-unique TSp calls by tissue"),
  `1e` = c(file.path(f1, "figure1e_unique_tsp_pathways.png"), "Figure 1E. Reactome pathways in sex-unique TSp calls"),
  `1f` = c(file.path(f2, "figure1f_unique_tsp_sibling_targeting.png"), "Figure 1F. Sibling-promoter targeting"),
  S1   = c(file.path(f1, "figureS1_discordant_class_pathways.png"), "Supp. Figure S1. Pathways by discordant class"),
  `2a` = c(file.path(f2, "figure2a_tf_targeting_contrasts.png"), "Figure 2A. TF targeting contrasts across five tissues"),
  `2b` = c(file.path(f2, "figure2b_example_promoter_networks.png"), "Figure 2B. Example promoter subnetworks"),
  `2c` = c(file.path(f2, "all_tsp", "all_tsp_tf_targeting.png"), "Figure 2C. TF contrasts in the 18-tissue screen"),
  `2e` = c(file.path(f2, "figure2e_autosomal_edger.png"), "Figure 2E. Autosomal TSp usage hits (edgeR)"),
  `2f` = c(file.path(f2, "figure2f_autosomal_siblings.png"), "Figure 2F. Autosomal sibling usage"),
  U1   = c(file.path(us, "sex_only_all_tsp", "tsp_usage.png"), "Sex-only edgeR screen: all TSp usage hits"),
  U2   = c(file.path(us, "sex_only_hit_siblings", "edger_hit_sibling_usage.png"), "Sibling usage at the 15 sex-only hits"),
  P1   = c(file.path(f1, "figure1_compiled.png"), "Figure 1 (compiled)"),
  P2   = c(file.path(f2, "figure2_compiled.png"), "Figure 2 (compiled)"))

# Trim white margins and cap width so files stay light; returns path and aspect ratio.
prep <- function(key) {
  im <- image_trim(image_read(figs[[key]][1]), fuzz = 8)
  im <- image_border(im, "white", "20x20")
  if (image_info(im)$width > 4800) im <- image_resize(im, "4800x")
  out <- file.path(tmp, paste0(key, ".png")); image_write(im, out)
  info <- image_info(im); list(path = out, asp = info$width / info$height)
}
IM <- lapply(setNames(names(figs), names(figs)), prep)

x <- read_pptx(file.path(runs, "slides", "V2_before_figures.pptx"))
while (length(x) > 3) x <- remove_slide(x, index = length(x))
master <- layout_summary(x)$master[1]
W <- 13.333; H <- 7.5; MX <- 0.2; GAP <- 0.12; TH <- 0.55

new_slide <- function(x, title) {
  x <- add_slide(x, layout = "Title Only", master = master)
  ph_with(x, fpar(ftext(title, fp_text(font.size = 26, bold = TRUE, color = "#172E40"))),
          location = ph_location(left = MX, top = 0.05, width = W - 2 * MX, height = TH))
}
put <- function(x, key, l, t, w, h) {
  asp <- IM[[key]]$asp
  if (w / h > asp) { w2 <- h * asp; l <- l + (w - w2) / 2; w <- w2 } else { h2 <- w / asp; t <- t + (h - h2) / 2; h <- h2 }
  ph_with(x, external_img(IM[[key]]$path, width = w, height = h), location = ph_location(left = l, top = t, width = w, height = h))
}
# Columns of stacked figures, each column filling the slide height.
columns <- function(x, cols, wtot = W - 2 * MX, l0 = MX) {
  y0 <- TH + 0.1; htot <- H - y0 - 0.1
  wd <- sapply(cols, function(cc) (htot - GAP * (length(cc) - 1)) / sum(sapply(cc, function(k) 1 / IM[[k]]$asp)))
  tot <- sum(wd) + GAP * (length(cols) - 1); sc <- min(1, wtot / tot); wd <- wd * sc
  tot <- sum(wd) + GAP * (length(cols) - 1); l <- l0 + (wtot - tot) / 2
  for (i in seq_along(cols)) {
    used <- sum(sapply(cols[[i]], function(k) wd[i] / IM[[k]]$asp)) + GAP * (length(cols[[i]]) - 1)
    t <- y0 + (htot - used) / 2
    for (k in cols[[i]]) { h <- wd[i] / IM[[k]]$asp; x <- put(x, k, l, t, wd[i], h); t <- t + h + GAP }
    l <- l + wd[i] + GAP
  }
  x
}
# Rows of side-by-side figures, each row filling the slide width.
rows <- function(x, rws) {
  y0 <- TH + 0.1; wtot <- W - 2 * MX; htot <- H - y0 - 0.1
  hs <- sapply(rws, function(r) (wtot - GAP * (length(r) - 1)) / sum(sapply(r, function(k) IM[[k]]$asp)))
  tot <- sum(hs) + GAP * (length(rws) - 1); hs <- hs * min(1, htot / tot)
  tot <- sum(hs) + GAP * (length(rws) - 1); t <- y0 + (htot - tot) / 2
  for (i in seq_along(rws)) {
    wr <- sum(sapply(rws[[i]], function(k) IM[[k]]$asp * hs[i])) + GAP * (length(rws[[i]]) - 1)
    l <- MX + (wtot - wr) / 2
    for (k in rws[[i]]) { w <- IM[[k]]$asp * hs[i]; x <- put(x, k, l, t, w, hs[i]); l <- l + w + GAP }
    t <- t + hs[i] + GAP
  }
  x
}
ft <- function(d, fs = 12) {
  flextable(d) |> fontsize(size = fs, part = "all") |> bold(part = "header") |>
    bold(j = 1) |> bg(bg = "#172E40", part = "header") |> color(color = "white", part = "header") |>
    autofit()
}

# Slides 4-9
x <- new_slide(x, "Figure 1A-D. Class overlap, sibling isoforms and biotypes") |> rows(list(c("1a", "1b"), c("1c", "1d")))
x <- new_slide(x, "Figure 1E-F. Pathways and promoter targeting") |> columns(list("1e", c("1f", "S1")))
x <- new_slide(x, "Figure 2A-C. Promoter networks and TF targeting") |> columns(list("2a", c("2b", "2c")))
x <- new_slide(x, "Figure 2E. Differential usage hits") |> columns(list("2e", "U1"))

x <- new_slide(x, "Sibling usage at hits and sex-chromosome controls") |> columns(list("U2"), wtot = 7.0)
diag <- fread(file.path(us, "autosomal_followup", "sex_chromosome_count_diagnostics.csv"))
d1 <- diag[order(gene, sex), .(`Gene · tissue` = paste(gene, tissue, sep = " · "), Sex = sex, Donors = donors,
                               `Median CPM` = sprintf("%.2f", median_cpm), `>=1 CPM` = sprintf("%d/%d", at_least_one_cpm, donors))]
x <- ph_with(x, ft(d1, 12), location = ph_location(left = 7.4, top = TH + 0.2))
ov <- fread(file.path(us, "autosomal_followup", "sex_chromosome_sequence_overlap.csv"))
d2 <- ov[, .(Transcript = transcript_id, Gene = gene, Windows = format(distinct_windows, big.mark = ","), Shared = shared_with_other_gene)]
x <- ph_with(x, ft(d2, 12), location = ph_location(left = 7.4, top = TH + 2.5))

x <- new_slide(x, "Cross-reference with published isoTWAS results")
iso <- fread(file.path(res, "5_cancer_crossref", "isotwas_lookup", "cancer_isoTWAS_candidate_gene_rows.csv"))
ex <- iso[gene_symbol == "MAP4" & match_level == "Exact version"]
gene <- fread(file.path(res, "5_cancer_crossref", "isotwas_lookup", "cancer_TWAS_gene_rows.csv"))[1]
d3 <- rbind(
  ex[, .(Candidate = paste(gene_symbol, transcript_id), `Usage tissue` = tissue, `Published model` = gsub("_", " ", Tissue), Outcome,
         `Adj. P / FDR` = sprintf("%.5f", `Screening Adjusted P`), `Perm. P` = sprintf("%.4f", `Permutation P`),
         PIP = sprintf("%.3f", PIP), Match = "Exact transcript")],
  gene[, .(Candidate = paste(gene_symbol, transcript_id), `Usage tissue` = tissue, `Published model` = gsub("_", " ", Tissue), Outcome,
           `Adj. P / FDR` = sprintf("%.4f", FDR), `Perm. P` = sprintf("%.4f", `Permutation P`), PIP = "-", Match = "Gene only")])
x <- ph_with(x, ft(d3, 14), location = ph_location(left = 0.3, top = TH + 0.3))
x <- ph_with(x, fpar(ftext("MAP4 ENST00000439356.2 was the only exact isoform match among 17 candidates. The usage association was in brain, the published model is in spleen, and prostate cancer occurs only in males: a hypothesis for follow-up. A chance expectation is still needed.",
                           fp_text(font.size = 17, color = "#172E40"))),
             location = ph_location(left = 0.3, top = 3.6, width = W - 0.6, height = 2))

# One slide per figure, then everything together
for (k in c("1a", "1b", "1c", "1d", "1e", "1f", "S1", "2a", "2b", "2c", "2e", "2f", "U1", "U2"))
  x <- new_slide(x, figs[[k]][2]) |> rows(list(k))
x <- new_slide(x, "Figures 1 and 2 together") |> rows(list(c("P1", "P2")))
print(x, target = file.path(runs, "slides", "V2.pptx"))
