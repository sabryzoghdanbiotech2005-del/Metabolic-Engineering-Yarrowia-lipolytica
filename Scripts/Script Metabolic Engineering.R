getwd() 
setwd("C:/Users/SIRA/OneDrive/Desktop/Biofeul Genetic & Bioinformatics/BioModels-search-results_20261112-1841")

# =====================================================================
# In-silico metabolic engineering on the REAL Yarrowia lipolytica model
# iMK735 (Kavscek et al. 2015, BioModels MODEL1510060001) - pure R
#
# The script reads the SBML file itself (xml2) and solves FBA / pFBA / FVA
# with GLPK (Rglpk), so it does NOT depend on sybil or cobrar.
#
# What it does (all pathways at once, because FBA solves the whole network):
#   1. Load model + define medium
#   2. Strains: WT -> ACC1 OE -> + beta-oxidation KO -> + transhydrogenase
#   3. Single-gene KO scan over ALL genes (growth + lipid)
#   4. Production envelope, strain comparison, flux map
#   5. Effect of a knockout on ALL other reactions
#   6. FSEOF-like scan: what to overexpress / down-regulate
#   7. NADPH / NADH supply budget (redox balance)
#   8. FVA (flux ranges)
#
# Install once:
#   install.packages(c("xml2", "Rglpk", "slam", "Matrix", "ggplot2"))
#   (Rglpk needs the GLPK library: Windows/macOS binaries include it;
#    on Linux run  sudo apt install libglpk-dev  first)
# Run:
#   Rscript fba_iMK735.R MODEL1510060001.xml        (or source() it in RStudio)
# =====================================================================

getwd() 
setwd("C:/Users/SIRA/OneDrive/Desktop/Biofeul Genetic & Bioinformatics/BioModels-search-results_20261112-1841")

suppressPackageStartupMessages({
  library(xml2); library(Rglpk); library(slam); library(Matrix); library(ggplot2)})

args <- commandArgs(trailingOnly = TRUE)
MODEL_PATH <- if (length(args) > 0) args[1] else "MODEL1510060001.xml"
OUT <- "results_iMK735_R"
dir.create(OUT, showWarnings = FALSE)

BIOMASS <- "biomass_20"   # biomass equation with 20% lipid (also _40, _60, _80, _WOtag)
LIPID   <- "EX_tag_e_"    # TAG export = lipid production objective
GLC_UPTAKE  <- 10         # mmol/gDW/h
GROWTH_FRAC <- 0.5        # keep >= 50% of WT growth while maximising lipid
ACC_RATE_LIMITING <- TRUE # reproduces the textbook case: ACC is rate-limiting in WT
EPS <- 0.9999             # numerical safety factor for lower bounds

# 1 model "unit" of TAG (triglyc_SC) = C5160H9566O600 = 100 TAG molecules
TAG_G_PER_UNIT <- (5160 * 12.011 + 9566 * 1.008 + 600 * 15.999) / 1000
GLC_G_PER_MMOL <- 180.156 / 1000
lipid_yield <- function(flux) flux * TAG_G_PER_UNIT / (GLC_UPTAKE * GLC_G_PER_MMOL)  # g TAG / g glucose

# ---------------------------------------------------------------------
# 1) Read SBML (level 2, COBRA-style: bounds in kineticLaw, GPR in notes)
# ---------------------------------------------------------------------
read_sbml <- function(path) {
  doc <- read_xml(path); xml_ns_strip(doc)
  sp   <- xml_find_all(doc, "//listOfSpecies/species")
  # species flagged boundaryCondition="true" (the *_b reservoirs) are external: no mass balance
  mets <- sub("^M_", "", xml_attr(sp, "id")[xml_attr(sp, "boundaryCondition") != "true"])
  rx   <- xml_find_all(doc, "//listOfReactions/reaction")
  n <- length(rx)
  ids   <- sub("^R_", "", xml_attr(rx, "id"))
  names <- sub("^R_", "", xml_attr(rx, "name"))
  TI <- vector("list", n); TJ <- vector("list", n); TV <- vector("list", n)
  lb <- ub <- numeric(n); rule <- character(n)
  getpar <- function(r, id) {
    nd <- xml_find_first(r, paste0(".//parameter[@id='", id, "']"))
    if (inherits(nd, "xml_missing")) NA_real_ else as.numeric(xml_attr(nd, "value"))
  }
  for (j in seq_len(n)) {
    r <- rx[[j]]
    for (side in c("Reactants", "Products")) {
      refs <- xml_find_all(r, paste0("./listOf", side, "/speciesReference"))
      if (length(refs)) {
        sid <- sub("^M_", "", xml_attr(refs, "species"))
        st  <- suppressWarnings(as.numeric(xml_attr(refs, "stoichiometry"))); st[is.na(st)] <- 1
        k <- match(sid, mets); keep <- !is.na(k)          # drop boundary species
        TI[[j]] <- c(TI[[j]], k[keep])
        TV[[j]] <- c(TV[[j]], (if (side == "Reactants") -st else st)[keep])
        TJ[[j]] <- c(TJ[[j]], rep(j, sum(keep)))
      }
    }
    lb[j] <- getpar(r, "LOWER_BOUND"); ub[j] <- getpar(r, "UPPER_BOUND")
    ps <- xml_text(xml_find_all(r, "./notes//*[local-name()='p']"))
    ga <- ps[grepl("^\\s*GENE_ASSOCIATION", ps)]
    rule[j] <- if (length(ga)) trimws(gsub("\\s+", " ", sub("^\\s*GENE_ASSOCIATION:", "", ga[1]))) else ""
  }
  lb[is.na(lb)] <- -1000; ub[is.na(ub)] <- 1000
  S <- sparseMatrix(i = unlist(TI), j = unlist(TJ), x = unlist(TV), dims = c(length(mets), n))
  make_model(mets, ids, names, S, lb, ub, rule)
}

make_model <- function(mets, ids, names, S, lb, ub, rule) {
  tr <- summary(S)                                   # triplets (duplicates already summed)
  list(mets = mets, ids = ids, names = names, S = S, m = nrow(S), n = ncol(S),
       ti = tr$i, tj = tr$j, tv = tr$x, lb = lb, ub = ub, rule = rule,
       mat = simple_triplet_matrix(tr$i, tr$j, tr$x, nrow = nrow(S), ncol = ncol(S)))
}

model <- read_sbml(MODEL_PATH)

# gene -> reaction map and parsed gene rules (for fast knockouts)
tokens <- function(rule) setdiff(regmatches(rule, gregexpr("[A-Za-z0-9_.]+", rule))[[1]], c("and", "or"))
rule_toks <- lapply(model$rule, function(r) if (r == "") character(0) else tokens(r))
rule_expr <- lapply(model$rule, function(r) {
  if (r == "") return(NULL)
  parse(text = gsub("\\bor\\b", "|", gsub("\\band\\b", "&", r)))[[1]]
})
all_genes <- sort(unique(unlist(rule_toks)))
gene2rx <- lapply(all_genes, function(g) which(vapply(rule_toks, function(t) g %in% t, logical(1))))
names(gene2rx) <- all_genes
cat(sprintf("Loaded %s: %d reactions, %d metabolites, %d genes\n",
            basename(MODEL_PATH), model$n, model$m, length(all_genes)))

rid <- function(m, id) { i <- match(id, m$ids); if (is.na(i)) stop("Unknown reaction: ", id); i }

# ---- medium: uptake of each nutrient is the lower bound of EX_<met>_e_
medium <- c(EX_glc_e_ = -GLC_UPTAKE, EX_o2_e_ = -1000, EX_nh4_e_ = -1000, EX_pi_e_ = -1000,
            EX_so4_e_ = -1000, EX_h2o_e_ = -1000, EX_h_e_ = -1000, EX_co2_e_ = -1000,
            EX_k_e_ = -1000, EX_na1_e_ = -1000)
for (k in names(medium)) model$lb[rid(model, k)] <- medium[[k]]

ACC <- "ACCOACr"; ACC_GENE <- "YALI0C11407g"      # acetyl-CoA carboxylase (ACC1)
ZWF_GENE <- "YALI0E22649g"                         # glucose-6-phosphate dehydrogenase (G6PDH2)
BOX_RXNS <- c("ACOAO4p", "ACOAO5p", "ACOAO6p", "ACOAO7p", "ACOAO8p", "ACOAO9p")  # peroxisomal beta-ox
# PEX10 is not a metabolic gene, so it is not in iMK735. Blocking the acyl-CoA oxidase
# genes (POX family) of peroxisomal beta-oxidation has the same metabolic effect.
BOX_GENES <- sort(unique(unlist(rule_toks[match(BOX_RXNS, model$ids)])))

# ---------------------------------------------------------------------
# 2) LP engines: FBA, pFBA, FVA
# ---------------------------------------------------------------------
lp_solve <- function(m, cvec, maximize = TRUE, lb = m$lb, ub = m$ub) {
  r <- suppressWarnings(Rglpk_solve_LP(
    cvec, m$mat, rep("==", m$m), rep(0, m$m),
    bounds = list(lower = list(ind = seq_len(m$n), val = lb),
                  upper = list(ind = seq_len(m$n), val = ub)), max = maximize))
  list(ok = r$status == 0, val = r$optimum, v = r$solution)
}
unit <- function(m, id) { e <- numeric(m$n); e[rid(m, id)] <- 1; e }

# parsimonious FBA: minimise sum |v| under the current bounds (v and t >= |v|)
pfba_lp <- function(m, lb = m$lb, ub = m$ub) {
  n <- m$n; M <- m$m
  ti <- c(m$ti, M + seq_len(n), M + seq_len(n), M + n + seq_len(n), M + n + seq_len(n))
  tj <- c(m$tj, n + seq_len(n), seq_len(n),     n + seq_len(n),     seq_len(n))
  tv <- c(m$tv, rep(1, n),      rep(-1, n),     rep(1, n),          rep(1, n))
  mat <- simple_triplet_matrix(ti, tj, tv, nrow = M + 2 * n, ncol = 2 * n)
  r <- suppressWarnings(Rglpk_solve_LP(
    c(rep(0, n), rep(1, n)), mat, c(rep("==", M), rep(">=", 2 * n)), rep(0, M + 2 * n),
    bounds = list(lower = list(ind = seq_len(2 * n), val = c(lb, rep(0, n))),
                  upper = list(ind = seq_len(n), val = ub)), max = FALSE))
  if (r$status != 0) return(NULL)
  setNames(r$solution[seq_len(n)], m$ids)
}

max_growth <- function(m) { r <- lp_solve(m, unit(m, BIOMASS)); if (r$ok) r$val else 0 }

# max lipid with growth >= growth_lb; optionally return a parsimonious flux map
max_lipid <- function(m, growth_lb, flux = FALSE) {
  lb <- m$lb; lb[rid(m, BIOMASS)] <- growth_lb * EPS
  r <- lp_solve(m, unit(m, LIPID), TRUE, lb = lb)
  if (!r$ok) return(list(lipid = 0, flux = NULL))
  if (!flux) return(list(lipid = r$val, flux = NULL))
  lb[rid(m, LIPID)] <- r$val * EPS
  list(lipid = r$val, flux = pfba_lp(m, lb = lb))
}

# ---------------------------------------------------------------------
# 3) Genetic modifications
# ---------------------------------------------------------------------
eval_rule <- function(j, ko) {
  env <- as.list(setNames(!(rule_toks[[j]] %in% ko), rule_toks[[j]]))
  isTRUE(eval(rule_expr[[j]], env))
}
knock_out <- function(m, genes) {
  unknown <- setdiff(genes, all_genes); if (length(unknown)) stop("Unknown gene: ", unknown[1])
  for (j in unique(unlist(gene2rx[genes]))) if (!eval_rule(j, genes)) { m$lb[j] <- 0; m$ub[j] <- 0 }
  m
}
add_transhydrogenase <- function(m) {
  # heterologous pntAB-like transhydrogenase: NADH + NADP+ -> NAD+ + NADPH (cytosol, no energy cost)
  col <- m$n + 1
  S <- cbind(m$S, Matrix(0, m$m, 1, sparse = TRUE))
  S[match(c("nadh_c", "nadp_c", "nad_c", "nadph_c"), m$mets), col] <- c(-1, -1, 1, 1)
  make_model(m$mets, c(m$ids, "TH_het"), c(m$names, "heterologous transhydrogenase (in-silico)"),
             S, c(m$lb, 0), c(m$ub, 1000), c(m$rule, ""))
}

# ---------------------------------------------------------------------
# 4) Reference state + strains
# ---------------------------------------------------------------------
lb0 <- model$lb; lb0[rid(model, BIOMASS)] <- 1                       # dummy, replaced below
g0 <- max_growth(model)
lbw <- model$lb; lbw[rid(model, BIOMASS)] <- g0 * (1 - 1e-6)
wt_flux <- pfba_lp(model, lb = lbw)
acc_wt_flux <- wt_flux[[ACC]]
cat(sprintf("WT max growth = %.4f 1/h ; ACC flux at growth optimum = %.3f\n", g0, acc_wt_flux))
stopifnot(g0 > 0.1)

if (ACC_RATE_LIMITING) model$ub[rid(model, ACC)] <- acc_wt_flux      # enzyme capacity = what WT needs

strains <- list()
strains[["WT"]] <- model
s <- model; s$ub[rid(s, ACC)] <- 1000;           strains[["ACC1 OE"]] <- s
s <- knock_out(s, BOX_GENES);                    strains[["+ beta-ox KO (POX)"]] <- s
s <- add_transhydrogenase(s);                    strains[["+ transhydrogenase"]] <- s
bg_name <- "+ transhydrogenase"

# ---------------------------------------------------------------------
# 5) Single-gene knockout scan of the whole genome
# ---------------------------------------------------------------------
ko_scan <- function(bg) {
  g_bg <- max_growth(bg)
  l_bg <- max_lipid(bg, GROWTH_FRAC * g_bg)$lipid
  rows <- vector("list", length(all_genes))
  for (i in seq_along(all_genes)) {
    gname <- all_genes[i]
    mk <- knock_out(bg, gname)
    g <- max_growth(mk)
    l <- if (g >= GROWTH_FRAC * g_bg) max_lipid(mk, GROWTH_FRAC * g_bg)$lipid else 0
    rows[[i]] <- data.frame(gene = gname, growth_ratio = g / g_bg,
                            lipid_ratio = if (l_bg > 0) l / l_bg else NA,
                            reactions = substr(paste(model$ids[gene2rx[[gname]]], collapse = ","), 1, 80))
    if (i %% 100 == 0) cat(sprintf("  ...%d / %d genes\n", i, length(all_genes)))
  }
  list(tab = do.call(rbind, rows), g_bg = g_bg, l_bg = l_bg)
}
cat("Running single-gene knockout scan over all genes...\n")
sc <- ko_scan(strains[[bg_name]]); scan <- sc$tab
scan$essential <- scan$growth_ratio < 1e-3
write.csv(scan[order(-scan$lipid_ratio), ], file.path(OUT, "single_gene_KO_scan.csv"), row.names = FALSE)
cand <- scan[scan$growth_ratio > 0.5 & !is.na(scan$lipid_ratio) & scan$lipid_ratio > 1.001, ]
cand <- cand[order(-cand$lipid_ratio), ]
cat(sprintf("  essential genes: %d / %d\n  KOs that increase lipid (growth kept): %d\n",
            sum(scan$essential), nrow(scan), nrow(cand)))
if (nrow(cand) > 0) {
  best <- cand[1, ]
  cat(sprintf("  best KO: %s (%s) lipid x%.3f\n", best$gene, best$reactions, best$lipid_ratio))
  strains[[paste("+ KO", best$gene)]] <- knock_out(strains[[bg_name]], best$gene)
}

# ---------------------------------------------------------------------
# 6) Strain comparison + production envelope + flux table
# ---------------------------------------------------------------------
rows <- list(); env <- list(); flux_tab <- list()
for (nm in names(strains)) {
  m <- strains[[nm]]
  g <- max_growth(m)
  r50 <- max_lipid(m, GROWTH_FRAC * g0, flux = TRUE)
  l0  <- max_lipid(m, 0)$lipid
  rows[[nm]] <- data.frame(strain = nm, max_growth = g, lipid_at_50pct_growth = r50$lipid,
                           TAG_g_per_g_glc_at_50pct = lipid_yield(r50$lipid),
                           lipid_max_no_growth = l0, TAG_g_per_g_glc_max = lipid_yield(l0))
  flux_tab[[nm]] <- if (is.null(r50$flux)) setNames(rep(0, m$n), m$ids) else r50$flux
  for (f in seq(0, 1, by = 0.1))
    env[[length(env) + 1]] <- data.frame(strain = nm, growth = f * g,
                                         yield = lipid_yield(max_lipid(m, f * g)$lipid))
}
res <- do.call(rbind, rows); rownames(res) <- NULL
write.csv(res, file.path(OUT, "strain_comparison.csv"), row.names = FALSE)
cat("\n=== Strain comparison ===\n"); print(format(res, digits = 4), row.names = FALSE)

res$strain <- factor(res$strain, levels = res$strain)
long <- rbind(data.frame(strain = res$strain, metric = "Max growth (1/h)", value = res$max_growth),
              data.frame(strain = res$strain, metric = "TAG yield, growth >= 50% (g/g glc)",
                         value = res$TAG_g_per_g_glc_at_50pct),
              data.frame(strain = res$strain, metric = "TAG yield, no growth req. (g/g glc)",
                         value = res$TAG_g_per_g_glc_max))
p1 <- ggplot(long, aes(strain, value, fill = metric)) + geom_col(show.legend = FALSE) +
  facet_wrap(~metric, scales = "free_y", ncol = 3) + theme_bw() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 7)) + labs(x = NULL, y = NULL,
                                                                            title = "Effect of genetic modifications")
ggsave(file.path(OUT, "01_strain_comparison.png"), p1, width = 12, height = 4.5, dpi = 200)

env <- do.call(rbind, env); env$strain <- factor(env$strain, levels = names(strains))
p2 <- ggplot(env, aes(growth, yield, colour = strain)) + geom_line(linewidth = 1) + geom_point() +
  labs(title = "Production envelope: growth vs lipid", x = "Growth rate (1/h)",
       y = "Max TAG yield (g / g glucose)") + theme_bw()
ggsave(file.path(OUT, "02_production_envelope.png"), p2, width = 8, height = 5, dpi = 200)

# ---- flux map: reactions that change most between strains
all_ids <- unique(unlist(lapply(flux_tab, names)))            # TH_het exists only in some strains
F <- sapply(flux_tab, function(v) { x <- setNames(rep(0, length(all_ids)), all_ids); x[names(v)] <- v; x })
write.csv(round(F, 5), file.path(OUT, "flux_all_reactions.csv"))
spread <- apply(F, 1, function(x) max(x) - min(x))
top <- names(sort(spread, decreasing = TRUE)); top <- head(top[!grepl("^EX_", top)], 25)
lab <- function(ids) paste0(ids, " | ", substr(model$names[match(ids, model$ids)], 1, 32))
hm <- expand.grid(reaction = lab(top), strain = colnames(F), stringsAsFactors = FALSE)
hm$flux <- as.vector(F[top, ]); hm$val <- sign(hm$flux) * log10(1 + abs(hm$flux))
hm$reaction <- factor(hm$reaction, levels = rev(lab(top))); hm$strain <- factor(hm$strain, levels = colnames(F))
p3 <- ggplot(hm, aes(strain, reaction, fill = val)) + geom_tile(colour = "white") +
  scale_fill_gradient2(low = "steelblue", mid = "white", high = "tomato", name = "signed\nlog10(1+|flux|)") +
  labs(title = "Most-changed reactions across strains (lipid max, growth >= 50%)", x = NULL, y = NULL) +
  theme_minimal() + theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 7),
                          axis.text.y = element_text(size = 6))
ggsave(file.path(OUT, "03_flux_map.png"), p3, width = 9, height = 8, dpi = 200)

# ---------------------------------------------------------------------
# 7) What happens everywhere if I knock out gene X?   (background: ACC1 OE)
# ---------------------------------------------------------------------
bg <- strains[["ACC1 OE"]]
ko_sets <- list("ZWF1 (G6PDH2)" = ZWF_GENE, "ACC1" = ACC_GENE, "POX genes (beta-ox)" = BOX_GENES)
ref <- max_lipid(bg, GROWTH_FRAC * g0, flux = TRUE)
eff <- list()
for (label in names(ko_sets)) {
  mk <- knock_out(bg, ko_sets[[label]])
  g <- max_growth(mk)
  if (g < GROWTH_FRAC * g0) {
    cat(sprintf("KO %s: growth %.3f 1/h -> essential / too slow\n", label, g)); next
  }
  r <- max_lipid(mk, GROWTH_FRAC * g0, flux = TRUE)
  d <- r$flux - ref$flux; d <- d[!grepl("^EX_", names(d))]
  d <- d[order(-abs(d))][1:12]
  eff[[label]] <- data.frame(knockout = sprintf("KO %s\nlipid x%.3f vs ACC1 OE", label, r$lipid / ref$lipid),
                             reaction = names(d), delta = as.numeric(d))
  cat(sprintf("KO %s: growth %.3f, lipid %.4f g/g (ref %.4f)\n", label, g,
              lipid_yield(r$lipid), lipid_yield(ref$lipid)))
}
if (length(eff)) {
  eff <- do.call(rbind, eff)
  write.csv(eff, file.path(OUT, "knockout_effects_top.csv"), row.names = FALSE)
  p4 <- ggplot(eff, aes(reorder(reaction, abs(delta)), delta)) + geom_col(fill = "steelblue") +
    coord_flip() + facet_wrap(~knockout, scales = "free") + theme_bw() +
    labs(title = "Change in flux after single-gene knockout", x = NULL, y = "delta flux (KO - reference)")
  ggsave(file.path(OUT, "04_knockout_effects.png"), p4, width = 12, height = 5, dpi = 200)
}

# ---- KO scan plot
scan$class <- ifelse(scan$essential, "essential", "non-essential")
p5 <- ggplot(scan, aes(growth_ratio, lipid_ratio, colour = class)) + geom_point(alpha = .6, size = 1.5) +
  geom_hline(yintercept = 1, colour = "grey60") + geom_vline(xintercept = 1, colour = "grey60") +
  labs(title = paste("Single-gene KO scan, background:", bg_name),
       x = "growth after KO / reference", y = "lipid after KO / reference") + theme_bw()
if (nrow(cand) > 0)
  p5 <- p5 + geom_text(data = head(cand, 6), aes(label = gene), size = 2.5, vjust = -0.6, colour = "black")
ggsave(file.path(OUT, "05_KO_scan.png"), p5, width = 7, height = 6, dpi = 200)

# ---------------------------------------------------------------------
# 8) FSEOF-like scan: reactions that rise / fall as lipid output is enforced
# ---------------------------------------------------------------------
fs_bg <- strains[["+ beta-ox KO (POX)"]]
Lmax <- max_lipid(fs_bg, 0)$lipid
cols <- list()
for (L in seq(0.1, 0.9, length.out = 9) * Lmax) {
  lb <- fs_bg$lb; lb[rid(fs_bg, LIPID)] <- L * EPS
  r <- lp_solve(fs_bg, unit(fs_bg, BIOMASS), TRUE, lb = lb)
  if (!r$ok) next
  lb[rid(fs_bg, BIOMASS)] <- r$val * EPS
  v <- pfba_lp(fs_bg, lb = lb); if (!is.null(v)) cols[[length(cols) + 1]] <- v
}
FS <- do.call(cbind, cols); FS <- FS[!grepl("^EX_", rownames(FS)), , drop = FALSE]
idx <- seq_len(ncol(FS))
sl <- apply(FS, 1, function(y) { sc <- max(abs(y)); if (sc > 1e-6) cov(idx, y / sc) / var(idx) else NA })
fs <- data.frame(reaction = names(sl), slope = as.numeric(sl),
                 name = substr(model$names[match(names(sl), model$ids)], 1, 45),
                 genes = substr(model$rule[match(names(sl), model$ids)], 1, 50),
                 max_abs_flux = apply(FS, 1, function(y) max(abs(y))), stringsAsFactors = FALSE)
fs <- fs[!is.na(fs$slope), ]
fs$action <- ifelse(fs$slope > 0.01, "increase (overexpress)",
                    ifelse(fs$slope < -0.01, "decrease (KO / down-regulate)", "no change"))
fs <- fs[order(fs$slope), ]
write.csv(fs, file.path(OUT, "fseof_targets_all.csv"), row.names = FALSE)
# practical list: gene-associated, non-transport reactions that carry real flux
is_tr <- grepl("t2|tm|tp|_tr", fs$reaction) | grepl("transport", fs$name, ignore.case = TRUE)
fs <- fs[fs$genes != "" & !is_tr & fs$max_abs_flux > 1, ]
write.csv(fs, file.path(OUT, "fseof_targets.csv"), row.names = FALSE)
sel <- rbind(head(fs, 10), tail(fs, 15))
sel$lab <- factor(paste0(sel$reaction, " | ", substr(sel$name, 1, 28)), levels = paste0(sel$reaction, " | ", substr(sel$name, 1, 28)))
p6 <- ggplot(sel, aes(lab, slope, fill = slope > 0)) + geom_col(show.legend = FALSE) + coord_flip() +
  scale_fill_manual(values = c("TRUE" = "tomato", "FALSE" = "steelblue")) + theme_bw() +
  labs(title = "FSEOF-like targets (red: overexpress, blue: down-regulate / KO)",
       x = NULL, y = "normalised flux slope vs enforced lipid output") + theme(axis.text.y = element_text(size = 7))
ggsave(file.path(OUT, "06_fseof_targets.png"), p6, width = 8, height = 8, dpi = 200)
cat("\nTop overexpression candidates (FSEOF-like):\n")
print(tail(fs[, c("reaction", "name", "genes", "slope")], 15), row.names = FALSE)

# ---------------------------------------------------------------------
# 9) Redox budget: who supplies NADPH / NADH in each strain
# ---------------------------------------------------------------------
budget <- function(m, v, met_ids, top_n = 5) {          # uses the strain's own stoichiometry
  rows <- match(met_ids, m$mets)
  contrib <- as.matrix(m$S[rows, , drop = FALSE]) * rep(v[m$ids], each = length(rows))
  tot <- colSums(pmax(contrib, 0)); names(tot) <- m$ids
  tot <- sort(tot[tot > 1e-6], decreasing = TRUE)
  k <- min(top_n, length(tot))
  c(tot[seq_len(k)], others = sum(tot[-seq_len(k)]))
}
plots <- list()
for (cof in c("NADPH", "NADH")) {
  mets <- if (cof == "NADPH") c("nadph_c", "nadph_m") else c("nadh_c", "nadh_m")
  plots[[cof]] <- do.call(rbind, lapply(colnames(F), function(nm) {
    b <- budget(strains[[nm]], F[, nm], mets)
    data.frame(cofactor = cof, strain = nm, source = names(b), flux = as.numeric(b))
  }))
}
rb <- do.call(rbind, plots); rb$strain <- factor(rb$strain, levels = colnames(F))
write.csv(rb, file.path(OUT, "redox_budget.csv"), row.names = FALSE)
p7 <- ggplot(rb, aes(strain, flux, fill = source)) + geom_col() + facet_wrap(~cofactor, scales = "free_y") +
  theme_bw() + theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 7)) +
  labs(title = "NADPH / NADH production by reaction", x = NULL, y = "mmol/gDW/h")
ggsave(file.path(OUT, "07_redox_budget.png"), p7, width = 12, height = 5, dpi = 200)

# ---------------------------------------------------------------------
# 10) FVA for the most-changed reactions (final strain)
# ---------------------------------------------------------------------
final_name <- names(strains)[length(strains)]; fm <- strains[[final_name]]
Lopt <- max_lipid(fm, GROWTH_FRAC * g0)$lipid
lb <- fm$lb; lb[rid(fm, BIOMASS)] <- GROWTH_FRAC * g0 * EPS; lb[rid(fm, LIPID)] <- 0.9 * Lopt
fva <- do.call(rbind, lapply(head(top, 15), function(r) {
  c1 <- unit(fm, r)
  data.frame(reaction = r, minimum = lp_solve(fm, c1, FALSE, lb = lb)$val,
             maximum = lp_solve(fm, c1, TRUE, lb = lb)$val)
}))
write.csv(fva, file.path(OUT, "fva_final_strain.csv"), row.names = FALSE)
p8 <- ggplot(fva, aes(y = reorder(reaction, maximum))) +
  geom_linerange(aes(xmin = minimum, xmax = maximum), linewidth = 2, colour = "darkgreen") +
  labs(title = paste("FVA -", final_name, "(lipid >= 90% of max, growth >= 50%)"),
       x = "flux range", y = NULL) + theme_bw()
ggsave(file.path(OUT, "08_FVA.png"), p8, width = 8, height = 5, dpi = 200)

cat(sprintf("\nDone. Tables and figures are in ./%s/\n", OUT))


# =====================================================================
# Improved flux map: selected reactions grouped by pathway, with the
# real flux values written in every tile.
# It only READS the table produced by fba_iMK735.R, so no re-run of the
# FBA is needed:
#     Rscript plot_flux_map_improved.R results_iMK735_R/flux_all_reactions.csv
# =====================================================================
suppressPackageStartupMessages(library(ggplot2))

args <- commandArgs(trailingOnly = TRUE)
csv  <- if (length(args) > 0) args[1] else "results_iMK735_R/flux_all_reactions.csv"
F <- read.csv(csv, row.names = 1, check.names = FALSE)

# reaction, label, pathway group, flip (-1 = reaction is written backwards in the model,
# so its sign is flipped here to make "positive = normal physiological direction")
sel <- data.frame(
  rxn = c("PGI", "G6PDH2", "GND", "RPE",
          "TH_het", "NADH2_u6cm", "NADH2_u6m",
          "GAPD", "PGK", "PGM", "ENO", "PYK",
          "PDHm", "CSm", "CYOR_u6m", "ATPS3m",
          "ATPCitL", "ACCOACr", "FAS160COA", "EX_tag_e_"),
  label = c("PGI  G6P -> F6P (negative = F6P returns to G6P)", "G6PDH2  (NADPH)", "GND  (NADPH + CO2)",
            "RPE  ribulose-5P epimerase",
            "TH_het  transhydrogenase (NADH -> NADPH)", "NADH2_u6cm  cytosolic NADH dehydrogenase",
            "NADH2_u6m  mitochondrial NADH dehydrogenase",
            "GAPD", "PGK (sign flipped)", "PGM (sign flipped)", "ENO", "PYK",
            "PDHm  pyruvate dehydrogenase", "CSm  citrate synthase", "CYOR_u6m  complex III",
            "ATPS3m  ATP synthase",
            "ATPCitL  ATP-citrate lyase", "ACCOACr  acetyl-CoA carboxylase (ACC1)", "FAS160COA  fatty acid synthase (C16)",
            "EX_tag_e_  TAG export (lipid product)"),
  group = c(rep("1. Glucose entry / PPP", 4), rep("2. Redox (NADPH / NADH)", 3),
            rep("3. Glycolysis", 5), rep("4. Mitochondria / respiration", 4),
            rep("5. Lipid synthesis", 4)),
  flip = c(rep(1, 8), -1, -1, rep(1, 10)),
  stringsAsFactors = FALSE
)
stopifnot(all(sel$rxn %in% rownames(F)))

d <- do.call(rbind, lapply(seq_len(nrow(sel)), function(i)
  data.frame(label = sel$label[i], group = sel$group[i], strain = colnames(F),
             flux = sel$flip[i] * as.numeric(F[sel$rxn[i], ]))))
d$label  <- factor(d$label,  levels = rev(sel$label))
d$strain <- factor(d$strain, levels = colnames(F))
d$val    <- sign(d$flux) * log10(1 + abs(d$flux))
d$txt    <- ifelse(abs(d$flux) < 1e-9, "0",
                   ifelse(abs(d$flux) < 0.1, formatC(d$flux, format = "g", digits = 2),
                          formatC(d$flux, format = "f", digits = 2)))

p <- ggplot(d, aes(strain, label, fill = val)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = txt), size = 3) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_gradient2(low = "steelblue", mid = "white", high = "tomato", midpoint = 0,
                       name = "signed\nlog10(1+|flux|)") +
  labs(title = "Flux through key reactions (max lipid, growth >= 50% of WT)",
       subtitle = "Numbers = flux in mmol/gDW/h. Colour: red = positive, blue = negative, white = zero.",
       x = NULL, y = NULL) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1),
        strip.text.y.left = element_text(angle = 0, face = "bold", hjust = 1),
        strip.placement = "outside", panel.grid = element_blank())

out <- file.path(dirname(csv), "03_flux_map_improved.png")
ggsave(out, p, width = 10.5, height = 8, dpi = 200)
cat("Saved:", out, "\n")





