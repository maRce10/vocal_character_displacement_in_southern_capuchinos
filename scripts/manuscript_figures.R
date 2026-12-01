# Manuscript figures (PDF, one file per sub-figure, for assembly in Illustrator)
#
# Run from the project root:  Rscript scripts/manuscript_figures.R
# Output: output/manuscript_figures/{pdf,png}/ (+ zip of all PDFs); shown in
# scripts/4_manuscript_figures.qmd
#
# Figure 3            acoustic space (PC1 vs PC2), simple/complex x element/song level
# Figure 4            Step 1 PCA-based models (within vs between populations, IBD)
# Figure 5            Step 1 per-feature models
# Figure 6            Step 2 population-pair contrasts (PCA-based model)
# Figure 7            Step 2 sympatry effect posteriors, all responses
# Supp. Figures 3-4   PCA loadings (element and song level, simple and complex songs)

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggtext)
  library(ggh4x)
  library(ggdist)
  library(dplyr)
  library(brms)
  library(kableExtra)
})

source("./scripts/functions.R")

out_dir <- "./output/manuscript_figures"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

fits <- "./data/processed/fits/"

theme_set(theme_classic(base_size = 12))

# every figure is saved as a vector PDF (editable in Illustrator) and a
# 300 dpi PNG, and registered in ms_figs (used by 4_manuscript_figures.qmd)
dir.create(file.path(out_dir, "pdf"), showWarnings = FALSE)
dir.create(file.path(out_dir, "png"), showWarnings = FALSE)
ms_figs <- data.frame(figure = character(), name = character(), caption = character())

ms_captions <- c(
  Figure_3_simple_songs_A_element_level  = "Simple songs, element-level acoustic space (PC1 vs. PC2). Ellipses: 95%.",
  Figure_3_simple_songs_B_song_level     = "Simple songs, song-level acoustic space (PC1 vs. PC2). Ellipses: 95%.",
  Figure_3_complex_songs_A_element_level = "Complex songs, element-level acoustic space (PC1 vs. PC2). Ellipses: 95%.",
  Figure_3_complex_songs_B_song_level    = "Complex songs, song-level acoustic space (PC1 vs. PC2). Ellipses: 95%.",
  Figure_4_simple_within_vs_between      = "Simple songs: within- vs. between-population difference in PCA-based acoustic distance (posterior, median and 95% CI).",
  Figure_4_complex_within_vs_between     = "Complex songs: within- vs. between-population difference in PCA-based acoustic distance.",
  Figure_4_simple_isolation_by_distance  = "Simple songs: isolation-by-distance slope among populations (PCA-based acoustic distance).",
  Figure_4_complex_isolation_by_distance = "Complex songs: isolation-by-distance slope among populations (PCA-based acoustic distance).",
  Figure_5_simple_within_vs_between      = "Simple songs: within- vs. between-population difference, by acoustic variable (estimate and 95% UI).",
  Figure_5_complex_within_vs_between     = "Complex songs: within- vs. between-population difference, by acoustic variable.",
  Figure_5_simple_isolation_by_distance  = "Simple songs: isolation-by-distance slope, by acoustic variable.",
  Figure_5_complex_isolation_by_distance = "Complex songs: isolation-by-distance slope, by acoustic variable.",
  Figure_6_simple_songs_population_pair_contrasts  = "Simple songs: expected heterospecific acoustic distance for each population pair (posterior, mean and 95% UI).",
  Figure_6_complex_songs_population_pair_contrasts = "Complex songs: expected heterospecific acoustic distance for each population pair.",
  Figure_7_simple_songs_sympatry_posteriors  = "Simple songs: sympatry effect on heterospecific acoustic distance, by response (posterior, median and 95% CI).",
  Figure_7_complex_songs_sympatry_posteriors = "Complex songs: sympatry effect on heterospecific acoustic distance, by response.",
  Supp_Figure_loadings_simple_songs_element_level  = "PCA loadings, simple songs, element level (first 5 PCs; dark bars/black labels = stable loadings).",
  Supp_Figure_loadings_simple_songs_song_level     = "PCA loadings, simple songs, song level.",
  Supp_Figure_loadings_complex_songs_element_level = "PCA loadings, complex songs, element level.",
  Supp_Figure_loadings_complex_songs_song_level    = "PCA loadings, complex songs, song level."
)

save_pdf <- function(p, name, width, height, caption = ms_captions[name]) {
  ggsave(file.path(out_dir, "pdf", paste0(name, ".pdf")), p,
         width = width, height = height, device = grDevices::pdf, useDingbats = FALSE)
  ggsave(file.path(out_dir, "png", paste0(name, ".png")), p,
         width = width, height = height, dpi = 300, bg = "white")
  fig <- sub("^(Supp_Figure|Figure_[0-9]+).*", "\\1", name)
  ms_figs[nrow(ms_figs) + 1, ] <<- c(fig, name, caption)
  invisible(NULL)
}

# ---- shared labels -----------------------------------------------------------

species_lab <- c(
  Hypoxantha = "S. hypoxantha",
  Iberaensis = "S. iberaensis",
  Palustris  = "S. palustris",
  Ruficollis = "S. ruficollis"
)

species_lab_md <- setNames(paste0("*", species_lab, "*"), names(species_lab))

# project palette (viridis "mako", as in the Step 1-2 report figures)
species_cols <- setNames(viridis::mako(4, begin = 0.15, end = 0.85), species_lab)

locality_lab <- c(
  Mar_Chiquita = "MC", MC = "MC",
  Entre_Rios = "ER", ER = "ER",
  Esperanza = "E", E = "E",
  E_Ibera = "EI", EI = "EI",
  Salta = "S", Sal = "S"
)

# response order requested for the manuscript: element-level PCA, song-level
# PCA, then the individual song-level features
feature_order <- c("elm_pca", "song_pca", "meanpeakf", "numelms", "songduration",
                   "songrate", "gapduration", "freqrange", "mst")

clean_feature <- function(x) {
  x <- gsub("^mi", "", x)
  x <- gsub("_sc$", "", x)
  x <- gsub("_distance$", "", x)
  x[x %in% c("acoustic", "acoustic (PCA)")] <- "song_pca"
  x
}

# ---- Figure 3 and Supplementary Figures 3-4: PCAs ----------------------------

elm_vars <- c(
  "Q1.Time..s.", "Q3.Time..s.", "Time.5...s.", "Time.95...s.", "Delta.Time..s.",
  "Dur.90...s.", "IQR.Dur..s.", "Peak.Time..s.", "Center.Time..s.", "Q1.Freq..Hz.",
  "Q3.Freq..Hz.", "Center.Freq..Hz.", "Freq.5...Hz.", "Freq.95...Hz.",
  "Delta.Freq..Hz.", "IQR.BW..Hz.", "BW.90...Hz.", "Max.Freq..Hz.", "Peak.Freq..Hz.",
  "meanfreq", "sd", "freq.median", "freq.Q25", "freq.Q75", "freq.IQR",
  "time.median", "time.Q25", "time.Q75", "time.IQR", "skew", "kurt", "sp.ent",
  "time.ent", "entropy", "sfm", "meandom", "mindom", "maxdom", "dfrange", "modindx",
  "startdom", "enddom", "dfslope", "meanpeakf"
)

song_vars <- c("meanpeakf", "num.elms", "song.duration", "song.rate",
               "gap.duration", "freq.range.Min5toMax95", "mst")

# same reading/filtering as 0_data_preparation.qmd
read_pca_data <- function(song_type, level) {

  coords <- read.csv(sprintf("./data/raw/Coordenadas_individuos_%s_songs.csv", song_type),
                     stringsAsFactors = FALSE)

  if (level == "element") {
    d <- read.csv(sprintf("./data/raw/Sporophila song data_elmt-level plus PCA_%s.csv", song_type),
                  stringsAsFactors = FALSE)
    d <- d[, !grepl("^PC", names(d))]
    d$Population <- d$Lat <- d$Lon <- NULL
    vars <- elm_vars
  } else {
    d <- read.csv(sprintf("./data/raw/Sporophila song data_song-level plus MCP MST and PCA_%s songs.csv", song_type),
                  stringsAsFactors = FALSE)
    vars <- song_vars
  }

  d <- left_join(d, coords, by = "Individual")
  d <- d[, c("Individual", "Lat", "Lon", "species", "Population", "location", "song", vars)]
  d <- d[d$Population != "Pal_ER" & d$Population != "NA" & !is.na(d$Population), ]
  if (level == "element") d <- d[complete.cases(d), ]

  list(dat = d, vars = vars,
       pca = prcomp(d[, vars], center = TRUE, scale. = TRUE))
}

pcas <- list(
  simple_element  = read_pca_data("simple", "element"),
  simple_song     = read_pca_data("simple", "song"),
  complex_element = read_pca_data("complex", "element"),
  complex_song    = read_pca_data("complex", "song")
)

# Figure 3: PC1 vs PC2, species colours, 95% ellipses
plot_acoustic_space <- function(x) {

  pv <- round(summary(x$pca)$importance[2, 1:2] * 100, 1)

  df <- data.frame(PC1 = x$pca$x[, 1], PC2 = x$pca$x[, 2],
                   species = factor(species_lab[as.character(x$dat$species)], levels = species_lab))

  ggplot(df, aes(PC1, PC2, fill = species, colour = species)) +
    geom_point(size = 0.9, alpha = 0.45) +
    stat_ellipse(level = 0.95, linewidth = 1.1) +
    scale_fill_manual(values = species_cols, name = "Species") +
    scale_colour_manual(values = species_cols, name = "Species") +
    labs(x = paste0("PC1 (", pv[1], "%)"), y = paste0("PC2 (", pv[2], "%)")) +
    guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1, linewidth = 1.1))) +
    theme(legend.text = element_text(face = "italic"))
}

fig3_names <- c(simple_element  = "Figure_3_simple_songs_A_element_level",
                simple_song     = "Figure_3_simple_songs_B_song_level",
                complex_element = "Figure_3_complex_songs_A_element_level",
                complex_song    = "Figure_3_complex_songs_B_song_level")

for (n in names(fig3_names)) save_pdf(plot_acoustic_space(pcas[[n]]), fig3_names[n], 6.5, 4.5)

# Supplementary Figures 3-4: loadings of the first 5 PCs (same plot as in
# 0_data_preparation.qmd, bigger, PCs side by side)
escape_markdown <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub("_", "&#95;", x, fixed = TRUE)
  gsub("*", "&#42;", x, fixed = TRUE)
}

plot_loadings <- function(x) {

  pca <- x$pca
  n_pc <- 5
  pca_var <- round(summary(pca)$importance[2, ] * 100, 1)

  rot <- as.data.frame(pca$rotation[, seq_len(n_pc), drop = FALSE])
  st <- stack(rot)
  st$variable <- rownames(rot)
  st$Sign <- ifelse(st$values > 0, "Positive", "Negative")
  st$rotation <- abs(st$values)
  st$ind_var <- paste0(st$ind, " (", pca_var[as.character(st$ind)], "%)")
  st$var_facet <- paste(st$ind, st$variable, sep = "_")

  st <- do.call(rbind, lapply(split(st, st$ind), function(df) {
    df$var_facet <- factor(df$var_facet, levels = df$var_facet[order(df$rotation)])
    df
  }))

  stable_df <- get_stable_loadings(pca, pcs = n_pc, B = 1000, cum_threshold = 0.5,
                                   freq_threshold = 0.5, seed = 123)
  st <- merge(st, stable_df, by = c("variable", "ind"), all.x = TRUE)
  st$stable[is.na(st$stable)] <- FALSE
  st$alpha <- ifelse(st$stable, 1, 0.4)

  st$label_col <- ifelse(
    st$stable,
    paste0("<span style='color:black;'>", escape_markdown(st$variable), "</span>"),
    paste0("<span style='color:gray50;'>", escape_markdown(st$variable), "</span>")
  )
  label_vec <- setNames(st$label_col, st$var_facet)

  ggplot(st, aes(x = var_facet, y = rotation, fill = Sign, alpha = alpha)) +
    geom_col() +
    coord_flip() +
    scale_alpha_identity(guide = NULL) +
    scale_x_discrete(labels = label_vec, name = "Variable") +
    labs(y = "Loading (absolute value)") +
    scale_fill_viridis_d(alpha = 0.7, begin = 0.2, end = 0.8) +
    facet_wrap(~ ind_var, scales = "free_y", nrow = 1) +
    theme(axis.text.y = element_markdown(size = 9), legend.position = "top")
}

supp_names <- c(simple_element  = "Supp_Figure_loadings_simple_songs_element_level",
                simple_song     = "Supp_Figure_loadings_simple_songs_song_level",
                complex_element = "Supp_Figure_loadings_complex_songs_element_level",
                complex_song    = "Supp_Figure_loadings_complex_songs_song_level")

for (n in names(supp_names)) {
  is_elm <- grepl("element", n)
  save_pdf(plot_loadings(pcas[[n]]), supp_names[n],
           width = if (is_elm) 15 else 13, height = if (is_elm) 10 else 4)
}

# ---- Figure 4: Step 1 PCA-based models ---------------------------------------
# the four models are parameterised differently (with/without intercept), so
# extended_summary() showed a different number of terms in each; here every
# panel shows the same two terms: the species-specific effect of interest for
# S. hypoxantha and S. ruficollis

posterior_halfeye <- function(draws_df, xlab) {

  ci <- do.call(rbind, lapply(split(draws_df$value, draws_df$label), function(v) {
    q <- quantile(v, c(0.025, 0.975)); data.frame(lower = q[[1]], upper = q[[2]])
  }))
  ci$label <- rownames(ci)
  ci$credible <- ci$lower > 0 | ci$upper < 0
  draws_df <- merge(draws_df, ci[, c("label", "credible")], by = "label")
  draws_df$label <- factor(draws_df$label, levels = rev(levels_order))

  ggplot(draws_df, aes(x = value, y = label, fill = credible)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
    stat_halfeye(.width = 0.95, point_interval = "median_qi", slab_alpha = 0.7) +
    scale_fill_manual(values = c("TRUE" = "#5FA98A", "FALSE" = "grey70"), guide = "none") +
    labs(x = xlab, y = NULL)
}

step1_draws <- function(file, term) {
  fit <- readRDS(file)
  pars <- paste0("b_species", c("Hypoxantha", "Ruficollis"), ":", term)
  dr <- as_draws_df(fit, variable = pars)
  out <- data.frame(
    value = c(dr[[pars[1]]], dr[[pars[2]]]),
    label = rep(species_lab[c("Hypoxantha", "Ruficollis")], each = nrow(dr))
  )
  rm(fit); invisible(gc(verbose = FALSE))
  out
}

levels_order <- species_lab[c("Hypoxantha", "Ruficollis")]

fig4 <- list(
  Figure_4_simple_within_vs_between  = list("population_structure_simple_fit", "same_population1",
                                             "Within- vs. between-population difference (SD)"),
  Figure_4_complex_within_vs_between = list("population_structure_complex_fit", "same_population1",
                                             "Within- vs. between-population difference (SD)"),
  Figure_4_simple_isolation_by_distance  = list("isolation_by_distance_simple_fit", "geo_distance_sc",
                                                 "Isolation-by-distance slope (SD per SD)"),
  Figure_4_complex_isolation_by_distance = list("isolation_by_distance_complex_fit", "geo_distance_sc",
                                                 "Isolation-by-distance slope (SD per SD)")
)

for (n in names(fig4)) {
  d <- step1_draws(paste0(fits, fig4[[n]][[1]], ".rds"), fig4[[n]][[2]])
  p <- posterior_halfeye(d, fig4[[n]][[3]]) + theme(axis.text.y = element_text(face = "italic"))
  save_pdf(p, n, 5, 3)
}

# ---- Figure 5: Step 1 per-feature models -------------------------------------

feature_vars <- c("meanpeakf", "numelms", "songduration", "songrate", "gapduration",
                  "freqrange", "mst", "elm_pca")

step1_feature_files <- function(model, song_type) {
  f <- c(paste0(fits, model, "_", song_type, "_fit.rds"),
         paste0(fits, feature_vars, "_distance_sc_", model, "_", song_type, "_fit.rds"))
  f[file.exists(f)]
}

plot_feature_effects_ms <- function(tab, xlab) {
  tab$Feature <- factor(clean_feature(tab$Feature), levels = rev(feature_order))
  tab$Species <- factor(species_lab[tab$Species], levels = species_lab[c("Hypoxantha", "Ruficollis")])
  tab$excl <- factor(tab$`UI excludes 0`, levels = c("no", "yes"))

  ggplot(tab, aes(x = Estimate, y = Feature)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
    geom_errorbarh(aes(xmin = `l-95% UI`, xmax = `u-95% UI`, colour = excl), height = 0, linewidth = 0.8) +
    geom_point(aes(colour = excl, shape = excl), size = 2.5, stroke = 1) +
    facet_wrap(~ Species, nrow = 1) +
    scale_colour_manual(values = c(no = "grey55", yes = viridis::mako(1, begin = 0.4)),
                        name = "95% UI excludes 0", drop = FALSE) +
    scale_shape_manual(values = c(no = 1, yes = 16), name = "95% UI excludes 0", drop = FALSE) +
    labs(x = xlab, y = NULL) +
    theme(legend.position = "bottom", strip.text = element_text(face = "italic"),
          strip.background = element_blank())
}

fig5 <- list(
  Figure_5_simple_within_vs_between  = list("population_structure", "simple", "same_population1",
                                             "Within- vs. between-population difference (SD)"),
  Figure_5_complex_within_vs_between = list("population_structure", "complex", "same_population1",
                                             "Within- vs. between-population difference (SD)"),
  Figure_5_simple_isolation_by_distance  = list("isolation_by_distance", "simple", "geo_distance_sc",
                                                 "Isolation-by-distance slope (SD per SD)"),
  Figure_5_complex_isolation_by_distance = list("isolation_by_distance", "complex", "geo_distance_sc",
                                                 "Isolation-by-distance slope (SD per SD)")
)

for (n in names(fig5)) {
  tab <- feature_effects_table(step1_feature_files(fig5[[n]][[1]], fig5[[n]][[2]]), term = fig5[[n]][[3]])
  save_pdf(plot_feature_effects_ms(tab, fig5[[n]][[4]]), n, 7.5, 4.5)
}

# ---- Figure 6: Step 2 population-pair contrasts ------------------------------

relabel_pop_pair <- function(x) {
  vapply(strsplit(as.character(x), " vs "), function(p) {
    paste(ifelse(p %in% names(locality_lab), locality_lab[p], p), collapse = " vs ")
  }, character(1))
}

relabel_species_pair <- function(x) {
  vapply(strsplit(as.character(x), "_"), function(s) {
    paste0("*", paste(species_lab[s], collapse = "* vs. *"), "*")
  }, character(1))
}

for (st in c("simple", "complex")) {
  fit <- readRDS(paste0(fits, "acoustic_distance_sympatry_only_", st, "_fit.rds"))
  pc <- population_pair_contrasts(fit = fit, dat = fit$data)

  panel_counts <- as.numeric(table(fit$data$species_pair[!duplicated(
    paste(fit$data$species_pair, pmin(as.character(fit$data$pop1), as.character(fit$data$pop2)),
          pmax(as.character(fit$data$pop1), as.character(fit$data$pop2))))]))

  p <- pc$plot +
    scale_y_discrete(labels = relabel_pop_pair) +
    facet_wrap2(~ species_pair, scales = "free_y", ncol = 1,
                labeller = as_labeller(relabel_species_pair)) +
    force_panelsizes(rows = panel_counts) +
    labs(x = "Expected acoustic distance (SD)", y = "Population pair") +
    theme(strip.text = element_markdown(), strip.background = element_blank())

  save_pdf(p, paste0("Figure_6_", st, "_songs_population_pair_contrasts"), 6, 6)
  rm(fit, pc); invisible(gc(verbose = FALSE))
}

# ---- Figure 7: Step 2 sympatry effect, all responses --------------------------

for (st in c("simple", "complex")) {
  files <- list.files(fits, pattern = paste0("sympatry_only_", st, "_fit\\.rds$"), full.names = TRUE)
  files <- grep("by_species_pair|prior_only", files, value = TRUE, invert = TRUE)

  draws_df <- do.call(rbind, lapply(files, function(f) {
    fit <- readRDS(f)
    resp <- clean_feature(deparse(fit$formula$formula[[2]]))
    dr <- as_draws_df(fit, variable = "b_sympatry1")
    rm(fit); invisible(gc(verbose = FALSE))
    data.frame(value = dr$b_sympatry1, label = resp)
  }))

  levels_order <- feature_order
  p <- posterior_halfeye(draws_df, "Sympatry effect (SD)")
  save_pdf(p, paste0("Figure_7_", st, "_songs_sympatry_posteriors"), 5.5, 5)
}

# one zip with every PDF
zip_file <- file.path(out_dir, "manuscript_figures_pdf.zip")
unlink(zip_file)
utils::zip(zip_file, list.files(file.path(out_dir, "pdf"), full.names = TRUE), flags = "-j -q")

message("Figures saved in ", normalizePath(out_dir))
