# HANDOFF — Vocal character displacement in southern capuchinos

Handoff for continuing this project in Claude Code. It summarises what has been done so far (in Claude chat/Cowork sessions and in the repository), how the analysis is organised, the decisions taken, and what is still open.

*Written 2026-12-01. Facts about files come from the repo as of that date. Results are copied from `index.qmd` and the step reports.*

---

## 1. Project at a glance

- **Owner:** Marcelo Araya-Salas (UCR). Works mainly in R: base R preferred over the tidyverse, ggplot2, brms/Stan with the `cmdstanr` backend, Quarto.
- **Question:** Are songs of southern capuchino seedeaters (*Sporophila* spp.) more or less acoustically divergent where species co-occur (sympatry) than where they don't (allopatry)? In other words, is there vocal character displacement?
- **Species (4):** *hypoxantha*, *iberaensis*, *palustris*, *ruficollis*.
- **Song types:** simple and complex songs are analysed **separately** throughout.
- **Local path:** `~/Dropbox/Projects/vocal_character_displacement_in_southern_capuchinos` (`/home/m/...` on the Ubuntu workstation; earlier notes also mention a Windows Dropbox path).
- **GitHub:** https://github.com/maRce10/vocal_character_displacement_in_southern_capuchinos (branch `master`)
- **Website (GitHub Pages):** https://marce10.github.io/vocal_character_displacement_in_southern_capuchinos/

## 2. How the analysis evolved (key decisions)

1. **Original design (around Aug 2026):** dyadic brms Gaussian models of heterospecific acoustic distance:
   `acoustic_distance ~ sympatry + scale(geo_distance) + (1|species_pair) + (1|mm(pop1,pop2)) + (1|mm(individual1,individual2))`.
   Three models were compared with LOO/ELPD: sympatry-only, geo-only, and sympatry + geo. A simulation validation (divergence / convergence / null scenarios) was planned.
2. **Decision: geographic distance dropped** from all character-displacement models. Step 2 now fits **sympatry-only** models, and the LOO three-model comparison is gone. Geographic distance survives only in the Step 1 isolation-by-distance models.
3. **Decision: three-step framework** (proposed to a co-author):
   1. Individuals are more similar within than between populations, which shows there is local variation for sympatry to act on.
   2. Sympatry explains heterospecific divergence or convergence (dyadic, sympatry-only).
   3. Within a focal species, populations that co-occur with a congener are shifted toward or away from that congener's song.
   - Number of sympatric congeners was **rejected** as a predictor.
4. **Decision: code reorganised by step and published as a Quarto website.** GitHub Actions rebuilds it on every push, following the model of `maRce10/acoustic-fine-structure-methods`. Unused material moved to `./archive`.
5. **Multi-membership random effects** (`mm(pop1,pop2)`, `mm(individual1,individual2)`) are used because distance is symmetric and the same individuals and populations recur across many pairs (pseudoreplication).
6. **Responses are standardized** (`*_sc`) within each model dataset, with regularizing priors on that scale. The per-feature models use `normal(0,1)` Intercept, `normal(0,0.5)` b, `exponential(2)` sd and `exponential(1)` sigma.
7. **Per-feature models were added** for Steps 1 and 2, covering 8 features: `meanpeakf`, `numelms`, `songduration`, `songrate`, `gapduration`, `freqrange`, `mst` (element diversity) and `elm_pca` (element-level PCA distance).
8. The planned **simulation validation does not appear in the current scripts.** Check `archive/` if you need it.

## 3. Repository layout

```
_quarto.yml, index.qmd, styles.css, _figure-download.html   Quarto website (freeze: auto -> _freeze/)
.github/workflows/publish.yml   On push to master: quarto render -> deploy _site to gh-pages (no R in CI)
scripts/
  0_data_preparation.qmd        PCA (element & song level, stable loadings, broken-stick), pairwise
                                acoustic + geographic distances -> data/processed/step_inputs_{simple,complex}.rds
  1_population_structure.qmd    Step 1
  2_sympatry_and_heterospecific_distances.qmd   Step 2
  3_population_shifts.qmd       Step 3
  functions.R                   Shared helpers (sourced by every report)
  qmd.css
data/raw/                       Song-level and element-level measurement CSVs (+PCA), individual coordinates (simple/complex)
data/processed/step_inputs_*.rds
data/processed/fits/            ~70 fitted brms .rds files (gitignored, several hundred MB)
manuscript/                     Word drafts (gitignored, local only); latest: Main_manuscript_version_May2026_MAS.docx,
                                Supplementary_tables.docx, Supplementary_Figures*.docx, Figures*.docx
archive/                        Old scripts/data, README.Rmd, a ~300 MB .RData (gitignored)
```

Fit file naming in `data/processed/fits/`:
- `population_structure_{simple,complex}_fit`, `isolation_by_distance_*`: Step 1, PCA-based distance
- `<feature>_distance_sc_{population_structure,isolation_by_distance}_{simple,complex}_fit`: Step 1, per feature
- `acoustic_distance_sympatry_only_{simple,complex}_fit` (+ `_by_species_pair_`): Step 2, PCA-based
- `<feature>_distance_sc_sympatry_only_{simple,complex}_fit`: Step 2, per feature
- `population_shift_{Hypoxantha_vs_Ruficollis,Ruficollis_vs_Hypoxantha}_*`: Step 3
- `prior_only_*`: prior predictive checks

## 4. Models per step

**Step 1: Population structure** (only *hypoxantha* and *ruficollis* have more than one population; the others are only described)
- `acoustic_distance_sc ~ species + species:same_population + (1|mm(pop1,pop2)) + (1|mm(individual1,individual2))`
- Isolation by distance: same structure with `species:geo_distance_sc`
- 4 chains, 10,000 iterations, `adapt_delta = 0.95`, `max_treedepth = 15`, `threading(8)`, cmdstanr

**Step 2: Sympatry (dyadic)**
- Restricted to species pairs that have both sympatric and allopatric comparisons: Hypoxantha–Iberaensis, Hypoxantha–Palustris and Hypoxantha–Ruficollis.
- `acoustic_distance_sc ~ sympatry + (1|species_pair) + (1|mm(pop1,pop2)) + (1|mm(individual1,individual2))`
- Repeated for each of the 8 features. Includes prior and posterior predictive checks, divergent-transition diagnostics (`divergence_check`/`divergence_table`), and population-pair contrasts.

**Step 3: Population shifts**
- Pairs oriented focal × congener. Same-locality pairs are excluded, so the Step 2 contrast is not reused. `cooccur = 1` if the focal population's locality also has the congener.
- `acoustic_distance_sc ~ cooccur + (1|pop1) + (1|pop2) + (1|individual1) + (1|individual2)`
- Only testable for Hypoxantha↔Ruficollis, because iberaensis and palustris come from a single locality (E_Ibera). Very few populations per contrast (2 vs 2 and 1 vs 2), so it is presented as supporting evidence only.

## 5. Current results (from `index.qmd`)

- **Step 1:** Simple songs are population-structured in both species, more strongly in *Ruficollis* (credible in all 8 features) than in *Hypoxantha* (mainly spectral and element-level features). Complex songs show little structure. There is no expected isolation by distance; for simple-song *Ruficollis* the relationship is reversed (populations farther apart are more similar), which argues against neutral drift.
- **Step 2:** Simple heterospecific songs are credibly **more divergent in sympatry** (character displacement), in 7 of 8 features. Complex songs go the same direction but much more weakly, with a mosaic across features. The element-level `elm_pca` effect is very large in complex songs. **Peak frequency and song rate converge** in sympatry in both song types.
- **Step 3:** No credible shifts. Power is very limited, so this is not evidence against a shift.
- **Overall:** The strongest evidence is the simple-song sympatry effect in Step 2. There is also a secondary convergence in frequency and pace.

## 6. Workflow and conventions

- Render reports locally from the project root, e.g. `quarto render scripts/2_sympatry_and_heterospecific_distances.qmd`, then **commit `_freeze/` together with the `.qmd`**. CI does not run R.
- Run `0_data_preparation.qmd` first; the step reports read `step_inputs_*.rds`.
- The per-feature fitting chunks are `#| eval: false` (Step 1 around lines 339 and 730; Step 2 around 549, 662, 1233 and 1324). Rendering loads the saved fits from `data/processed/fits/` rather than refitting. To refit, run those chunks interactively. The README's claim that fits are "recreated when the reports are rendered" is only true for the chunks that are evaluated.
- Report template: YAML with HTML output, `df-print: kable`, `code-fold`, `sketchy::load_packages()`, three boilerplate setup chunks (root dir, GitHub link, style), and an author link to marce10.github.io. `brmsish` (from GitHub, maRce10/brmsish) is used for brms tables and plots.
- Dropbox sync conflict copies are gitignored (`*Conflicto de *`, `*Case Conflict*`, `*conflicted copy*`). Several exist in `manuscript/` and can be cleaned up.

## 7. Git state

Commits so far: initial commit and Actions workflow (2026-10-07); interpretation summaries (10-07); site update (10-08); "update step 2 with all models" (10-12); "update results" (10-19).
`index.qmd` was modified after the last commit (late Oct). **Run `git status` first**; there are probably uncommitted changes, plus `_freeze/` updates to commit.

## 8. Open items / next steps

- [ ] Decide on the target journal (listed as the next step in `index.qmd`).
- [ ] In the posterior plots, show the song-level and element-level PCA results first.
- [ ] Commit pending changes (`index.qmd`, `_freeze/`) and check that the Pages deploy succeeds.
- [ ] Update the manuscript drafts in `manuscript/` to match the three-step framework and the current results.
- [ ] Optional: decide whether the simulation validation (divergence/convergence/null) is still needed for the sympatry-only models.
- [ ] Optional: correct the README sentence about fits being recreated on render.
- [ ] Optional: remove Dropbox conflict copies in `manuscript/`.

## 9. Suggested first prompt in Claude Code

> Read HANDOFF.md and README.md, run `git status`, and summarise any uncommitted changes. Then help me with the open items in section 8.

Tip: add a `CLAUDE.md` with the line `See HANDOFF.md for project context.` so Claude Code loads it automatically in every session.
