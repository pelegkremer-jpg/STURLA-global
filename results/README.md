# results/

Processed outputs of the analysis pipeline as used in the published article
(Kremer, 2026, *Urban Climate*, https://doi.org/10.1016/j.uclim.2026.103096).
These are the files the R pipeline writes to `output/`, released here so that
the article's tables and figures can be inspected without re-running the
full pipeline.

| Folder | Contents | Manuscript location |
|---|---|---|
| `main/` | Class temperature statistics, Tukey pairwise tests, cross-city Spearman consistency, component effect summaries, Figures 1-5 | Sections 3.2-3.5, Figs. 1-5 |
| `supplementary/` | All-classes tables, city-level diversity (with aridity), water-by-aridity tables, sensitivity tables | Supplementary Tables 1-2, 7; Supplementary Fig. 5 |
| `building_heights/` | Matched-pair tables for tree, midrise, and highrise effects | Section 3.5, Supplementary Tables 3-4 |
| `new_analytics/` | Climate-stratified tree and height effects, regional consistency, QA tables (dropped cities, partial coverage) | Section 3.5.1, Supplementary Tables 5-7 |
| `extended/` | Extended Data figures | Supplementary Figs. 1-4, 6 |
| `revision1/` | Revision analyses: global threshold sensitivity, strong-signal exclusion, subset representativeness | Supplementary Tables 8-10, Supplementary Fig. 2 |

Key urban-area-level dataset: `supplementary/Table_City_Diversity_with_Aridity.csv`
(one row per urban area: region, climate, population, diversity metrics,
component fractions, mean LST, aridity index and class).

The cell-level dataset (5.16 M rows) is not included for size reasons; it is
fully reproducible by running `STURLA_Global_GEE.js` followed by
`R/01_load_clean.R` (see the top-level README).
