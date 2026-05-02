# data/

Place GEE-exported CSV files here before running the R pipeline.

Expected files (output of `STURLA_Global_GEE.js`):

- `STURLA_<Region>_500m.csv` — one CSV per region (or per country chunk for very large countries)
- `STURLA_Sensitivity_n5perRegion.csv` — sensitivity sample (5 cities per region × 5 resolutions × 5 thresholds)

Optional input for water-aridity analysis (Supplementary Fig 5 and Section 3.5.2):

- `city_aridity_index.csv` with columns `city_id`, `aridity_index`, `aridity_class`. See top-level README for instructions on building this from the CGIAR Global Aridity Index v3.

CSVs are not committed to the repository (they are large and reproducible by re-running the GEE script). The directory is preserved by `.gitkeep`.
