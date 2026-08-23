# Immune Cell Population Analysis

**Live dashboard:** [cell-count-analysis-aileendon.streamlit.app](https://cell-count-analysis-aileendon.streamlit.app/)

This project loads clinical-trial cell counts into SQLite, calculates immune-cell
relative frequencies, compares miraclib responders with non-responders, and
summarizes the requested baseline subset. Results are available through a
reproducible batch pipeline and an interactive Streamlit dashboard.

## Quick start

Run the following commands from the repository root, including in GitHub
Codespaces:

```bash
make setup
make pipeline
make dashboard
```

- `make setup` installs the packages in `requirements.txt`.
- `make pipeline` rebuilds `cell_count.db` from `cell-count.csv` and writes all
  tables and plots to `outputs/`.
- `make dashboard` starts Streamlit on port `8501`. In Codespaces, open the
  forwarded port from the **Ports** panel.

The dashboard also initializes the database automatically from `cell-count.csv`
when `cell_count.db` is absent.

## Project structure

| Path | Purpose |
|---|---|
| `cell-count.csv` | Source clinical-trial data |
| `load_data.py` | Validates the CSV, creates the SQLite schema, and loads all rows |
| `analysis.py` | Shared Part 2–4 queries and statistical functions |
| `pipeline.py` | Runs the analysis non-interactively and writes outputs |
| `app.py` | Streamlit presentation layer |
| `outputs/` | Generated tables and interactive boxplot |
| `Makefile` | Required `setup`, `pipeline`, and `dashboard` entry points |

Keeping ingestion, analysis, batch orchestration, and presentation separate
ensures that the pipeline and dashboard use the same calculations while still
allowing each component to be tested or replaced independently.

## Database design

The SQLite database contains three related tables:

```text
samples 1 ────< cell_counts >──── 1 populations
```

- `samples`: one row per biological sample. `sample_id` is the primary key;
  project, subject, clinical metadata, sample type, and treatment time are stored
  with the sample.
- `populations`: one row per immune-cell population. `population_id` is the
  primary key and `population_name` is unique.
- `cell_counts`: one measurement per sample/population pair, keyed by
  `(sample_id, population_id)`. Foreign keys enforce valid samples and
  populations, and a check constraint prevents negative counts.

The input stores five populations as columns. `load_data.py` converts them to a
long-format measurement table, which avoids repeating sample metadata for every
population and allows new populations without changing the sample table.

For hundreds of projects and thousands of samples, the row-based measurement
model remains efficient for joins and aggregation. The schema includes indexes
on common sample filters and subject IDs. At larger scale, project and subject
metadata can be moved into dedicated tables, bulk loading can replace row-wise
ingestion, and the same logical model can move to PostgreSQL or a cloud data
warehouse.

## Analysis

### Part 2 · Relative frequencies

For every sample:

```text
total_count = sum of the five population counts
percentage  = population count / total_count × 100
```

The output has one row per sample/population pair with the required columns:
`sample`, `total_count`, `population`, `count`, and `percentage`.

Output: `outputs/part2_relative_frequencies.csv`

### Part 3 · Miraclib response analysis

Samples are restricted to:

```text
condition = melanoma
treatment = miraclib
sample_type = PBMC
response = yes or no
```

Part 3 has no baseline-only requirement, so all eligible time points are used.
To avoid treating repeated samples as independent patients, relative frequencies
are averaged within each subject and population before comparing responders and
non-responders.

Each population is tested with a two-sided Mann–Whitney U test. The five p-values
are adjusted with Benjamini–Hochberg FDR correction; `q < 0.05` is considered
significant. The report also includes group medians, median difference, sample
sizes, and rank-biserial correlation. The subject-level values are displayed in
the required responder-versus-non-responder boxplot.

Current result: no population is significant after FDR correction.

Outputs:

- `outputs/part3_subject_level.csv`
- `outputs/part3_statistics.csv`
- `outputs/part3_boxplot.html`

### Part 4 · Baseline subset

The baseline query selects melanoma PBMC samples treated with miraclib where
`time_from_treatment_start = 0`. It returns all matching samples and reports:

- sample counts by project;
- unique subject counts by response;
- unique subject counts by sex.

Outputs:

- `outputs/part4_baseline_samples.csv`
- `outputs/part4_samples_by_project.csv`
- `outputs/part4_subjects_by_response.csv`
- `outputs/part4_subjects_by_sex.csv`

## Dashboard

The Streamlit dashboard provides three tabs:

- **Data overview** — Part 2 relative-frequency table and CSV download.
- **Response analysis** — Part 3 boxplot, statistical results, and FDR conclusion.
- **Baseline subset** — Part 4 samples and project, response, and sex breakdowns.

Any commit pushed to the deployed GitHub `main` branch is automatically reflected
in the live dashboard.
