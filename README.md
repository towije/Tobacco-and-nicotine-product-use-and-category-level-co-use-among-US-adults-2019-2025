# Prevalence of nicotine product use and poly-use among US adults — NHIS 2014–2025

Analysis code, aggregate results and figures for a study of daily and current use of
nicotine and tobacco products among US adults (18+), based on the
**National Health Interview Survey (NHIS)**.

The analysis estimates, separately for each survey year:

- **product prevalence**: cigarettes, e-cigarettes, cigars, pipes/hookah, smokeless products
  (and, for 2014, a combined "other smoked tobacco" category);
- **poly-use**: concurrent use of three product categories (smoked tobacco, e-cigarettes,
  smokeless products), as category counts (no, single, dual, triple, poly use) and as eight
  mutually exclusive use patterns.

Estimates are given overall and by sex, age group (18–24, 25–44, 45–64, 65+) and sex × age.

## Data availability

**Individual-level NHIS data are not included in this repository.** They are publicly available
from the National Center for Health Statistics (NCHS), Centers for Disease Control and Prevention:

- NHIS home page and documentation: <https://www.cdc.gov/nchs/nhis/>
- Data files by year: <https://ftp.cdc.gov/pub/Health_Statistics/NCHS/Datasets/NHIS/>

The analysis uses the Sample Adult files for 2014–2025 (earlier years 2004–2018 were imported
for an availability audit) and, for 2015, the Cancer Control Supplement file (`cancerxx`),
which carries the 2015 questions on cigars, pipes, e-cigarettes and smokeless tobacco.

To reproduce the analysis, download the files and place them in a local `data/` directory
(see [Reproducing the analysis](#reproducing-the-analysis)).

## Repository contents

```
.
├── 010-explore.r                        # import of raw NHIS files into .RData
├── 015-audit-historical.r               # audit of variable availability, 2004–2018
├── 020-prv-nhis.r                       # e-cigarette prevalence, 2019–2025
├── 030-product-prevalence.r             # product prevalence, 2019–2025 (+ shared helpers)
├── 040-polyuse-prevalence.r             # poly-use prevalence, 2019–2025 (+ shared helpers)
├── 050-plot-prevalence.r                # trend figures from 030/040 outputs
├── 060-product-prevalence_2014-2025.r   # product prevalence, 2014–2025
├── 070-polyuse-prevalence_2014-2025.r   # poly-use prevalence, 2014–2025
├── sav2rdatAllFac.R                     # helper: SPSS .sav -> .RData (used by 010)
├── results/
│   ├── figures/                         # trend figures (PDF + PNG, 300 dpi), 2019–2025
│   ├── product-prevalence-2014-2025/    # product prevalence tables, 2014–2025
│   └── polyuse-prevalence-2014-2025/    # poly-use prevalence tables, 2014–2025
└── manuscript reviewed/                 # reviewed manuscript (DOCX)
```

### Scripts

| Script | Purpose | Main input | Output directory |
|---|---|---|---|
| `010-explore.r` | Reads the raw NHIS files and saves them as `data/nhis1925.RData` (2019–2025) and `data/nhis0418.RData` (2004–2018 + 2015 Cancer Supplement); uses `sav2rdatAllFac.R` | raw NHIS CSV / SPSS files | `data/` |
| `015-audit-historical.r` | Read-only audit of variable availability and feasibility for 2004–2018 | `data/nhis0418.RData` | `results/historical-audit/` |
| `020-prv-nhis.r` | Stand-alone estimate of e-cigarette prevalence, 2019–2025 | raw NHIS adult CSV/ZIP | `data/` |
| `030-product-prevalence.r` | Product prevalence 2019–2025; also defines recoding and estimation helpers reused by later scripts | `data/nhis1925.RData` | `results/product-prevalence/` |
| `040-polyuse-prevalence.r` | Poly-use prevalence 2019–2025; defines poly-use helpers reused by 070 | `data/nhis1925.RData` | `results/polyuse-prevalence/` |
| `050-plot-prevalence.r` | Trend figures (no re-estimation; reads the CSV tables from 030 and 040) | CSV from 030 and 040 | `results/figures/` |
| `060-product-prevalence_2014-2025.r` | Product prevalence, 2014–2025 | both `.RData` files | `results/product-prevalence-2014-2025/` |
| `070-polyuse-prevalence_2014-2025.r` | Poly-use prevalence, 2014–2025 | both `.RData` files | `results/polyuse-prevalence-2014-2025/` |

Scripts 040, 060 and 070 load functions from earlier scripts (030, 040, 060), so all scripts
must be kept together in the project root.

### Results

Each results directory contains:

- `*-prevalence-2014-2025.csv` — full estimates: prevalence (%), 95% CI, unweighted n,
  estimation status and a small-cell flag, by year, product/outcome, indicator (daily / current)
  and domain;
- `*-prevalence-formatted.csv` — the same estimates formatted for tables;
- `*-input-status.csv` — per-year record counts, design information and variable availability;
- `*-2014-rarely-sensitivity.csv` — 2014 sensitivity analysis (see methods notes below);
- `nhis-polyuse-definitions.csv` — definitions of poly-use outcomes;
- `session-info.txt` — R session information.

The scripts also write an `analysis-notes.txt` file with methodological notes for each run;
these are not included here, as their content is summarised in [Methods in brief](#methods-in-brief).

`results/figures/` contains six figures (products, poly-use counts and poly-use patterns; daily
and current use; total population) for 2019–2025, with an index in `figure-index.csv`.

## Methods in brief

- Each year is estimated separately; estimates are crude (not age-standardised).
- Survey design: weights `WTFA_SA` (2014–2018) and `WTFA_A` (2019–2025); strata/PSU
  `STRAT_P`/`PSU_P` (2014–2015) and `PSTRAT`/`PPSU` (2016–2025). Domains are taken from the full
  design; standard errors use Taylor linearisation.
- 95% confidence intervals: logit transformation with a t distribution and domain degrees of
  freedom (`survey::svyciprop(method = "logit")`). For p = 0 or p = 1 the CI is not defined and is
  reported as missing with an explicit status.
- **Daily** = used every day; **current** = every day or some days. Cigarette use additionally
  requires having smoked at least 100 cigarettes in one's lifetime.
- Refused, unknown and unclassifiable responses are excluded from the denominator; never-users
  (structural missingness) are coded as non-users.
- Poly-use: the smoked tobacco category combines cigarettes, cigars and pipes/hookah (as
  available in a given year). All poly-use outcomes share one denominator per year and domain
  (adults with known status in all three categories), so counts and patterns each sum to 100%.

Comparability breaks to keep in mind when reading trends:

- **2014** — no separate cigar and pipe questions (a combined "other smoked tobacco" item is used);
  smokeless and other smoked items include a "rarely" response, which is treated as non-current in
  the main analysis and as current in the sensitivity tables.
- **2015** — cigar, pipe, e-cigarette and smokeless items come from the Cancer Control Supplement,
  linked to the Sample Adult file by `SRVY_YR`/`HHX`/`FMX`/`FPX`.
- **2019** — NHIS questionnaire and weighting redesign.
- **2024–2025** — pipes are no longer measured (reported as unavailable, not zero); the smokeless
  definition explicitly includes nicotine pouches.

The `small_cell` flag is an auxiliary marker and not a formal NCHS reliability criterion.

## Reproducing the analysis

Requirements: R (≥ 4.3; results were produced with R 4.6.1) and the packages

```r
install.packages(c("data.table", "survey", "ggplot2"))
# for importing the SPSS files in 010-explore.r:
install.packages(c("haven", "purrr", "stringi"))
```

Run all scripts from the project root:

```sh
# 1. Import raw data into data/*.RData (set raw_dir in the script first)
Rscript 010-explore.r

# 2. Estimates for 2019–2025 and figures
Rscript 030-product-prevalence.r
Rscript 040-polyuse-prevalence.r
Rscript 050-plot-prevalence.r

# 3. Extended estimates for 2014–2025
Rscript 060-product-prevalence_2014-2025.r
Rscript 070-polyuse-prevalence_2014-2025.r
```

Scripts 030–070 accept optional command-line arguments for input files and the output
directory; see the header of each script. They can also be used from an R session, e.g.
`source("060-product-prevalence_2014-2025.r"); run_extended_prevalence()`.

Notes:

- `010-explore.r` expects the 2019–2025 adult CSV files in `data/` (`adult19.csv` …
  `adult25.csv`) and the 2004–2018 SPSS files and the 2015 `cancerxx.csv` in `raw_dir`, one
  subdirectory per year (e.g. `raw_dir/2014/SAMADULT14.sav`). Set `raw_dir` to match your layout.
  The SPSS files are read with original numeric codes (`to_factor = FALSE`); `sav2rdat()` also
  saves each year as a separate `dXX.RData` file in the working directory.
- `020-prv-nhis.r` is a stand-alone script; pass the directory with the 2019–2025 adult files as
  its first argument.
- Scripts 030 and 040 write to `results/product-prevalence/` and `results/polyuse-prevalence/`,
  which are not part of this repository; the figures in `results/figures/` are produced from them.

## Manuscript

The reviewed manuscript and the introduction/background text are in `manuscript reviewed/`.
