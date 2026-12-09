# World records, individual power laws and the speed–endurance trade-off in running

Code for the paper on running world records as the upper envelope of individual power laws
with a speed--endurance trade-off. It fits our power-law envelope and the IHC and Log2 envelopes of
Yinger (2026) to the world records (200 m to the marathon, women and men), derives the individual
power laws implied by each envelope, and compares them with the personal records of the
world-record holders.

## Requirements

- R with the packages `here`, `tidyverse`, `scales`, `magrittr`, `hms`, `RColorBrewer`, `cowplot`,
  `kableExtra`, `ggtext`, `tikzDevice`, `quantreg`, `ggrepel`, `knitr`, `viridisLite`, `lubridate` (data cleaning) and `stringr`/`readr`/`purrr` (part of `tidyverse`).
- A LaTeX installation with `pdflatex` (tikzDevice measures text with LaTeX, and the Makefile compiles the figures).

## Running

```
Rscript src/main.R   # fits the models; prints all numbers; writes tex/figures/*.tex and tex/tables/*.tex
make                 # compiles the figures to PDF and copies figures and tables to the Overleaf folder
```

- `main.R` is deterministic (the only randomness is the starting points of the optimiser,
  fixed by `set.seed(1)`). A clean run takes about two minutes.
- Console output contains every number quoted in the paper that is not in a table or figure
  (last block, "Numbers quoted in the paper").
- Set `EXCLUDE_WR_RACE=FALSE` to include the world-record race itself when fitting the individual
  power laws (robustness check in the paper). The default is `TRUE`.
- The Overleaf folder in the `Makefile` (`OVERLEAF_DIR`) is specific to the author's computer. Change it, or
  use the `make` targets for the PDFs only.
- Quantile regression with `tau = 1` can have a non-unique solution when an athlete has few
  distances (2 of the 16 fits: 800 m women, marathon men). Jittering the data by 1e-9 changes the fitted
  parameters by less than 1e-6, so the warning is silenced in `rq_tau()`.

## Files

| File | Content |
|---|---|
| `src/main.R` | Fits, tables, figures, printed checks |
| `src/envelope_model.R` | Our power-law envelope model and its implied individual power laws |
| `src/other_models.R` | IHC and Log2 envelopes (Yinger, 2026) and the hyperbolic model (used only for one check) |
| `src/utils.R` | Libraries, model names, labels, colours, figure export |
| `src/data_cleaning.R` | Turns the raw data into the files `main.R` reads (see Data); uses the three files below |
| `src/data_cleaning_world_records.R` | Parses the world records tables (`world_records_f.txt`, `world_records_m.txt`) |
| `src/data_cleaning_individual_athletes.R` | Parses an athlete's pasted *Results* file |
| `src/data_cleaning_base.R` | Shared helpers: known disciplines, time parsing, distance from the discipline name |
| `figpreamble.tex` | LaTeX preamble used by the figures |

## Data

The data are not included in this repository: the terms of use of worldathletics.org prohibit
redistribution. To collect them (the folders `data/raw/f` and `data/raw/m` must exist):

1. For every world-record holder, go to the athlete's page on worldathletics.org
   (e.g., https://worldathletics.org/athletes/jamaica/usain-bolt-14201847), open the
   *Statistics* tab, then the *Results* tab, and copy the results for all years into a text file named
   after the athlete as on World Athletics (e.g., `Usain BOLT.txt`). The file name must exactly match the
   athlete's name in the world records tables. Store it in `data/raw/f` (women) or `data/raw/m` (men).
2. Copy the contents of the *Women* and *Men* tabs of
   https://worldathletics.org/records/by-category/world-records into
   `data/raw/world_records_f.txt` and `data/raw/world_records_m.txt`.
3. Run `src/data_cleaning.R` once. It reshapes the raw files into `data/derived/world_records.csv`,
   `data/derived/world_records_extra.csv` (world records over 1000 m, the mile and 3000 m; used only in
   the check in the appendix on the hyperbolic model) and `data/derived/individual_athletes.csv`
   (all races of the world-record holders). It keeps only the world records over 100 m, 200 m, 400 m,
   800 m, 1500 m, 5000 m, 10,000 m, the half marathon and the marathon (no records marked `*`, no mixed races).

`data/raw/` and `data/derived/` are not tracked by git. `main.R` reads only the files in `data/derived/`.
