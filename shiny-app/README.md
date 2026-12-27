# Website: what a PurpleAir monitor measures, and what it misses

An R Shiny app that explains how particle size and composition affect PurpleAir PM2.5 readings, for readers outside the project.

Author: Dr Priyanka deSouza

The results have not been peer reviewed, and several analyses are exploratory. The code of the analyses is not here yet. It will be added to this repository.

## Run it on your computer

```r
install.packages(c("shiny", "bslib", "ggplot2"))
shiny::runApp("shiny-app")
```

## Files

| Path | What it holds |
|---|---|
| `app.R` | Pages and text |
| `R/` | Charts, number formats, and the numbers quoted in the text |
| `data/` | Small summary tables. Every number on the site comes from here |
| `www/style.css` | Appearance |
| `tools/make_data.R` | Makes the tables in `data/` from the result files of the analyses |
| `tools/make_manifest.R` | Writes `manifest.json` |
| `manifest.json` | R version and packages, read by Posit Connect Cloud |

## Refresh the numbers

This step needs the result files of the analyses, which will be added with the analysis code. From this folder, after an analysis is rerun:

```sh
Rscript tools/make_data.R        # reads the result files in the folder above
Rscript tools/make_manifest.R
```

The numbers in the text and charts follow the tables. Read the sentences around them again, because a changed result may need different words.

`data/status.csv` lists each table as `current` or `preliminary`. Every chart that uses a table marked `preliminary` shows a "Preliminary results" badge, and the note in the same table says what is under review. The states are set in the last part of `tools/make_data.R`.

The name and contact address under the title are `AUTHORS`, `CONTACT` and `AFFILIATION`, near the top of `app.R`.

## Publish on Posit Connect Cloud

1. Sign in at <https://connect.posit.cloud> with GitHub.
2. Choose **Publish**, then **Shiny**. The first time, allow access to this repository.
3. Select this repository, branch `main`, and primary file `shiny-app/app.R`.
4. Choose whether the site should update by itself after each push, then **Publish**.

`manifest.json` must stay beside `app.R`. On a free account the repository must be public.

## Licenses

The code is under the MIT License of this repository. The data keep the terms of their providers, listed on the page "Methods and data" of the site.
