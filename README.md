# What PurpleAir sensors measure across particle sizes

This repository belongs to a study of how the PurpleAir PM2.5 sensor (Plantower PMS5003) responds to particles of different size and composition, and of what that means for correcting its readings. The study uses measurements from the United States and the United Kingdom.

## What is here now

`shiny-app/` holds the website of the study, written in R with Shiny. Its tables hold summaries only: no hourly or daily readings, and no names or numbers of individual monitors. To run it on your own computer, install R and the packages that `shiny-app/README.md` lists, then run this from the main folder:

```r
shiny::runApp("shiny-app")
```

## What will be added

The analysis code (all in R), the result tables, and the steps to download the source data and rerun the analyses will be added here when the paper's analyses are final. Until then, some numbers on the website may change. The website marks the figures that this concerns.

## Licence

The code is under the MIT licence (`LICENSE`), copyright Priyanka deSouza, 2026. The licence covers the code only. The summary tables come from data sets that have their own terms; the website lists the sources and their licences.

## Contact

Dr Priyanka deSouza
