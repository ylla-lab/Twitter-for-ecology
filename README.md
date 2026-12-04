# Social media posts reveal phenologies and public emotions about insects over the years

**Rafał Miłodrowski, Cassandra G. Extavour, and Guillem Ylla**

Analysis code for a comparison of insect-related Twitter posts and research-grade iNaturalist observations. The study covers cockroaches, crickets, monarch butterflies and mosquitoes from 2011 through 2022. The direct comparison between platforms uses 2019–2022.

## Find the code for a figure

| Paper figures | Source | Calculation |
| --- | --- | --- |
| 1–3, S1–S5, S7–S11 | [Seasonal patterns](5.Seasonal_comparison.R) | Daily activity, monthly X-11 decompositions and annual peaks |
| 4A–D | [Weekly comparison](5.Seasonal_comparison.R) | Monday-based weekly counts and proportions for Twitter and iNaturalist |
| 4E–H, 5 | [Monthly comparison and tests](5.Seasonal_comparison.R) | Per-taxon Spearman tests on matched monthly components, seasonal subseries, month-by-year ANOVA and monthly slopes |
| 6A–D, 6I–L, S16–S18 | [Emotion analyses](5.Emotion_score_sensitivity.Rmd) | One-sided exact binomial enrichment with Holm adjustment, annual proportions and sensitivity to score separation |
| 6E–H, 7, S12–S15 | [Word clouds and maps](5.Wordclouds_and_maps.R) | Word frequencies, US counts on a one-degree grid and monthly spatial density |
| S6 | [Posting times](5.Local_posting_time.Rmd) | UTC hours, local hours using stored IANA time zones, and UTC weekdays |

## Run the revision analyses

Extract the archive and open R in the directory containing this README. The two R scripts source [shared input and filtering functions](analysis_inputs.R) from that directory. The following packages support the revision scripts and notebooks. X-11 uses the X-13 executable supplied by `x13binary`. The comparison was checked with `seasonal` 1.10.0.

```r
install.packages(c("ggplot2", "seasonal", "x13binary", "english", "stopwords", "textstem",
                   "wordcloud", "RColorBrewer", "maps", "MASS", "rmarkdown", "knitr",
                   "dplyr", "readr", "stringr", "svglite"))
```

Set `data_root` to the directory holding the dated, geocoded tweet exports, saved emotion predictions and GBIF occurrence files. Put the files together in one directory or use the indicated taxon subdirectories.

| Subdirectory | Geocoded posts (CSV) | Emotion scores (CSV) | GBIF occurrences (tab-delimited) |
| --- | --- | --- | --- |
| Cockroach | tweet_table_cockroach_geo_timezone.csv | cockroach.csv | GBIF_cockroach.csv |
| Crickets | tweet_table_crickets_geo_timezone.csv | cricket.csv | GBIF_cricket.csv |
| Monarch | tweet_table_monarch_geo_timezone.csv | monarch.csv | GBIF_monarch.csv |
| Mosquito | tweet_table_mosquito_geo_timezone.csv | mosquito.csv | GBIF_mosquito.csv |

Run the following from the repository root in R. Replace the example input path with yours. Each analysis writes its plots and tables when executed. Knitting requires Pandoc, as supplied with RStudio.

```r
data_root <- normalizePath("data")
out <- file.path(getwd(), "results")
dir.create(out, showWarnings = FALSE)

system2("Rscript", c("5.Seasonal_comparison.R", shQuote(data_root), shQuote(file.path(out, "seasonal"))))
system2("Rscript", c("5.Wordclouds_and_maps.R", shQuote(data_root), shQuote(file.path(out, "text_maps"))))

rmarkdown::render("5.Emotion_score_sensitivity.Rmd", output_dir = out,
                  params = list(data_root = data_root, output_dir = file.path(out, "emotion")))
rmarkdown::render("5.Local_posting_time.Rmd", output_dir = out,
                  params = list(data_root = data_root, output_dir = file.path(out, "time")))
```

## Which records enter each analysis?

- **Daily and seasonal activity.** Figure S1 uses all rows in the geocoded exports before filtering. The main daily plots use the US/Canada, duplicate, text and account filters. For X-11, the historical taxon scripts build the Twitter time series after geographic and duplicate filtering and before the commercial-text and account exclusions. For GBIF, each dated occurrence contributes once. The monthly series includes zero-count months between the first and last observed months. The code uses the X-13 adjustment factor exposed as the seasonal component by the historical `feasts` reports.
- **Weekly comparison.** Figure 4A–D uses the original Twitter rows and GBIF observations. Each weekly count is divided by the total for its taxon and source across the four-year comparison window. This reproduces the plotted scale. The manuscript caption describes a yearly denominator.
- **Emotion counts.** The default for Figure 6A–D pools valid labels from each taxon’s complete emotion export, matching the plotted bars. The manuscript Methods describes filtered posts. Set the notebook parameter `enrichment_cohort = "filtered"` to calculate that version. Each test uses a null proportion of 1/7, Holm adjustment across the seven classes within a taxon, and an adjusted significance threshold of 0.01.
- **Annual emotion distributions.** Figure 6I–L and S16–S18 use filtered, dated posts matched to predictions by tweet ID when available, otherwise by exact text. Ambiguous matches are excluded. The sensitivity subset requires a unique highest score at least 1.5 times the runner-up. Each taxon, year and subset has its own denominator across all seven classes.
- **Posting times.** S6 preserves the historical hourly window of 1 January 2011 through 30 December 2022. Every row of the figure uses the same posts. Local hours use the stored time zone and account for daylight-saving changes.
- **Sample sizes.** The scripts calculate their own denominators. The filtered records in the available exports have not been reconciled to manuscript Table 1.

## Collection and historical sources

The [collection notebook](1.Twitter_data_acqusition.ipynb) contains the four query terms and reads the `TWITTER_BEARER_TOKEN` environment variable. The study used historical Twitter API v2 Academic Research access. The [geocoding example](3.OSM_api.Rmd) looks up profile locations with OpenStreetMap Nominatim. The revision scripts expect the subsequent archived geocoded exports, including their time-zone assignments. The [emotion classification notebook](2.DistilRoBERTa.ipynb) produces seven class scores using `j-hartmann/emotion-english-distilroberta-base`.

The earlier R Markdown reports retain their original file-path conventions and package imports. Their basemap chunks read `STADIA_MAPS_API_KEY` from the environment. The revision scripts above use local map outlines. [Cockroach](4.Cockroach_ANALYSIS.Rmd) · [Cricket](4.Cricket_ANALYSIS.Rmd) · [Monarch](4.Monarch_ANALYSIS.Rmd) · [Mosquito](4.Mosquito_ANALYSIS.Rmd)

The paper cites four GBIF downloads. [10.15468/dl.tq4s95](https://doi.org/10.15468/dl.tq4s95) · [10.15468/dl.eqgzu2](https://doi.org/10.15468/dl.eqgzu2) · [10.15468/dl.j7cupz](https://doi.org/10.15468/dl.j7cupz) · [10.15468/dl.ht7puf](https://doi.org/10.15468/dl.ht7puf)

[GNU General Public License, version 3](LICENSE)
