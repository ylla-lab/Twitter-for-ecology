## 1) Collect & preprocess tweets
- `1.Twitter_data_acqusition.html` — download tweets, basic cleaning, export per‑dataset CSVs.

## 2) Label text / emotions
- `2.DistilRoBERTa.html` — classify tweets (e.g., emotions); export simple tables used for later plots.

## 3) Acquire aditional geodata
- `3.OSM_api.html` — fetch witch OpenStreetMap additional information about geolocalisation of tweets.

## 4) Datasets analyses
- `4.Cockroach_ANALYSIS.html` 
- `4.Cricket_ANALYSIS.html`
- `4.Monarch_ANALYSIS.html`
- `4.Mosquito_ANALYSIS.html`

All four `ANALYSIS` files share the same pipeline structure. They differ only by:
- species-specific input paths / object names, and
- **Monarch** uses a two-peak rule in the seasonal heatmap (primary + earlier second local maximum).

Each file expects per-species tweet tables (e.g., `data/Twitter/<Species>/tweet_table_<species>_geo_timezone.csv`) and optionally GBIF monthly counts. Missing months are filled with zeros so decomposition and plotting remain well-defined.

### Main parts of the analysis

### Part I. Generating a Word Cloud
- Load geocoded tweets; de-duplicate (IDs, retweets, repeats); optional country filter (US/CA).
- Build a clean corpus (lowercase, remove punctuation, stopwords, numbers, extra spaces; lemmatize).
- Compute TDM/TF-IDF & word frequencies; render the word cloud.

### Part II: Analazying signal
- Aggregate to monthly counts (`df_seasonal`) and create a regular series (fill missing months with 0).
- Run **X-11 decomposition** (tidyverts; fallback to `seasonal::seas()` when needed).
- Plot **seasonal subseries amplitude**; convert components to a tibble; build Year × Month seasonal grid.
- Detect annual peaks and draw the **seasonal heatmap** with peak ring(s).  
  *Monarch additionally marks an earlier second peak; others mark only the primary peak.*

### Part III: GBIF data (iNaturalist)
- Prepare GBIF monthly table and regularize the series.
- Run **X-11 decomposition** on GBIF counts.
- Plot GBIF seasonal component for comparison with the Twitter-based signal.
