# Figure 6E–H and Figure 7. Run from the repository root.
source("analysis_inputs.R")
library(ggplot2)

word_counts <- function(text) {
  # Match the custom Snowball list used for the revision, including preserved negations.
  number_words <- c(as.character(english::words(0:1000)), as.character(english::ordinal(0:1000)))
  number_tokens <- unique(unlist(strsplit(tolower(number_words), "[^a-z]+")))
  stop_words <- setdiff(unique(c(stopwords::stopwords("en", source = "snowball"), number_tokens,
                                 "zero", "oh", "nought", "nil", "hundred", "thousand", "million",
                                 "billion", "trillion", "rt", "amp", "https", "http", "tco", "co")),
                        c("no", "not", "nor", "never"))
  x <- tolower(enc2utf8(text))
  x <- gsub("[’‘`]", "'", x)
  x <- gsub("(https?://|www\\.)[^[:space:]]+", " ", x, perl = TRUE)
  x <- gsub("[-–—]+", " ", x)
  endings <- c("\\bcan't\\b" = "can not", "\\bwon't\\b" = "will not", "\\bshan't\\b" = "shall not",
               "n't\\b" = " not", "'re\\b" = " are", "'ve\\b" = " have", "'ll\\b" = " will",
               "'d\\b" = " would", "'m\\b" = " am", "'s\\b" = "")
  for (pattern in names(endings)) x <- gsub(pattern, endings[[pattern]], x, perl = TRUE)
  words <- unlist(strsplit(x, "[^[:alpha:]]+"), use.names = FALSE)
  words <- words[nchar(words) >= 1L & !words %in% stop_words]
  counts <- table(words)
  if (!length(counts)) stop("No eligible words remain after cleaning.")
  lemmas <- textstem::lemmatize_words(names(counts))
  summed <- aggregate(as.numeric(counts), list(word = lemmas), sum)
  names(summed)[2] <- "frequency"
  summed <- summed[!is.na(summed$word) & nchar(summed$word) >= 3L, ]
  summed[order(-summed$frequency, summed$word), ]
}

us_cells <- function(posts, taxon) {
  d <- posts[posts$osm_address.country_code == "us", ]
  lon <- suppressWarnings(as.numeric(d$long))
  lat <- suppressWarnings(as.numeric(d$lat))
  usable <- is.finite(lon) & is.finite(lat) & abs(lon) <= 180 & abs(lat) <= 90
  if (!any(usable)) stop(taxon, ": no valid US coordinates")
  aggregate(list(count = rep(1L, sum(usable))),
            list(taxon = rep(taxon, sum(usable)), longitude = round(lon[usable]), latitude = round(lat[usable])), sum)
}

save_monthly_density <- function(posts, taxon, out) {
  d <- data.frame(lon = suppressWarnings(as.numeric(posts$long)), lat = suppressWarnings(as.numeric(posts$lat)),
                  month = factor(format(posts$date, "%m"), levels = sprintf("%02d", 1:12), labels = month.abb))
  d <- d[is.finite(d$lon) & is.finite(d$lat) & abs(d$lon) <= 180 & abs(d$lat) <= 90, ]
  borders <- ggplot2::map_data("world", region = c("USA", "Canada", "Mexico"))
  p <- ggplot(d, aes(lon, lat)) +
    stat_density_2d(aes(fill = after_stat(level), alpha = after_stat(level)), geom = "polygon",
                    n = 100, contour_var = "density") +
    geom_path(data = borders, aes(long, lat, group = group), inherit.aes = FALSE, linewidth = 0.2) +
    facet_wrap(~month, ncol = 4, drop = FALSE) +
    coord_quickmap(xlim = c(-130, -55), ylim = c(20, 60), expand = FALSE) +
    scale_fill_viridis_c() + scale_alpha_continuous(guide = "none") + theme_bw() +
    labs(title = taxon, x = "Longitude", y = "Latitude", fill = "Density")
  number <- 11L + match(taxon, names(taxa))
  ggsave(file.path(out, sprintf("Figure_S%d.pdf", number)), p, width = 11, height = 7)
}

run_words_maps <- function(root, out) {
  ranked <- list()
  cells <- list()
  for (taxon in names(taxa)) {
    posts <- filter_posts(load_posts(root, taxon))
    words <- head(word_counts(posts$text), 75)
    if (!nrow(words)) stop(taxon, ": empty vocabulary")
    words$taxon <- taxon
    ranked[[taxon]] <- words
    cells[[taxon]] <- us_cells(posts, taxon)
    save_monthly_density(posts, taxon, out)
  }
  write.csv(do.call(rbind, ranked), file.path(out, "word_frequencies_top75.csv"), row.names = FALSE)
  grDevices::pdf(file.path(out, "Figure_6E-H.pdf"), width = 12, height = 4)
  tryCatch({
    par(mfrow = c(1, 4), mar = c(0, 0, 1.5, 0))
    set.seed(1234)
    for (taxon in names(taxa)) {
      d <- ranked[[taxon]]
      wordcloud::wordcloud(d$word, log2(d$frequency + 1), max.words = 75, min.freq = 0,
                           random.order = FALSE, rot.per = 0.35, scale = c(1.7, 0.35),
                           colors = RColorBrewer::brewer.pal(7, "Dark2"))
      title(taxon)
    }
  }, finally = grDevices::dev.off())

  grid <- do.call(rbind, cells)
  write.csv(grid, file.path(out, "US_grid_counts.csv"), row.names = FALSE)
  outline <- ggplot2::map_data("usa")
  p <- ggplot(grid, aes(longitude, latitude)) + geom_tile(aes(fill = log10(count)), width = 1, height = 1) +
    geom_path(data = outline, aes(long, lat, group = group), inherit.aes = FALSE, linewidth = 0.25) +
    coord_quickmap(xlim = c(-130, -60), ylim = c(25, 55), expand = FALSE) +
    scale_fill_viridis_c() + facet_wrap(~ taxon, nrow = 2) + theme_bw() +
    labs(x = "Longitude", y = "Latitude", fill = "log10 posts")
  ggsave(file.path(out, "Figure_7.pdf"), p, width = 9, height = 6)
}

if (sys.nframe() == 0L) {
  paths <- analysis_paths()
  run_words_maps(paths$root, paths$out)
}
