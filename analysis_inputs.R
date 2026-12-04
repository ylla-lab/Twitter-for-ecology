# Shared input conventions for the revised analyses. Run scripts from the repository root.
taxa <- c(Cockroach = "Cockroach", Cricket = "Crickets", Monarch = "Monarch", Mosquito = "Mosquito")

analysis_paths <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2L) stop("Supply the input data directory and an output directory.")
  root <- normalizePath(args[1], mustWork = TRUE)
  dir.create(args[2], recursive = TRUE, showWarnings = FALSE)
  list(root = root, out = normalizePath(args[2], mustWork = TRUE))
}

input_file <- function(root, taxon, filename) {
  paths <- c(file.path(root, filename), file.path(root, taxa[[taxon]], filename))
  hits <- paths[file.exists(paths)]
  if (!length(hits)) stop("Missing input: ", filename)
  hits[1]
}

read_fields <- function(path, fields, sep = ",") {
  # Specify character columns to preserve identifiers and avoid reading unused personal fields.
  header <- names(read.table(path, sep = sep, header = TRUE, nrows = 0L,
                             quote = '"', comment.char = "", check.names = FALSE))
  missing <- setdiff(fields, header)
  if (length(missing)) stop(basename(path), " lacks ", paste(missing, collapse = ", "))
  read.table(path, sep = sep, header = TRUE, check.names = FALSE,
             colClasses = ifelse(header %in% fields, "character", "NULL"),
             quote = '"', comment.char = "", na.strings = c("", "NA"), fileEncoding = "UTF-8")
}

load_posts <- function(root, taxon) {
  filename <- paste0("tweet_table_", tolower(taxa[[taxon]]), "_geo_timezone.csv")
  d <- read_fields(input_file(root, taxon, filename),
                   c("tweet_id", "author_id", "text", "lat", "long", "osm_address.country_code", "new_time"))
  d$date <- as.Date(substr(d$new_time, 1, 10), format = "%Y-%m-%d")
  d$new_time <- NULL
  d
}

eligible_us_ca_posts <- function(d) {
  # Preserve the duplicate-group and commercial-text rules from the historical reports.
  both_duplicates <- function(x) duplicated(x) | duplicated(x, fromLast = TRUE)
  d <- d[!is.na(d$lat) & nzchar(d$lat), ]
  d <- d[!is.na(d$tweet_id) & !both_duplicates(d$tweet_id), ]
  d <- d[!is.na(d$author_id) & !is.na(d$text) & !both_duplicates(d[c("author_id", "text")]), ]
  d[d$osm_address.country_code %in% c("us", "ca"), ]
}

content_filter <- function(d) {
  commercial <- grepl(".etsy.|.ebay.|.store.", d$text, ignore.case = TRUE, perl = TRUE)
  excluded <- d$author_id %in% c("1874470014", "2739564603", "1245954055")
  d[!commercial & !excluded & !is.na(d$date) & d$date >= as.Date("2011-01-01") &
      d$date < as.Date("2023-01-01"), ]
}

load_gbif_dates <- function(root, taxon) {
  filename <- paste0("GBIF_", tolower(taxon), ".csv")
  rows <- read_fields(input_file(root, taxon, filename), "eventDate", sep = "\t")
  # Weekly and daily bins require a known day. Flag ambiguous intervals or partial dates.
  exact_day <- grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}($|[T ])", rows$eventDate) &
    !grepl("/", rows$eventDate, fixed = TRUE) & !is.na(rows$eventDate)
  dates <- as.Date(substr(rows$eventDate, 1, 10), format = "%Y-%m-%d")
  if (any(!exact_day | is.na(dates))) warning(taxon, ": excluding GBIF records without a single dated day")
  dates[exact_day & !is.na(dates) & dates >= as.Date("2011-01-01") & dates < as.Date("2023-01-01")]
}

filter_posts <- function(d) {
  content_filter(eligible_us_ca_posts(d))
}
