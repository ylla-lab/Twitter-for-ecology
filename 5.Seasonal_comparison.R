# Figures 1–5. Run from the repository root with the input and output directory arguments.
source("analysis_inputs.R")
library(ggplot2)

daily_counts <- function(dates, taxon, source_name) {
  days <- seq(as.Date("2011-01-01"), as.Date("2022-12-31"), by = "day")
  stopifnot(length(dates) > 0L)
  data.frame(taxon = taxon, source = source_name, date = days,
             count = tabulate(match(dates, days), nbins = length(days)))
}

weekly_shares <- function(daily) {
  daily <- daily[daily$date >= as.Date("2019-01-01"), ]
  # Clip the observation window first. Keep each Monday-based week intact at New Year.
  daily$week <- daily$date - (as.integer(format(daily$date, "%u")) - 1L)
  weekly <- aggregate(count ~ taxon + source + week, daily, sum)
  total <- ave(weekly$count, weekly$taxon, weekly$source, FUN = sum)
  weekly$share <- ifelse(total > 0, weekly$count / total, NA_real_)
  weekly
}

monthly_components <- function(daily) {
  daily$month <- as.Date(format(daily$date, "%Y-%m-01"))
  monthly <- aggregate(count ~ month, daily, sum)
  monthly <- monthly[order(monthly$month), ]
  stopifnot(nrow(monthly) == 12L * 12L)
  # GBIF reports fill gaps between the first and last observed months.
  if (daily$source[1] == "iNaturalist") {
    observed <- which(monthly$count > 0)
    if (!length(observed)) stop("No GBIF occurrences in the analysis period.")
    monthly <- monthly[min(observed):max(observed), ]
  }
  first <- monthly$month[1]
  series <- ts(monthly$count, start = c(as.integer(format(first, "%Y")), as.integer(format(first, "%m"))),
               frequency = 12)
  fit <- seasonal::seas(x = series, x11 = "")
  # feasts::components() exposes X-13's combined adjustment factor as 'seasonal'.
  # Retain this definition to compare the same monthly series as the taxon reports.
  values <- as.data.frame(fit$data)
  stopifnot(nrow(values) == nrow(monthly), all(is.finite(values$adjustfac)))
  data.frame(taxon = daily$taxon[1], source = daily$source[1], monthly,
             seasonal = values$adjustfac, trend = values$trend, irregular = values$irregular)
}

seasonal_correlations <- function(components) {
  x <- components[components$month >= as.Date("2019-01-01") &
                    components$month < as.Date("2023-01-01"), ]
  key <- c("taxon", "month", "source")
  stopifnot(!anyDuplicated(x[key]))
  pairs <- reshape(x[c(key, "seasonal")], idvar = c("taxon", "month"),
                   timevar = "source", direction = "wide")
  names(pairs)[match(c("seasonal.Twitter", "seasonal.iNaturalist"), names(pairs))] <- c("Twitter", "iNaturalist")
  stopifnot(all(complete.cases(pairs)), all(table(pairs$taxon) == 48L))
  tests <- lapply(split(pairs, pairs$taxon), function(d) {
    test <- cor.test(d$Twitter, d$iNaturalist, method = "spearman", exact = FALSE)
    data.frame(taxon = d$taxon[1], n = nrow(d), rho = unname(test$estimate), p = test$p.value)
  })
  list(pairs = pairs, tests = do.call(rbind, tests))
}

seasonal_tests <- function(twitter) {
  twitter$calendar_month <- factor(format(twitter$month, "%m"), levels = sprintf("%02d", 1:12))
  twitter$year <- as.integer(format(twitter$month, "%Y"))
  fits <- lapply(split(twitter, twitter$taxon), function(d) {
    d$year_c <- d$year - mean(d$year)
    a <- anova(lm(seasonal ~ calendar_month * year_c, data = d))
    terms <- seq_len(nrow(a) - 1L)
    ss <- a[["Sum Sq"]][terms]
    data.frame(taxon = d$taxon[1], term = rownames(a)[terms], df = a$Df[terms],
               residual_df = tail(a$Df, 1), F = a[["F value"]][terms], p = a[["Pr(>F)"]][terms],
               partial_eta_squared = ss / (ss + tail(a[["Sum Sq"]], 1)))
  })
  tests <- do.call(rbind, fits)
  tests$p_holm <- p.adjust(tests$p, method = "holm")
  tests$significant <- tests$p_holm < 0.01
  slopes <- lapply(split(twitter, list(twitter$taxon, twitter$calendar_month)), function(d) {
    slope <- coef(summary(lm(seasonal ~ year, data = d)))["year", ]
    data.frame(taxon = d$taxon[1], month = d$calendar_month[1], slope_per_year = unname(slope[1]),
               standard_error = unname(slope[2]), p = unname(slope[4]))
  })
  trends <- do.call(rbind, slopes)
  trends$p_holm <- p.adjust(trends$p, method = "holm")
  list(anova = tests, monthly_trends = trends)
}

year_overlay <- function(daily) {
  daily$calendar_day <- as.Date(paste0("2000-", format(daily$date, "%m-%d")))
  daily$year <- factor(format(daily$date, "%Y"))
  ggplot(daily, aes(calendar_day, log10(count + 1), colour = year)) +
    geom_line(linewidth = 0.22, alpha = 0.8) +
    geom_smooth(method = "loess", formula = y ~ x, span = 0.4, se = FALSE, linewidth = 0.65) +
    facet_wrap(~ taxon, scales = "free_y") + theme_bw() +
    scale_x_date(date_labels = "%b", date_breaks = "3 months") +
    labs(x = "Calendar month", y = "log10(daily posts + 1)", colour = "Year")
}

save_daily_plots <- function(daily, out) {
  x <- daily[daily$source == "Twitter", ]
  ggsave(file.path(out, "Figure_1.pdf"), year_overlay(x), width = 9, height = 6)
  x$calendar_day <- as.Date(paste0("2000-", format(x$date, "%m-%d")))
  x <- x[format(x$calendar_day, "%m-%d") != "02-29", ]
  pooled <- aggregate(count ~ taxon + calendar_day, x, sum)
  p <- ggplot(pooled, aes(calendar_day, log10(count + 1))) +
    geom_line(linewidth = 0.3) + geom_smooth(method = "loess", formula = y ~ x) +
    facet_wrap(~ taxon, scales = "free_y") + theme_bw() +
    scale_x_date(date_labels = "%b", date_breaks = "3 months") +
    labs(x = "Calendar month", y = "log10(posts across years + 1)")
  ggsave(file.path(out, "Figure_2.pdf"), p, width = 9, height = 6)
}

save_supplement <- function(out, parts, original) {
  ggsave(file.path(out, "Figure_S1.pdf"), year_overlay(original), width = 9, height = 6)

  for (taxon in names(taxa)) {
    for (platform in c("Twitter", "iNaturalist")) {
      d <- parts[parts$taxon == taxon & parts$source == platform, ]
      series <- reshape(d, varying = c("count", "trend", "seasonal", "irregular"), direction = "long",
                        timevar = "component", times = c("Observed", "Trend", "Seasonal", "Irregular"),
                        v.names = "value")
      series$component <- factor(series$component, levels = c("Observed", "Trend", "Seasonal", "Irregular"))
      p <- ggplot(series, aes(month, value)) + geom_line() +
        facet_grid(component ~ ., scales = "free_y") + theme_bw() +
        labs(x = "Month", y = NULL, title = paste(taxon, platform))
      number <- match(taxon, names(taxa)) + if (platform == "Twitter") 1L else 6L
      ggsave(file.path(out, sprintf("Figure_S%d.pdf", number)), p, width = 9, height = 6)
    }
  }

  twitter <- subset(parts, source == "Twitter")
  twitter$year <- as.integer(format(twitter$month, "%Y"))
  twitter$month_no <- as.integer(format(twitter$month, "%m"))
  groups <- split(twitter, list(twitter$taxon, twitter$year))
  peaks <- lapply(groups, function(d) {
    d <- d[order(d$month), ]
    v <- d$seasonal
    primary <- which.max(v)
    selected <- transform(d[primary, ], peak = "Annual maximum")
    if (d$taxon[1] == "Monarch" && primary > 1L) {
      # The revised S11 legend specifies the last local maximum before the annual maximum.
      left <- c(-Inf, head(v, -1))
      right <- c(tail(v, -1), -Inf)
      earlier <- which(seq_along(v) < primary & v >= left & v >= right & (v > left | v > right))
      if (length(earlier)) selected <- rbind(selected, transform(d[tail(earlier, 1), ], peak = "Earlier maximum"))
    }
    selected
  })
  peaks <- do.call(rbind, peaks)
  write.csv(peaks, file.path(out, "seasonal_peaks.csv"), row.names = FALSE)
  grDevices::pdf(file.path(out, "Figure_S11.pdf"), width = 9, height = 7)
  tryCatch({
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 2)))
    for (i in seq_along(taxa)) {
      taxon <- names(taxa)[i]
      p <- ggplot(twitter[twitter$taxon == taxon, ], aes(year, month_no)) +
        geom_tile(aes(fill = seasonal)) +
        geom_point(data = peaks[peaks$taxon == taxon, ], aes(colour = peak), shape = 1, size = 2.4) +
        scale_colour_manual(values = c("Annual maximum" = "white", "Earlier maximum" = "black"),
                            guide = "none") +
        scale_fill_viridis_c() + scale_y_continuous(breaks = 1:12, labels = month.abb) +
        labs(x = "Year", y = NULL, title = taxon, fill = "Seasonal") + theme_bw()
      print(p, vp = grid::viewport(layout.pos.row = (i - 1L) %/% 2L + 1L, layout.pos.col = (i - 1L) %% 2L + 1L))
    }
  }, finally = grDevices::dev.off())
}

run_seasonal <- function(root, out) {
  inputs <- lapply(names(taxa), function(taxon) {
    raw <- load_posts(root, taxon)
    geographic <- eligible_us_ca_posts(raw)
    filtered <- content_filter(geographic)
    observations <- daily_counts(load_gbif_dates(root, taxon), taxon, "iNaturalist")
    list(original = daily_counts(raw$date, taxon, "Twitter"),
         filtered = rbind(daily_counts(filtered$date, taxon, "Twitter"), observations),
         seasonal = rbind(daily_counts(geographic$date, taxon, "Twitter"), observations))
  })
  # Archived Part II creates the series for X-11 before applying its text/account exclusions.
  daily <- do.call(rbind, lapply(inputs, `[[`, "filtered"))
  for_x11 <- do.call(rbind, lapply(inputs, `[[`, "seasonal"))
  original <- do.call(rbind, lapply(inputs, `[[`, "original"))
  save_daily_plots(daily, out)
  weekly <- weekly_shares(rbind(original, daily[daily$source == "iNaturalist", ]))
  write.csv(weekly, file.path(out, "weekly_shares.csv"), row.names = FALSE)
  p <- ggplot(weekly, aes(week, share, colour = source)) + geom_line() +
    facet_wrap(~ taxon, nrow = 1, scales = "free_y") + theme_bw() +
    labs(x = NULL, y = "Share of records in 2019-2022", colour = NULL)
  ggsave(file.path(out, "Figure_4A-D.pdf"), p, width = 12, height = 4)

  parts <- do.call(rbind, lapply(split(for_x11, list(for_x11$taxon, for_x11$source)), monthly_components))
  write.csv(parts, file.path(out, "monthly_X11_components.csv"), row.names = FALSE)
  twitter <- subset(parts, source == "Twitter")
  p <- ggplot(twitter, aes(month, seasonal)) + geom_line() +
    facet_wrap(~ taxon, scales = "free_y") + theme_bw() + labs(x = NULL, y = "X-11 seasonal component")
  ggsave(file.path(out, "Figure_3.pdf"), p, width = 9, height = 6)

  compared <- seasonal_correlations(parts)
  write.csv(compared$tests, file.path(out, "spearman.csv"), row.names = FALSE)
  labels <- transform(compared$tests, label = sprintf("rho = %.3f\np = %.3g", rho, p))
  p <- ggplot(compared$pairs, aes(Twitter, iNaturalist)) + geom_point(size = 0.8) +
    geom_smooth(method = "lm", formula = y ~ x) + facet_wrap(~ taxon, nrow = 1, scales = "free") +
    geom_text(data = labels, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
              hjust = -0.05, vjust = 1.1, size = 3) + theme_bw() +
    labs(x = "Twitter monthly seasonal component", y = "iNaturalist monthly seasonal component")
  ggsave(file.path(out, "Figure_4E-H.pdf"), p, width = 12, height = 4)
  save_supplement(out, parts, original)
  tests <- seasonal_tests(twitter)
  write.csv(tests$anova, file.path(out, "seasonal_anova.csv"), row.names = FALSE)
  write.csv(tests$monthly_trends, file.path(out, "monthly_trends.csv"), row.names = FALSE)
  twitter$calendar_month <- factor(format(twitter$month, "%m"), levels = sprintf("%02d", 1:12), labels = month.abb)
  twitter$year <- as.integer(format(twitter$month, "%Y"))
  p <- ggplot(twitter, aes(year, seasonal)) + geom_line() +
    geom_hline(data = aggregate(seasonal ~ taxon + calendar_month, twitter, mean),
               aes(yintercept = seasonal), colour = "steelblue") +
    facet_grid(taxon ~ calendar_month, scales = "free_y") + theme_bw() +
    scale_x_continuous(breaks = c(2011, 2022)) +
    theme(axis.text.x = element_text(angle = 90)) + labs(x = "Year", y = "Twitter seasonal component")
  ggsave(file.path(out, "Figure_5.pdf"), p, width = 14, height = 7)
}

if (sys.nframe() == 0L) {
  paths <- analysis_paths()
  run_seasonal(paths$root, paths$out)
}
