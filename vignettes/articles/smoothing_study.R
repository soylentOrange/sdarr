# Error of the slope for synthetic test records with noise: influence of smoothing
# and of subsampling. Writes the csv files used in smoothing.Rmd.
# usage: Rscript smoothing_study.R <number of cores>
library(sdarr)
cores <- as.numeric(c(commandArgs(TRUE), 1)[1])
repetitions <- 50

# test records with different sharpness of the knee
curves <- list(
  soft = list(slope = 69000, yield.y = 40, ultimate.y = 90, ultimate.x = 0.2),
  aluminium = list(slope = 69000, yield.y = 160, ultimate.y = 215, ultimate.x = 0.08),
  titanium = list(slope = 114000, yield.y = 880, ultimate.y = 950, ultimate.x = 0.1),
  sharp = list(slope = 200000, yield.y = 350, ultimate.y = 360, ultimate.x = 0.03)
)

evaluate <- function(data, algorithm = sdar, ...) {
  suppressWarnings(algorithm(data, strain, stress, verbose = FALSE, plot = FALSE, ...))
}

# test record without noise and the given number of points in the search range
clean_record <- function(curve, points, toe) {
  settings <- curves[[curve]]
  if (toe) {
    settings <- c(settings, list(
      toe.start.y = 0.02 * settings$yield.y, toe.end.y = 0.1 * settings$yield.y,
      toe.start.slope = 0.2 * settings$slope
    ))
  }
  synthesize <- function(n) {
    do.call(synthesize_test_data, c(settings, list(n.points = n, enob.x = 24, enob.y = 24)))
  }
  search_range <- function(data) {
    as.numeric(evaluate(data, sdar_downsample)$sdar$Num.Obs.normalized)
  }
  data <- synthesize(round(points * 2e5 / search_range(synthesize(2e5))))
  end <- search_range(data)
  limits <- c(as.numeric(data$strain[end]), as.numeric(data$stress[end]))

  # thin out the data far beyond the search range to save time
  idx <- seq_len(nrow(data))
  step <- max(1, floor((nrow(data) - 3 * end) / 500))
  data <- data[idx <= 3 * end | idx %% step == 0 | idx == which.max(data$stress), ]
  list(data = data, limits = limits)
}

# noise is given as relative noise as defined in ASTM E3076, resolution is 14 bits
add_noise <- function(record, noise) {
  y <- as.numeric(record$data$stress)
  y <- y + rnorm(length(y), sd = noise * 0.005 * record$limits[2] / sqrt(2))
  digitize <- function(value, limit) round(value / limit * 2^14) * limit / 2^14
  data.frame(
    strain = digitize(as.numeric(record$data$strain), record$limits[1]),
    stress = digitize(y, record$limits[2])
  )
}

study <- expand.grid(
  repetition = seq_len(repetitions), noise = c(0.1, 0.3, 0.6, 1),
  points = c(100, 300, 1000, 3000), curve = names(curves), stringsAsFactors = FALSE
)
study$toe <- study$repetition %% 2 == 0
records <- unique(study[c("curve", "points", "toe")])
clean <- Map(clean_record, records$curve, records$points, records$toe)
names(clean) <- do.call(paste, records)

# width of the moving average in % of the points in the search range
widths <- c(0, 0.5, 1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10)
run <- function(i) {
  current <- study[i, ]
  set.seed(50041180 + i)
  data <- add_noise(clean[[paste(current$curve, current$points, current$toe)]], current$noise)
  smooth <- 2 * floor(widths / 100 * current$points / 2) + 1
  smooth <- unique(ifelse(smooth < 3, 0, smooth))
  error <- function(result) {
    100 * (as.numeric(result$sdar$finalSlope) / curves[[current$curve]]$slope - 1)
  }
  smoothed <- vapply(smooth, function(value) error(evaluate(data, smooth = value)), 0)
  auto <- error(evaluate(data, smooth = "auto"))
  grid <- error(evaluate(data, sdar_downsample))
  grid.auto <- error(evaluate(data, sdar_downsample, smooth = "auto"))
  data.frame(current,
    smooth = c(smooth, NA, NA, NA), error = c(smoothed, auto, grid, grid.auto),
    method = c(rep("sdar", length(smooth)), "auto", "grid", "grid.auto"), row.names = NULL
  )
}
results <- do.call(rbind, parallel::mclapply(seq_len(nrow(study)), run, mc.cores = cores))

# error, which is not exceeded by 95% of the test records, and typical error
summarize <- function(data, by) {
  do.call(rbind, lapply(split(data, data[by], drop = TRUE), function(group) {
    error <- abs(group$error)
    data.frame(group[1, by],
      records = length(error), q95 = signif(quantile(error, 0.95), 3),
      median = signif(median(error), 3), above1 = sum(error > 1), row.names = NULL
    )
  }))
}
save <- function(data, file) write.csv(data, file, row.names = FALSE, quote = FALSE)
widths.summary <- summarize(results[results$method == "sdar", ], c("curve", "points", "smooth"))
save(widths.summary, "smoothing_results.csv")
without <- results[results$method == "sdar" & results$smooth == 0, ]
without$method <- "none"
auto <- rbind(without, results[results$method == "auto", ])
auto <- auto[auto$points == 1000, ]
save(summarize(auto, c("curve", "points", "noise", "method")), "smoothing_noise_results.csv")

# subsampling: deviation from sdar() for more points than used for the grid
compare <- function(method, reference) {
  difference <- abs(results$error[results$method == method] - reference$error)
  difference <- difference[reference$points > 200]
  data.frame(
    smooth = if (method == "grid") "0" else "auto", records = length(difference),
    identical = sum(difference < 1e-6), above0.1 = sum(difference > 0.1),
    maximum = signif(max(difference), 2)
  )
}
subsampling <- rbind(
  compare("grid", without), compare("grid.auto", results[results$method == "auto", ])
)
subsampling$version <- paste("sdarr", packageVersion("sdarr"), "and R", getRversion())
save(subsampling, "subsampling_results.csv")
