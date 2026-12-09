library("tidyverse")
source(here::here("src", "data_cleaning_base.R"))

# --- Parse one athlete's full pasted "Results" file ---
parse_wa_file <- function(path) {
  lines <- read_lines(path)
  lines <- lines[-1]
  lines <- fix_embedded_dates(lines)

  date_re <- "^\\d{2} [A-Z]{3} \\d{4}\\t"
  record_id <- cumsum(str_detect(lines, date_re))

  records <- split(lines, record_id) |>
    map_chr(str_c, collapse = "\n")

  pieces_list <- str_split(records, "\t")

  date        <- map_chr(pieces_list, ~ .x[1])
  discipline  <- map_chr(pieces_list, ~ .x[2])
  performance <- map_chr(pieces_list, ~ .x[3])
  wind        <- map_chr(pieces_list, ~ .x[4])

  parsed <- map(pieces_list, parse_comp_and_result)

  venue      <- map_chr(parsed, "venue")
  country    <- map_chr(parsed, "country")
  category   <- map_chr(parsed, "category")
  result_df  <- bind_rows(map(parsed, "result"))

  bad_country <- !is.na(country) & !str_detect(country, "^[A-Z]{3}$")
  if (any(bad_country)) {
    warning(sum(bad_country), " row(s) have a non-3-letter country code - check these:\n",
            str_c(records[bad_country], collapse = "\n---\n"))
  }
  if (any(!is.na(result_df$unclassified))) {
    bad <- !is.na(result_df$unclassified)
    warning(sum(bad), " row(s) had a result-block issue - check these:\n",
            str_c(records[bad], "  [", result_df$unclassified[bad], "]", collapse = "\n---\n"))
  }

  perf <- parse_performance(performance)

  tibble(
    date       = date,
    discipline = discipline,
    wind       = wind,
    venue      = venue,
    country    = country,
    category   = category,
    race       = result_df$race,
    place      = result_df$place,
    score      = result_df$score
  ) |>
    bind_cols(perf) |>
    mutate(
      date        = lubridate::dmy(date),
      wind        = parse_number(wind, na = c("", "-", "NWI")),
      place       = coalesce(as.numeric(if_else(str_detect(place, "^-?\\d+$"), place, NA_character_)), NA_real_),
      score       = coalesce(as.numeric(if_else(str_detect(score, "^\\d+$"),   score, NA_character_)), NA_real_),
      distance_m  = compute_distance_m(discipline)
    )
}

