library("tidyverse")
source(here::here("src", "data_cleaning_base.R"))

parse_one_wr_record <- function(disc, lines) {
  # flatten all lines by tabs, drop empties -> ordered tokens
  tokens <- lines %>% str_split("\t") %>% unlist() %>% keep(~ .x != "")

  if (length(tokens) < 4) {
    return(tibble(discipline = disc, perf_raw = NA_character_, wind = NA_real_,
                  competitor = NA_character_, dob = NA_character_, country = NA_character_,
                  venue = NA_character_, record_date = NA_character_,
                  parse_flag = paste0("TOO_FEW_TOKENS(", length(tokens), ")")))
  }

  perf_raw <- tokens[1]
  rest <- tokens[-1]

  wind <- NA_real_
  if (str_detect(rest[1], "^[+-]?\\d+(\\.\\d+)?$")) {
    wind <- as.numeric(rest[1])
    rest <- rest[-1]
  }

  if (length(rest) < 3) {
    return(tibble(discipline = disc, perf_raw = perf_raw, wind = wind,
                  competitor = NA_character_, dob = NA_character_, country = NA_character_,
                  venue = NA_character_, record_date = NA_character_,
                  parse_flag = paste0("TOO_FEW_REMAINING_TOKENS(", length(rest), ")")))
  }

  record_date <- rest[length(rest)]
  venue       <- rest[length(rest) - 1]
  country     <- rest[length(rest) - 2]
  head_tokens <- rest[seq_len(length(rest) - 3)]  # competitor, optionally + DOB

  parse_flag <- NA_character_
  if (!str_detect(country, "^[A-Z]{3}$")) {
    parse_flag <- paste0("COUNTRY_NOT_3LETTER(", country, ")")
  }

  dob <- NA_character_
  dob_re <- "^\\d{2} [A-Z]{3} \\d{4}$"
  if (length(head_tokens) >= 1 && str_detect(head_tokens[length(head_tokens)], dob_re)) {
    dob <- head_tokens[length(head_tokens)]
    competitor <- str_c(head_tokens[seq_len(length(head_tokens) - 1)], collapse = " ")
  } else {
    competitor <- str_c(head_tokens, collapse = " ")
  }
  if (competitor == "") competitor <- NA_character_

  tibble(discipline = disc, perf_raw = perf_raw, wind = wind,
         competitor = competitor, dob = dob, country = country,
         venue = venue, record_date = record_date, parse_flag = parse_flag)
}

parse_wr_file <- function(path) {
  lines <- read_lines(path)
  lines <- lines[-1]  # drop header

  record_id <- cumsum(lines %in% known_disciplines)
  # first line of each record IS the discipline name itself
  records <- split(lines, record_id)

  parsed <- map_dfr(records, function(rl) {
    parse_one_wr_record(rl[1], rl[-1])
  })

  perf <- parse_performance(parsed$perf_raw)

  # Pull "Wo" (women-only race) / "Mx" (mixed-gender race) out of the
  # generic notes into their own column, since it's a meaningfully different
  # kind of flag (affects how to interpret the time) than annotations like
  # "*" or "h" - and so it survives even if both appear on the same
  # performance (e.g. a hypothetical "Mx *").
  perf <- perf %>%
    mutate(
      race_type = case_when(
        str_detect(performance_notes, "\\bWo\\b") ~ "women_only",
        str_detect(performance_notes, "\\bMx\\b") ~ "mixed",
        TRUE ~ ""
      ),
      performance_notes = str_trim(str_remove(performance_notes, "\\bWo\\b|\\bMx\\b"))
    )


  bad <- !is.na(parsed$parse_flag)
  if (any(bad)) {
    warning(sum(bad), " record(s) had a parsing issue - check these:\n",
            str_c(parsed$discipline[bad], " [", parsed$parse_flag[bad], "]", collapse = "\n"))
  }

  # Consistency check that catches a MISSING anchor in known_disciplines even
  # when it doesn't produce an obviously-malformed row: a missing discipline
  # boundary merges two records' lines together, which tends to leave the
  # same competitor name attached to two different birthdates - impossible
  # for a real person, and a strong signal something upstream got misaligned.
  conflicting_dob <- parsed %>%
    filter(!is.na(competitor), !is.na(dob)) %>%
    distinct(competitor, dob) %>%
    count(competitor) %>%
    filter(n > 1)
  if (nrow(conflicting_dob) > 0) {
    warning("Competitor(s) with conflicting DOB values found - this usually means a discipline ",
            "is missing from known_disciplines and two records got merged. Check: ",
            str_c(conflicting_dob$competitor, collapse = ", "))
  }

  parsed %>%
    select(-parse_flag) %>%
    bind_cols(perf) %>%
    mutate(
      dob         = suppressWarnings(lubridate::dmy(dob)),
      record_date = lubridate::dmy(record_date),
      distance_m  = compute_distance_m(discipline)
    ) %>%
    mutate(
      is_one_hour     = discipline == "One Hour",
      distance_m      = if_else(is_one_hour, as.numeric(performance_hms), distance_m),
      performance_hms = if_else(is_one_hour, hms::hms(seconds = 3600), performance_hms)
    ) %>%
    select(-is_one_hour)
}

