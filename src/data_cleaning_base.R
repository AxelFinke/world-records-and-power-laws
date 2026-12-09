source(here::here("src", "utils.R"))

# Canonical discipline names - used as record-boundary anchors, since this
# table (unlike the per-athlete Results files) has no reliable per-line
# pattern (no leading date) to split on.
known_disciplines <- c(
"50 Metres","60 Metres","100 Metres","200 Metres","200 Metres Short Track",
"400 Metres","400 Metres Short Track","800 Metres","800 Metres Short Track",
"1000 Metres","1000 Metres Short Track","1500 Metres","1500 Metres Short Track",
"Mile","Mile Short Track","2000 Metres","3000 Metres","3000 Metres Short Track",
"5000 Metres","5000 Metres Short Track","10,000 Metres","One Hour",
"50 Metres Hurdles","60 Metres Hurdles","100 Metres Hurdles","110 Metres Hurdles",
"400 Metres Hurdles","3000 Metres Steeplechase","High Jump","Pole Vault",
"Long Jump","Triple Jump","Shot Put","Discus Throw","Hammer Throw","Javelin Throw",
"Mile Road","5 Kilometres Road","10 Kilometres Road","Half Marathon","Marathon",
"50 Kilometres Road","100 Kilometres Road",
"3000 Metres Race Walk Short Track","5000 Metres Race Walk Short Track",
"10,000 Metres Race Walk","20,000 Metres Race Walk",
"Half Marathon Race Walk","Marathon Race Walk",
"20 Kilometres Race Walk","30,000 Metres Race Walk","35 Kilometres Race Walk",
"50,000 Metres Race Walk","50 Kilometres Race Walk",
"Decathlon","Heptathlon","Heptathlon Short Track","Pentathlon Short Track",
"4x100 Metres Relay","4x200 Metres Relay","4x200 Metres Relay Short Track",
"4x400 Metres Relay","4x400 Metres Relay Short Track","4x800 Metres Relay",
"4x800 Metres Relay Short Track","Distance Medley","4x1500 Metres Relay","Road Relay"
)

olympic_running_disciplines <- c(
  "100 Metres","200 Metres","400 Metres","800 Metres","1500 Metres","5000 Metres","10,000 Metres","Half Marathon","Marathon"
)

# --- Parse the "performance" cell (time + optional trailing note) ---
parse_performance <- function(x) {
  x <- str_trim(x)
  time_match <- str_extract(x, "^\\d+(?::\\d{2})*(?:\\.\\d+)?")
  notes <- str_trim(str_remove(x, fixed(time_match)))
  notes <- str_remove_all(notes, "^[(]+|[)]+$")
  # "" (not NA) means "no annotation" - keeps == "*"-style filters safe
  # from the NA-in-comparison trap; genuine missing DATA elsewhere still
  # uses NA_character_/NA_real_ as normal.
  notes <- replace_na(notes, "")

  is_hms   <- str_detect(time_match, "^\\d+:\\d{2}:\\d{2}(\\.\\d+)?$") %>% replace_na(FALSE)
  is_ms    <- (str_detect(time_match, "^\\d+:\\d{2}(\\.\\d+)?$") %>% replace_na(FALSE)) & !is_hms
  is_plain <- !is.na(time_match) & !is_hms & !is_ms

  seconds <- rep(NA_real_, length(x))
  if (any(is_hms, na.rm = TRUE)) {
    p <- str_split_fixed(time_match[is_hms], ":", 3)
    seconds[is_hms] <- as.numeric(p[,1])*3600 + as.numeric(p[,2])*60 + as.numeric(p[,3])
  }
  if (any(is_ms, na.rm = TRUE)) {
    p <- str_split_fixed(time_match[is_ms], ":", 2)
    seconds[is_ms] <- as.numeric(p[,1])*60 + as.numeric(p[,2])
  }
  if (any(is_plain, na.rm = TRUE)) {
    seconds[is_plain] <- as.numeric(time_match[is_plain])
  }

  tibble(
    performance_raw   = x,
    performance_hms   = hms::hms(seconds = seconds),
    performance_notes = notes
  )
}

# --- Distance (metres) from the discipline name; NA for non-running events ---
compute_distance_m <- function(discipline) {
  d <- str_remove_all(discipline, ",")
  case_when(
    str_detect(d, "Relay|Hurdles|Steeplechase|Race Walk|Medley") ~ NA_real_,
    str_detect(d, "Half Marathon") ~ 21097.5,
    d == "Marathon" ~ 42195,
    str_detect(d, "^\\d+(\\.\\d+)? ?Kilometres") ~
      as.numeric(str_extract(d, "^\\d+(\\.\\d+)?")) * 1000,
    str_detect(d, "^\\d+(\\.\\d+)? ?Metres") ~
      as.numeric(str_extract(d, "^\\d+(\\.\\d+)?")),
    str_detect(d, "^\\d+(\\.\\d+)? ?Yards$") ~
      as.numeric(str_extract(d, "^\\d+(\\.\\d+)?")) * 0.9144,
    d == "Mile" ~ 1609.34,
    TRUE ~ NA_real_
  )
}

# --- Classify a result block's trailing values as place vs score by SHAPE ---
classify_result <- function(rl) {
  if (length(rl) == 0 || (length(rl) == 1 && rl[1] == "")) {
    return(tibble(race = NA_character_, place = NA_character_, score = NA_character_, unclassified = NA_character_))
  }
  race <- rl[1]
  rest <- rl[-1]
  is_place_like <- function(v) v == "-" | str_detect(v, "^-?\\d{1,2}$") | str_detect(v, "^[A-Z]{1,3}$")
  is_score_like <- function(v) str_detect(v, "^\\d{3,4}$")

  place <- NA_character_
  score <- NA_character_
  unclassified <- character(0)
  for (v in rest) {
    if (is_score_like(v)) {
      score <- v
    } else if (is_place_like(v)) {
      place <- v
    } else {
      unclassified <- c(unclassified, v)
    }
  }
  tibble(race = race, place = place, score = score,
         unclassified = if (length(unclassified) > 0) str_c(unclassified, collapse = "; ") else NA_character_)
}

# --- Parse the competition+result portion of ONE record ---
parse_comp_and_result <- function(pieces) {
  n <- length(pieces)
  if (n == 6) {
    comp_lines <- str_split(pieces[5], "\n")[[1]]
    category <- comp_lines[length(comp_lines)]
    country  <- comp_lines[length(comp_lines) - 1]
    venue    <- str_c(comp_lines[seq_len(length(comp_lines) - 2)], collapse = "\n")
    result_lines <- str_split(pieces[6], "\n")[[1]]
  } else if (n == 5) {
    all_lines <- str_split(pieces[5], "\n")[[1]]
    country_idx <- which(str_detect(all_lines, "^[A-Z]{3}$"))
    if (length(country_idx) == 0) {
      return(list(venue = NA_character_, country = NA_character_, category = NA_character_,
                  result = classify_result(character(0)) %>% mutate(unclassified = "NO_COUNTRY_FOUND")))
    }
    country_idx <- country_idx[1]
    venue    <- str_c(all_lines[seq_len(country_idx - 1)], collapse = "\n")
    country  <- all_lines[country_idx]
    category <- NA_character_
    result_lines <- if (country_idx < length(all_lines)) all_lines[(country_idx + 1):length(all_lines)] else character(0)
  } else {
    return(list(venue = NA_character_, country = NA_character_, category = NA_character_,
                result = classify_result(character(0)) %>% mutate(unclassified = paste0("UNEXPECTED_", n, "_TAB_PIECES"))))
  }
  list(venue = venue, country = country, category = category, result = classify_result(result_lines))
}

# --- Repair a rare paste artifact where a record boundary's newline was dropped ---
fix_embedded_dates <- function(lines) {
  date_re <- "\\d{2} [A-Z]{3} \\d{4}\\t"
  out <- vector("list", length(lines))
  for (i in seq_along(lines)) {
    ln <- lines[i]
    matches <- str_locate_all(ln, date_re)[[1]]
    split_starts <- matches[matches[, "start"] > 1, "start"]
    if (length(split_starts) > 0) {
      pieces <- character(0)
      prev <- 1
      for (s in split_starts) {
        pieces <- c(pieces, str_sub(ln, prev, s - 1))
        prev <- s
      }
      pieces <- c(pieces, str_sub(ln, prev, -1))
      out[[i]] <- pieces
    } else {
      out[[i]] <- ln
    }
  }
  unlist(out)
}
