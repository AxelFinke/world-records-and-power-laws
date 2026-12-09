library("here")
source(here("src", "data_cleaning_world_records.R"))
source(here("src", "data_cleaning_individual_athletes.R"))

dir.create(here("data", "derived"), showWarnings = FALSE, recursive = TRUE) # not tracked by git

# ============================================================ #
# The world-record data
# (Olympic running disciplines only)
# ============================================================ #

data_m_tbl <- parse_wr_file(here("data", "raw", "world_records_m.txt")) %>%
  mutate(sex = "m")
data_f_tbl <- parse_wr_file(here("data", "raw", "world_records_f.txt")) %>%
  mutate(sex = "f")

# The dates are needed below (to find the world-record race) but are not written to the derived data.
wr_all_tbl <- bind_rows(data_m_tbl, data_f_tbl) %>%
  filter(performance_notes != "*") %>%
  filter(race_type != "mixed") %>%
  rename("distance" = "distance_m") %>%
  rename("athlete" = "competitor") %>%
  rename("date" = "record_date") %>%
  mutate(time = as.double(performance_hms)) %>%
  select(discipline, athlete, sex, time, distance, date)

wr_tbl <- wr_all_tbl %>%
  filter(discipline %in% olympic_running_disciplines)

wr_tbl %>%
  select(-date) %>%
  write_csv(here("data", "derived", "world_records.csv"))

# World records over 1000 m, the mile and 3000 m: not part of the main analysis, only of the
# check in the appendix on the hyperbolic model (single power law vs single hyperbola over 800 m to 10 km)
wr_all_tbl %>%
  filter(discipline %in% c("1000 Metres", "Mile", "3000 Metres")) %>%
  select(-date) %>%
  write_csv(here("data", "derived", "world_records_extra.csv"))


# ============================================================ #
# Race history for individual athletes
# ============================================================ #

wr_tbl %>%
  distinct(wr_discipline = discipline, athlete, sex, record_date = date, record_time = time) %>%
  pmap_dfr(function(wr_discipline, athlete, sex, record_date, record_time) {
    path <- here("data", "raw", sex, paste0(athlete, ".txt"))
    races <- parse_wa_file(path)

    races %>%
      filter(!is.na(performance_hms), !is.na(distance_m)) %>%
      rename(individual_discipline = discipline) %>%
      mutate(
        discipline = wr_discipline,
        athlete    = athlete,
        sex        = sex,
        distance   = distance_m,
        time       = as.double(performance_hms),
        date_diff  = as.numeric(record_date - date),
        # the race in which the world record was set (exactly one per world record)
        is_wr_race = individual_discipline == wr_discipline & date == record_date & abs(time - record_time) < 0.005
      )
  }) %>%
  select(discipline, individual_discipline, athlete, sex, distance, time, date_diff, is_wr_race) %>%
  write_csv(here("data", "derived", "individual_athletes.csv"))
