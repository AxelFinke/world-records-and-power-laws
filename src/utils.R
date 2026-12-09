library("here")
library("tidyverse")
library("scales")
library("magrittr")
library("hms")
library("RColorBrewer")
library("cowplot")
library("kableExtra")
library("ggtext") # provides functionality for changing font sizes /within/ ggplot text

library("tikzDevice")

# ggplot2's default hue palette (used for sex_colours in main.R)
if (!exists("gg_colour_hue")) {
  gg_colour_hue <- function(n) hcl(h = seq(15, 375, length = n + 1), l = 65, c = 100)[1:n]
}
# options(
#   tikzDocumentDeclaration = c(
#     "\\documentclass[11pt]{article}",
#     "\\usepackage{amssymb, amsmath, graphicx, mathtools, mathdots, stmaryrd}",
#     "\\usepackage{tikz}"
#   )
# )
options(
  tikzDocumentDeclaration = c(
    "\\documentclass[11pt,tikz]{standalone}",
    "\\usepackage{amssymb, amsmath, mathtools, mathdots, stmaryrd}",
    paste0("\\input{", here::here("figpreamble.tex"), "}")
  )
)

figure_type_default <- "tex"
figure_path_default <- here::here("tex", "figures")
dir.create(figure_path_default, showWarnings = FALSE, recursive = TRUE) # the folder is not tracked by git
# table_path_default <- here::here("tex", "tables")

theme_set(theme_classic())


hyp_col <- "#D55E00" # gg_colour_hue(2)[1]
pow_col <- "#0072B2" # gg_colour_hue(2)[2]
lin_col <- hyp_col
band_col <- "#009E73"

data_shape <- 19
data_ignored_shape <- 4


band_alpha <- 0.35

linewidth_default <- 1.4
lineheight_default <- 0.9

severe_col <- "grey30" # "darkred"
heavy_col  <- "grey30" # "darkblue"

# ============================================================ #
# Names, labels, colours and line types of the models
# (single source of truth: used by all figures)
# ============================================================ #
#
# Terminology used in figures, tables and text:
#
# * MODEL CURVE = the curve a model fits to the world records /across/ athletes.
#     - Single curve (one function describes all world records): "Power law"
#     - Envelopes (upper envelope of a family of athlete-specific curves):
#         "Power-law envelope (ours)", "IHC envelope (Yinger)", "Log2 envelope (Yinger)"
#
# * INDIVIDUAL CURVE = the velocity--distance curve of /one/ world-record holder.
#     - "Implied by <envelope>": the member of the envelope's family that touches
#       the envelope at that athlete's world record (uses only the world records).
#     - "Power law fitted to personal records (quantile regression)": fitted by quantile regression (tau = 1) to
#       the athlete's non-dominated personal records, without the world-record race.
#
# Colours (Okabe-Ito colour-blind-safe palette, except our magenta): one colour per model, none of them grey
# (grey is used for the races/data that are not part of a fit) and none of them in the viridis range used for the
# athletes (purple-blue-green-yellow), except where an envelope is drawn thick on top of thin viridis curves.
#   our power-law envelope: magenta (stands out; the model the paper is about)
#   IHC envelope:           orange
#   Log2 envelope:          bluish green
#   power law:              blue (single power law, and the power law fitted to an athlete's races)
# The individual curves implied by an envelope use the colour of that envelope. Line types: solid = model curve /
# implied individual curve. All lines are solid (the individual power laws fitted to an athlete's races are told
# apart by colour and legend).

env_pl_col <- "#D81B60" # power-law envelope (ours): magenta
ihc_col    <- "#E69F00" # IHC envelope (Yinger): orange
log2_col   <- "#009E73" # Log2 envelope (Yinger): bluish green
# pow_col ("#0072B2", defined above): single power law and power laws fitted to an athlete's races

model_levels    <- c("env_pl", "ihc", "log2", "pl")
model_labels    <- c("Power-law envelope (ours)", "IHC envelope (Yinger)", "Log2 envelope (Yinger)", "Power-law model")
model_colours   <- c(env_pl_col, ihc_col, log2_col, pow_col)
model_linetypes <- rep("solid", 4)
model_shapes    <- c(16, 15, 18, 1) # filled = envelope, open = single curve

# Individual curves (one per world-record holder)
individual_model_levels  <- c("env_pl", "ihc", "log2", "separate_pl")
individual_model_labels  <- c(
  "Implied by power-law envelope (ours)",
  "Implied by IHC envelope (Yinger)",
  "Implied by Log2 envelope (Yinger)",
  "Individual power-law model"
)
individual_model_colours   <- c(env_pl_col, ihc_col, log2_col, pow_col)
individual_model_linetypes <- rep("solid", 4)

# Axis labels for the comparison of the two kinds of individual power laws
individual_model_labels_alt <- c(
  env_pl      = "Power law implied by our envelope model\n(uses only world records)",
  separate_pl = "Power law\n(fitted to personal records)"
)

time_legend_title_default <- "Time to exhaustion [min]"
power_legend_title_default <- "Power [J/s]"
model_legend_title_default <- "Model"
metabolic_response_legend_title_default <- "Physiologial response"

convert_time_to_power_hyp <- function(time, cp, wprime) {
  ifelse(time > 0, wprime / time + cp, NA_real_)
}
convert_time_to_power_pow <- function(time, speed, endurance) {
  ifelse(time > 0, speed * time^(endurance - 1), NA_real_)
}
convert_power_to_time_pow <- function(power, speed, endurance) {
  ifelse(power > 0, (power / speed)^(1 / (endurance - 1)), NA_real_)
}
convert_power_to_time_hyp <- function(power, cp, wprime) {
  ifelse(power > cp, wprime / (power - cp), NA_real_)
}
#
# evaluate_ode_solution <- function(t, p, y0 = 0) {
#   theta <- function(p) {
#     1 / p
#   }
#   mu <- function(p) {
#   #   (p / 400)^10
#   #   exp(p / 35)
#     exp(p / 20) / 10000
#   }
#   mu(p) + (y0 - mu(p)) * exp(-theta(p) * t^(1.1))
# }

# evaluate_ode_solution <- function(t, p, y0 = 0) {
#   theta <- function(p) {
#     1 / p^1.2
#   }
#   mu <- function(p) {
#   #   (p / 400)^10
#   #   exp(p / 35)
#     exp(p / 30) / 100000
#   }
#   mu(p) + (y0 - mu(p)) * exp(-theta(p) * t^(1.0))
# }

evaluate_ode_solution <- function(t, p, b = 1, y0 = b) {
  theta <- function(p) {
    1 / p^1.2
  }
  mu <- function(p) {
    3e-4 * (exp(p / 30) - 1)
  }
  b + mu(p) + (y0 - b - mu(p)) * exp(-theta(p) * t)
}

# width_default = 6
# height_default = 3.3

width_default = 3.1
height_default = 2.6

width_large = 8.4
height_large = 5.5

save_figure <- function(
  plot,
  fig_path = figure_path_default,
  fig_name,
  fig_type = figure_type_default,
  width = width_default,
  height = height_default,
  fig_res = "600",
  units = "in",
  onefile = FALSE,
  sleep = 0,
  dev_off = TRUE
) {

  if (dev_off == TRUE) {
    file <- file.path(fig_path, paste0(fig_name, ".", fig_type))
    if (fig_type == "pdf") {
      pdf(file = file, height = height, width = width, onefile = FALSE)
    } else if (fig_type == "png") {
      png(file = file, height = height, width = width, units = units, res = fig_res)
    } else if (fig_type == "tex") {
      tikz(file = file, standAlone = TRUE, width = width, height = height)
    }
  }
  print(plot)
  Sys.sleep(sleep)
  if (dev_off == TRUE) {
    dev.off()
  }
}

