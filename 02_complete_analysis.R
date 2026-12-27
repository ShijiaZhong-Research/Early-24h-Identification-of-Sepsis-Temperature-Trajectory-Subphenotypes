# MIMIC-IV temperature-trajectory sepsis subphenotype manuscript: complete analysis
# Run this file from the folder containing mimiciv.csv and mimiciv2.csv.

options(stringsAsFactors = FALSE)

required_packages <- c(
  "readr", "dplyr", "tidyr", "tibble", "officer", "flextable",
  "survival", "ggplot2", "patchwork", "scales", "cowplot", "mice",
  "MatchIt", "glmmTMB", "emmeans", "car"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  install.packages(missing_packages, repos = "https://cloud.r-project.org")
}

still_missing <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(still_missing)) {
  stop("Packages could not be installed: ", paste(still_missing, collapse = ", "))
}

suppressPackageStartupMessages({
  invisible(lapply(required_packages, library, character.only = TRUE))
  library(grid)
})

if (!file.exists("mimiciv.csv") || !file.exists("mimiciv2.csv")) {
  stop("Place mimiciv.csv and mimiciv2.csv in the current working directory.")
}

MODULE_STATUS <- character()

run_module <- function(name, expr) {
  cat("\n========== ", name, " ==========" , "\n", sep = "")
  module_error <- NULL
  tryCatch(
    eval(substitute(expr), envir = new.env(parent = .GlobalEnv)),
    error = function(e) {
      module_error <<- conditionMessage(e)
      message("[FAILED] ", name, ": ", module_error)
    }
  )
  if (is.null(module_error)) {
    MODULE_STATUS[name] <<- "Completed"
    cat("[COMPLETED] ", name, "\n", sep = "")
  } else {
    MODULE_STATUS[name] <<- paste0("FAILED: ", module_error)
  }
  invisible(NULL)
}


run_module("Figure 1 and Figure S2", {
  main_file <- "mimiciv.csv"
  primary_id_file <- "mimiciv2.csv"
  
  out_primary <- "Fig. 1 Temperature trajectories and dynamic classification transitions in the primary cohort.pdf"
  out_temporal <- "Figure S2. Temperature trajectories and dynamic classification transitions in the temporal validation cohort.pdf"
  
  figure_width <- 8.85
  figure_height <- 4.45
  panel_relative_widths <- c(0.72, 1.02)
  font_family <- "Helvetica"
  
  bar_width <- 0.13
  horizontal_gap <- 0.07
  vertical_gap_fraction <- 0.008
  ribbon_alpha <- 0.57
  curve_points <- 70L
  
  mimic_mean <- 37.00390749
  mimic_sd <- 0.59453999
  time_cols <- paste0("time", 1:72)
  temp_cols <- paste0("temp", 1:72)
  
  class_levels <- c("HSR", "HFR", "NT", "HT")
  class_colors <- c(
    HSR = "#B00000",
    HFR = "#3B7D23",
    NT = "#F5A623",
    HT = "#082B63"
  )
  flow_colors <- c(
    HSR = "#B00000",
    HFR = "#3B7D23",
    NT = "#F5A623",
    HT = "#082B63",
    Survival = "#159D63",
    Death = "#111111"
  )
  flow_levels <- c("Death", "HT", "NT", "HFR", "HSR", "Survival")
  
  missing_like <- function(x) {
    z <- toupper(trimws(as.character(x)))
    is.na(z) | z %in% c("", "NA", "N/A", "NULL", "NAN", "NONE", "MISSING", ".")
  }
  
  to_num <- function(x) {
    z <- trimws(as.character(x))
    z[missing_like(z)] <- NA_character_
    suppressWarnings(as.numeric(z))
  }
  
  to_binary <- function(x) {
    z <- tolower(trimws(as.character(x)))
    out <- rep(NA_integer_, length(z))
    out[z %in% c("1", "1.0", "true", "t", "yes", "y", "dead", "death", "deceased", "expired")] <- 1L
    out[z %in% c("0", "0.0", "false", "f", "no", "n", "alive", "survived", "survival")] <- 0L
    out
  }
  
  parse_dt <- function(x) {
    z <- trimws(as.character(x))
    z[missing_like(z)] <- NA_character_
    z <- sub("T", " ", z, fixed = TRUE)
    z <- sub("[[:space:]]+UTC$", "+0000", z, ignore.case = TRUE)
    z <- sub("Z$", "+0000", z)
    z <- sub("([+-][0-9]{2}):([0-9]{2})$", "\\1\\2", z, perl = TRUE)
    
    result <- as.POSIXct(rep(NA_real_, length(z)), origin = "1970-01-01", tz = "UTC")
    formats <- c(
      "%Y-%m-%d %H:%M:%OS%z", "%Y/%m/%d %H:%M:%OS%z",
      "%Y-%m-%d %H:%M%z", "%Y/%m/%d %H:%M%z",
      "%Y-%m-%d %H:%M:%OS", "%Y/%m/%d %H:%M:%OS",
      "%Y-%m-%d %H:%M", "%Y/%m/%d %H:%M",
      "%Y-%m-%d", "%Y/%m/%d",
      "%m/%d/%Y %H:%M:%OS", "%m/%d/%Y %H:%M",
      "%d/%m/%Y %H:%M:%OS", "%d/%m/%Y %H:%M"
    )
    
    for (fmt in formats) {
      i <- which(!is.na(z) & is.na(result))
      if (!length(i)) break
      parsed <- suppressWarnings(as.POSIXct(z[i], format = fmt, tz = "UTC"))
      result[i[!is.na(parsed)]] <- parsed[!is.na(parsed)]
    }
    result
  }
  
  raw <- read_csv(
    main_file,
    col_types = cols(.default = col_character()),
    na = character(),
    show_col_types = FALSE,
    progress = FALSE
  )
  names(raw) <- trimws(names(raw))
  
  needed <- c("stay_id", "si_time", "death_time", "death_30d", time_cols, temp_cols)
  absent <- setdiff(needed, names(raw))
  if (length(absent)) stop("Missing columns in mimiciv.csv: ", paste(absent, collapse = ", "))
  
  raw$stay_id <- trimws(as.character(raw$stay_id))
  if (any(missing_like(raw$stay_id)) || anyDuplicated(raw$stay_id)) {
    stop("mimiciv.csv must contain one non-missing row per stay_id.")
  }
  
  primary_ids_data <- read_csv(
    primary_id_file,
    col_types = cols(.default = col_character()),
    na = character(),
    show_col_types = FALSE,
    progress = FALSE
  )
  names(primary_ids_data) <- trimws(names(primary_ids_data))
  if (!"stay_id" %in% names(primary_ids_data)) stop("mimiciv2.csv must contain a stay_id column.")
  
  primary_ids <- unique(trimws(as.character(primary_ids_data$stay_id)))
  primary_ids <- primary_ids[!missing_like(primary_ids)]
  primary_ids <- intersect(primary_ids, raw$stay_id)
  if (!length(primary_ids)) stop("No primary-cohort stay_id values matched mimiciv.csv.")
  
  raw <- raw %>%
    mutate(cohort = if_else(stay_id %in% primary_ids, "Primary cohort", "Temporal validation cohort"))
  
  raw$si_time_dt <- parse_dt(raw$si_time)
  raw$death_time_dt <- parse_dt(raw$death_time)
  raw$death_30d_flag <- to_binary(raw$death_30d)
  
  if (anyNA(raw$si_time_dt)) stop("si_time contains missing or unparseable values.")
  if (any(!missing_like(raw$death_time) & is.na(raw$death_time_dt))) {
    stop("death_time contains unparseable values.")
  }
  if (anyNA(raw$death_30d_flag)) stop("death_30d contains missing or unrecognized values.")
  
  raw <- raw %>%
    mutate(death_si_h = as.numeric(difftime(death_time_dt, si_time_dt, units = "hours")))
  
  if (any(raw$death_si_h < 0, na.rm = TRUE)) {
    stop("death_time contains values earlier than si_time.")
  }
  
  tlong <- raw %>%
    select(stay_id, all_of(time_cols), all_of(temp_cols)) %>%
    mutate(across(all_of(c(time_cols, temp_cols)), to_num)) %>%
    pivot_longer(
      cols = all_of(c(time_cols, temp_cols)),
      names_to = c(".value", "idx"),
      names_pattern = "^(time|temp)([0-9]+)$"
    ) %>%
    mutate(idx = as.integer(idx)) %>%
    filter(is.finite(time), is.finite(temp), time >= 0, time < 72) %>%
    arrange(stay_id, time, idx) %>%
    mutate(
      z = (temp - mimic_mean) / mimic_sd,
      tr_HT = -0.89548 - 0.00298 * time + 0.00010 * time^2,
      tr_NT = -0.00667 + 0.00050 * time - 0.00001 * time^2,
      tr_HFR = 1.35157 - 0.06946 * time + 0.00065 * time^2,
      tr_HSR = 1.22203 - 0.00590 * time - 0.00007 * time^2,
      e_HT = (z - tr_HT)^2,
      e_NT = (z - tr_NT)^2,
      e_HFR = (z - tr_HFR)^2,
      e_HSR = (z - tr_HSR)^2
    )
  
  classify_window <- function(data, upper) {
    data %>%
      filter(time < upper) %>%
      group_by(stay_id) %>%
      summarise(
        e_HT = sum(e_HT),
        e_NT = sum(e_NT),
        e_HFR = sum(e_HFR),
        e_HSR = sum(e_HSR),
        .groups = "drop"
      ) %>%
      mutate(
        best = pmin(e_HT, e_NT, e_HFR, e_HSR),
        phenotype = case_when(
          best == e_HT ~ "HT",
          best == e_NT ~ "NT",
          best == e_HFR ~ "HFR",
          best == e_HSR ~ "HSR",
          TRUE ~ NA_character_
        )
      ) %>%
      select(stay_id, phenotype)
  }
  
  c24 <- classify_window(tlong, 24) %>% rename(class24 = phenotype)
  c48 <- classify_window(tlong, 48) %>% rename(class48 = phenotype)
  c72 <- classify_window(tlong, 72) %>% rename(class72 = phenotype)
  
  patients <- raw %>%
    select(stay_id, cohort, death_si_h, death_30d_flag) %>%
    left_join(c24, by = "stay_id") %>%
    left_join(c48, by = "stay_id") %>%
    left_join(c72, by = "stay_id")
  
  if (anyNA(patients[c("class24", "class48", "class72")])) {
    stop("Some patients lack a 24-h, 48-h, or 72-h temperature classification.")
  }
  if (!any(patients$cohort == "Primary cohort") ||
      !any(patients$cohort == "Temporal validation cohort")) {
    stop("Both cohorts must contain patients.")
  }
  
  patients <- patients %>%
    mutate(
      state24 = if_else(!is.na(death_si_h) & death_si_h <= 24, "Death", class24),
      state48 = if_else(!is.na(death_si_h) & death_si_h <= 48, "Death", class48),
      state72 = if_else(!is.na(death_si_h) & death_si_h <= 72, "Death", class72),
      state30 = if_else(death_30d_flag == 1L, "Death", "Survival")
    )
  
  make_temperature_plot <- function(temperature_data, cohort_patients) {
    patient_hour <- temperature_data %>%
      inner_join(cohort_patients %>% select(stay_id, class72), by = "stay_id") %>%
      mutate(hour = pmin(floor(time), 71L)) %>%
      group_by(stay_id, class72, hour) %>%
      summarise(
        patient_hour_temp = mean(temp, na.rm = TRUE),
        .groups = "drop"
      )
    
    curve <- patient_hour %>%
      group_by(class72, hour) %>%
      summarise(
        n = n(),
        mean_temperature = mean(patient_hour_temp, na.rm = TRUE),
        sd_temperature = sd(patient_hour_temp, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      mutate(
        se = sd_temperature / sqrt(n),
        lower_ci = if_else(n >= 2, mean_temperature - 1.96 * se, NA_real_),
        upper_ci = if_else(n >= 2, mean_temperature + 1.96 * se, NA_real_),
        class72 = factor(class72, levels = class_levels)
      ) %>%
      arrange(class72, hour)
    
    ggplot(
      curve,
      aes(x = hour, y = mean_temperature, color = class72, fill = class72, group = class72)
    ) +
      geom_ribbon(
        aes(ymin = lower_ci, ymax = upper_ci),
        alpha = 0.16,
        color = NA,
        show.legend = FALSE,
        na.rm = TRUE
      ) +
      geom_line(
        linewidth = 0.9,
        lineend = "round",
        linejoin = "round",
        show.legend = FALSE,
        na.rm = TRUE
      ) +
      scale_color_manual(values = class_colors, limits = class_levels, drop = FALSE) +
      scale_fill_manual(values = class_colors, limits = class_levels, drop = FALSE) +
      scale_x_continuous(
        limits = c(0, 72),
        breaks = seq(0, 72, by = 12),
        expand = expansion(mult = c(0, 0))
      ) +
      scale_y_continuous(
        breaks = c(36.4, 36.8, 37.2, 37.6, 38.0),
        labels = label_number(accuracy = 0.1),
        expand = expansion(mult = c(0, 0))
      ) +
      coord_cartesian(ylim = c(36.3, 38.0), clip = "on") +
      labs(x = "Hours after suspected infection", y = "Temperature (°C)") +
      theme_classic(base_family = font_family, base_size = 9.5) +
      theme(
        axis.title.x = element_text(size = 9.5, color = "black", margin = margin(t = 6)),
        axis.title.y = element_text(size = 9.5, color = "black", margin = margin(r = 5)),
        axis.text = element_text(size = 8.5, color = "black"),
        axis.line = element_line(linewidth = 0.45, color = "black"),
        axis.ticks = element_line(linewidth = 0.45, color = "black"),
        axis.ticks.length = grid::unit(1.25, "mm"),
        panel.grid = element_blank(),
        legend.position = "none",
        plot.margin = margin(t = 7, r = 3, b = 5, l = 4, unit = "mm")
      )
  }
  
  make_flow_plot <- function(dat) {
    n_total <- nrow(dat)
    
    state_long <- bind_rows(
      dat %>% transmute(stage = 1L, category = state24),
      dat %>% transmute(stage = 2L, category = state48),
      dat %>% transmute(stage = 3L, category = state72),
      dat %>% transmute(stage = 4L, category = state30)
    ) %>%
      mutate(category = factor(category, levels = flow_levels))
    
    nodes <- state_long %>%
      count(stage, category, name = "n", .drop = TRUE) %>%
      arrange(stage, category) %>%
      group_by(stage) %>%
      mutate(ymin = cumsum(n) - n, ymax = cumsum(n)) %>%
      ungroup() %>%
      mutate(x = as.numeric(stage))
    
    flows <- bind_rows(
      dat %>% count(from = state24, to = state48, name = "n") %>% mutate(segment = 1L),
      dat %>% count(from = state48, to = state72, name = "n") %>% mutate(segment = 2L),
      dat %>% count(from = state72, to = state30, name = "n") %>% mutate(segment = 3L)
    ) %>%
      mutate(from = as.character(from), to = as.character(to))
    
    source <- nodes %>%
      transmute(segment = stage, from = as.character(category), y0 = ymin)
    
    target <- nodes %>%
      transmute(segment = stage - 1L, to = as.character(category), y1 = ymin)
    
    flows <- flows %>%
      left_join(source, by = c("segment", "from")) %>%
      left_join(target, by = c("segment", "to")) %>%
      mutate(
        from_rank = match(from, flow_levels),
        to_rank = match(to, flow_levels)
      ) %>%
      arrange(segment, from_rank, to_rank) %>%
      group_by(segment, from) %>%
      mutate(y0_low = y0 + cumsum(n) - n, y0_high = y0_low + n) %>%
      ungroup() %>%
      arrange(segment, to_rank, from_rank) %>%
      group_by(segment, to) %>%
      mutate(y1_low = y1 + cumsum(n) - n, y1_high = y1_low + n) %>%
      ungroup()
    
    make_polygon <- function(z, id) {
      x0 <- z$segment + bar_width / 2 + horizontal_gap
      x1 <- z$segment + 1 - bar_width / 2 - horizontal_gap
      tt <- seq(0, 1, length.out = curve_points)
      smooth <- 3 * tt^2 - 2 * tt^3
      xs <- x0 + (x1 - x0) * tt
      lo <- z$y0_low + (z$y1_low - z$y0_low) * smooth
      hi <- z$y0_high + (z$y1_high - z$y0_high) * smooth
      data.frame(x = c(xs, rev(xs)), y = c(lo, rev(hi)), id = id, from = z$from)
    }
    
    ribbons <- bind_rows(lapply(seq_len(nrow(flows)), function(i) {
      make_polygon(flows[i, , drop = FALSE], i)
    }))
    
    gap <- max(2, n_total * vertical_gap_fraction)
    bars <- nodes %>%
      arrange(stage, ymin) %>%
      group_by(stage) %>%
      mutate(
        first = row_number() == 1L,
        last = row_number() == n(),
        shrink = pmin(gap / 2, pmax(0, (ymax - ymin) * 0.40)),
        rect_ymin = ymin + if_else(first, 0, shrink),
        rect_ymax = ymax - if_else(last, 0, shrink)
      ) %>%
      ungroup() %>%
      mutate(xmin = x - bar_width / 2, xmax = x + bar_width / 2)
    
    ggplot() +
      geom_polygon(
        data = ribbons,
        aes(x = x, y = y, group = id, fill = from),
        color = NA, alpha = ribbon_alpha, show.legend = FALSE
      ) +
      geom_rect(
        data = bars,
        aes(xmin = xmin, xmax = xmax, ymin = rect_ymin, ymax = rect_ymax, fill = category),
        color = NA, show.legend = TRUE
      ) +
      scale_fill_manual(
        values = flow_colors,
        limits = names(flow_colors),
        breaks = c("HSR", "HFR", "NT", "HT", "Survival", "Death"),
        drop = FALSE,
        name = NULL
      ) +
      guides(fill = guide_legend(
        nrow = 1,
        byrow = TRUE,
        override.aes = list(alpha = 1, colour = NA)
      )) +
      scale_x_continuous(
        breaks = 1:4,
        labels = c("24", "48", "72", "Day 30"),
        limits = c(0.65, 4.35),
        expand = expansion(mult = 0)
      ) +
      scale_y_continuous(
        breaks = pretty_breaks(n = 6),
        labels = comma,
        expand = expansion(mult = c(0, 0.02))
      ) +
      coord_cartesian(ylim = c(0, n_total), clip = "off") +
      labs(x = "Time (h)", y = "Number of patients") +
      theme_classic(base_size = 8.5, base_family = font_family) +
      theme(
        plot.title = element_blank(),
        plot.subtitle = element_blank(),
        legend.position = "top",
        legend.direction = "horizontal",
        legend.justification = "center",
        legend.text = element_text(size = 8, color = "black"),
        legend.key.size = grid::unit(3.2, "mm"),
        legend.key.width = grid::unit(4.5, "mm"),
        legend.spacing.x = grid::unit(2, "mm"),
        legend.margin = margin(0, 0, 4, 0),
        axis.title.x = element_text(size = 9, color = "black", margin = margin(t = 7)),
        axis.title.y = element_text(size = 9, color = "black", margin = margin(r = 6)),
        axis.text.x = element_text(size = 8.5, color = "black", margin = margin(t = 3)),
        axis.text.y = element_text(size = 8, color = "black"),
        axis.line = element_line(linewidth = 0.4, color = "black"),
        axis.ticks = element_line(linewidth = 0.35, color = "black"),
        panel.grid = element_blank(),
        plot.margin = margin(t = 7, r = 4, b = 5, l = 4, unit = "mm")
      )
  }
  
  make_cohort_figure <- function(cohort_name) {
    cohort_patients <- patients %>% filter(cohort == cohort_name)
    if (nrow(cohort_patients) == 0) stop("No patients found for ", cohort_name, ".")
    
    panel_a <- make_temperature_plot(tlong, cohort_patients)
    panel_b <- make_flow_plot(cohort_patients)
    
    cowplot::plot_grid(
      panel_a,
      panel_b,
      nrow = 1,
      rel_widths = panel_relative_widths,
      labels = c("A", "B"),
      label_size = 11,
      label_fontface = "bold",
      label_x = 0.015,
      label_y = 0.99,
      hjust = 0,
      vjust = 1,
      align = "h",
      axis = "tb"
    )
  }
  
  if (!capabilities("cairo")) stop("Cairo support is required for PDF export.")
  
  primary_figure <- make_cohort_figure("Primary cohort")
  temporal_figure <- make_cohort_figure("Temporal validation cohort")
  
  ggsave(
    filename = out_primary,
    plot = primary_figure,
    device = grDevices::cairo_pdf,
    width = figure_width,
    height = figure_height,
    units = "in",
    family = font_family,
    bg = "white",
    limitsize = FALSE
  )
  
  ggsave(
    filename = out_temporal,
    plot = temporal_figure,
    device = grDevices::cairo_pdf,
    width = figure_width,
    height = figure_height,
    units = "in",
    family = font_family,
    bg = "white",
    limitsize = FALSE
  )
})


run_module("Figure S3", {
  main_file <- "mimiciv.csv"
  primary_file <- "mimiciv2.csv"
  output_file <- paste0(
    "Figure S3. Classification agreement and intra-class cohesion with accumulating ",
    "temperature information in the primary and temporal validation cohorts.pdf"
  )
  
  mimic_mean <- 37.00390749
  mimic_sd <- 0.59453999
  class_levels <- c("HSR", "HFR", "NT", "HT")
  figure_width <- 21.8
  figure_height <- 10.8
  font_family <- "Arial"
  COL_CRUDE <- "#6B7785"
  box_fill <- "#F4F6F8"
  box_border <- "#2A2A2A"
  
  missing_like <- function(x) {
    z <- trimws(as.character(x))
    is.na(z) | toupper(z) %in% c("", "NA", "N/A", "NULL", "NAN", "NONE", "MISSING", ".")
  }
  
  to_num <- function(x) {
    z <- trimws(as.character(x))
    z[missing_like(z)] <- NA_character_
    suppressWarnings(as.numeric(z))
  }
  
  to_binary <- function(x) {
    z <- tolower(trimws(as.character(x)))
    out <- rep(NA_integer_, length(z))
    out[z %in% c("1", "1.0", "true", "t", "yes", "y", "dead", "death", "deceased", "expired")] <- 1L
    out[z %in% c("0", "0.0", "false", "f", "no", "n", "alive", "survived", "survival")] <- 0L
    out
  }
  
  parse_dt <- function(x) {
    z <- trimws(as.character(x))
    z[missing_like(z)] <- NA_character_
    z <- sub("T", " ", z, fixed = TRUE)
    z <- sub("[[:space:]]+UTC$", "+0000", z, ignore.case = TRUE)
    z <- sub("Z$", "+0000", z)
    z <- sub("([+-][0-9]{2}):([0-9]{2})$", "\\1\\2", z, perl = TRUE)
    result <- as.POSIXct(rep(NA_real_, length(z)), origin = "1970-01-01", tz = "UTC")
    formats <- c(
      "%Y-%m-%d %H:%M:%OS%z", "%Y/%m/%d %H:%M:%OS%z",
      "%Y-%m-%d %H:%M%z", "%Y/%m/%d %H:%M%z",
      "%Y-%m-%d %H:%M:%OS", "%Y/%m/%d %H:%M:%OS",
      "%Y-%m-%d %H:%M", "%Y/%m/%d %H:%M", "%Y-%m-%d", "%Y/%m/%d",
      "%m/%d/%Y %H:%M:%OS", "%m/%d/%Y %H:%M",
      "%d/%m/%Y %H:%M:%OS", "%d/%m/%Y %H:%M"
    )
    for (fmt in formats) {
      i <- which(!is.na(z) & is.na(result))
      if (!length(i)) break
      parsed <- suppressWarnings(as.POSIXct(z[i], format = fmt, tz = "UTC"))
      ok <- !is.na(parsed)
      result[i[ok]] <- parsed[ok]
    }
    result
  }
  
  fmt_percent <- function(x) {
    ifelse(is.finite(x), sprintf("%.1f%%", x * 100), "NA")
  }
  
  ri_fast <- function(a, b) {
    ok <- !is.na(a) & !is.na(b)
    a <- a[ok]
    b <- b[ok]
    n <- length(a)
    if (n < 2L) return(NA_real_)
    tab <- table(factor(a, levels = class_levels), factor(b, levels = class_levels))
    choose2 <- function(x) sum(as.numeric(x) * (as.numeric(x) - 1) / 2)
    total <- n * (n - 1) / 2
    same <- choose2(tab)
    different <- total - choose2(rowSums(tab)) - choose2(colSums(tab)) + same
    (same + different) / total
  }
  
  if (!file.exists(main_file) || !file.exists(primary_file)) {
    stop("Place mimiciv.csv and mimiciv2.csv in the working directory.")
  }
  
  raw <- read_csv(main_file, col_types = cols(.default = col_character()), na = character(),
                  show_col_types = FALSE, progress = FALSE)
  primary <- read_csv(primary_file, col_types = cols(.default = col_character()), na = character(),
                      show_col_types = FALSE, progress = FALSE)
  names(raw) <- trimws(names(raw))
  names(primary) <- trimws(names(primary))
  
  required_cols <- c("stay_id", "si_time", "death_time", "death_30d")
  absent <- setdiff(required_cols, names(raw))
  if (length(absent)) stop("Missing columns in mimiciv.csv: ", paste(absent, collapse = ", "))
  if (!"stay_id" %in% names(primary)) stop("mimiciv2.csv must contain stay_id.")
  
  raw$stay_id <- trimws(as.character(raw$stay_id))
  if (any(missing_like(raw$stay_id)) || anyDuplicated(raw$stay_id)) {
    stop("mimiciv.csv must contain one non-missing row per stay_id.")
  }
  primary_ids <- unique(trimws(as.character(primary$stay_id)))
  primary_ids <- primary_ids[!missing_like(primary_ids)]
  primary_ids <- intersect(primary_ids, raw$stay_id)
  if (!length(primary_ids)) stop("No primary-cohort stay_id values matched mimiciv.csv.")
  
  raw$cohort <- ifelse(raw$stay_id %in% primary_ids, "Primary cohort", "Temporal validation cohort")
  raw$si_time_dt <- parse_dt(raw$si_time)
  raw$death_time_dt <- parse_dt(raw$death_time)
  if (anyNA(raw$si_time_dt)) stop("si_time contains missing or unparseable values.")
  if (any(!missing_like(raw$death_time) & is.na(raw$death_time_dt))) {
    stop("death_time contains unparseable values.")
  }
  raw$death_30d_flag <- to_binary(raw$death_30d)
  if (anyNA(raw$death_30d_flag)) stop("death_30d contains missing or unrecognized values.")
  raw$death_si_h <- as.numeric(difftime(raw$death_time_dt, raw$si_time_dt, units = "hours"))
  if (any(raw$death_si_h < 0, na.rm = TRUE)) stop("death_time contains values earlier than si_time.")
  if (any(!is.na(raw$death_si_h) & raw$death_si_h <= 720 & raw$death_30d_flag == 0L)) {
    stop("Some patients died within 30 days after SI but have death_30d = 0.")
  }
  
  time_ids <- as.integer(sub("^time", "", grep("^time[0-9]+$", names(raw), value = TRUE)))
  temp_ids <- as.integer(sub("^temp", "", grep("^temp[0-9]+$", names(raw), value = TRUE)))
  ids <- sort(intersect(time_ids, temp_ids))
  if (!length(ids)) stop("No paired timeN/tempN columns found.")
  time_cols <- paste0("time", ids)
  temp_cols <- paste0("temp", ids)
  
  tlong <- raw %>%
    select(stay_id, all_of(time_cols), all_of(temp_cols)) %>%
    mutate(across(all_of(c(time_cols, temp_cols)), to_num)) %>%
    pivot_longer(
      cols = all_of(c(time_cols, temp_cols)),
      names_to = c(".value", "idx"),
      names_pattern = "^(time|temp)([0-9]+)$"
    ) %>%
    mutate(idx = as.integer(idx)) %>%
    filter(is.finite(time), is.finite(temp), time >= 0, time < 72, temp >= 32, temp <= 44) %>%
    arrange(stay_id, time, idx) %>%
    mutate(
      z = (temp - mimic_mean) / mimic_sd,
      e_HT = (z - (-0.89548 - 0.00298 * time + 0.00010 * time^2))^2,
      e_NT = (z - (-0.00667 + 0.00050 * time - 0.00001 * time^2))^2,
      e_HFR = (z - (1.35157 - 0.06946 * time + 0.00065 * time^2))^2,
      e_HSR = (z - (1.22203 - 0.00590 * time - 0.00007 * time^2))^2
    )
  
  classify_at <- function(hours) {
    tlong %>%
      filter(time < hours) %>%
      group_by(stay_id) %>%
      summarise(
        e_HT = sum(e_HT), e_NT = sum(e_NT),
        e_HFR = sum(e_HFR), e_HSR = sum(e_HSR),
        .groups = "drop"
      ) %>%
      mutate(
        best = pmin(e_HT, e_NT, e_HFR, e_HSR),
        phenotype = case_when(
          best == e_HT ~ "HT",
          best == e_NT ~ "NT",
          best == e_HFR ~ "HFR",
          best == e_HSR ~ "HSR",
          TRUE ~ NA_character_
        )
      ) %>%
      select(stay_id, phenotype)
  }
  
  c24 <- classify_at(24) %>% rename(class24 = phenotype)
  c48 <- classify_at(48) %>% rename(class48 = phenotype)
  c72 <- classify_at(72) %>% rename(class72 = phenotype)
  
  patients <- raw %>%
    select(stay_id, cohort, death_si_h, death_30d_flag) %>%
    left_join(c24, by = "stay_id") %>%
    left_join(c48, by = "stay_id") %>%
    left_join(c72, by = "stay_id") %>%
    mutate(
      state24 = if_else(!is.na(death_si_h) & death_si_h <= 24, "Death", class24),
      state48 = if_else(!is.na(death_si_h) & death_si_h <= 48, "Death", class48),
      state72 = if_else(!is.na(death_si_h) & death_si_h <= 72, "Death", class72),
      state30 = if_else(death_30d_flag == 1L, "Death", "Survival")
    )
  if (!any(patients$cohort == "Primary cohort") ||
      !any(patients$cohort == "Temporal validation cohort")) {
    stop("Both cohorts must contain patients.")
  }
  
  periods <- data.frame(
    start = c(24L, 48L, 24L),
    end = c(48L, 72L, 72L),
    period = c("24 \u2192 48 h", "48 \u2192 72 h", "24 \u2192 72 h")
  )
  results <- list()
  class_results <- list()
  for (cc in c("Primary cohort", "Temporal validation cohort")) {
    z <- filter(patients, cohort == cc)
    for (i in seq_len(nrow(periods))) {
      st <- periods$start[i]
      en <- periods$end[i]
      a <- z[[paste0("class", st)]]
      b <- z[[paste0("class", en)]]
      # Include every stay with both classifications, regardless of survival.
      ok <- !is.na(a) & !is.na(b)
      results[[length(results) + 1L]] <- data.frame(
        cohort = cc,
        period = periods$period[i],
        start = st,
        end = en,
        agreement = if (any(ok)) mean(a[ok] == b[ok]) else NA_real_,
        ri = ri_fast(a[ok], b[ok])
      )

      # Among stays with both classifications, group by the starting subphenotype.
      # Count stays still in that group at the end (use 48 h as the start for 48 to 72 h).
      tab <- table(factor(a[ok], levels = class_levels),
                   factor(b[ok], levels = class_levels))
      n_start <- as.numeric(rowSums(tab))
      n_same  <- as.numeric(diag(tab))
      stopifnot(sum(n_start) == sum(ok), sum(n_same) == sum(a[ok] == b[ok]))
      class_results[[length(class_results) + 1L]] <- data.frame(
        cohort = cc, period = periods$period[i], start = st, end = en,
        subtype = factor(class_levels, levels = class_levels),
        n_start = n_start, n_same = n_same,
        agreement = ifelse(n_start > 0, n_same / n_start, NA_real_)
      )
    }
  }
  metrics <- bind_rows(results)
  metrics <- metrics %>%
    mutate(agreement_label = fmt_percent(agreement), ri_label = fmt_percent(ri))
  period_levels <- periods$period
  class_metrics <- bind_rows(class_results) %>%
    mutate(agreement_label = fmt_percent(agreement))

  # Use a single colour and four open symbols in the same order in each time interval.

  class_shapes <- c(HSR = 21, HFR = 24, NT = 22, HT = 23)
  base_theme <- theme_classic(base_size = 20, base_family = font_family) +
    theme(
      axis.text = element_text(size = 19, color = "#242424"),
      axis.text.x = element_text(size = 18, margin = margin(t = 6)),
      axis.title.x = element_blank(),
      axis.title.y = element_text(size = 20, face = "bold", color = "#242424",
                                  margin = margin(r = 6)),
      axis.line = element_line(linewidth = 0.75, color = "#292929"),
      axis.ticks = element_line(linewidth = 0.65, color = "#292929"),
      panel.grid.major.y = element_line(color = "#D7DDE4", linewidth = 0.6),
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", size = 26, color = "#111111",
                                hjust = 0, margin = margin(b = 8)),
      plot.margin = margin(t = 2, r = 10, b = 8, l = 6),
      legend.title = element_blank(),
      legend.text = element_text(size = 19, color = "#242424"),
      legend.key.spacing.x = grid::unit(17, "pt"),
      legend.margin = margin(0, 0, 0, 0)
    )

  # Keep the grid lines from running through the percentage labels.
  percent_label <- function(...) {
    geom_label(..., family = font_family, fontface = "bold", color = COL_CRUDE,
               fill = "white", linewidth = 0, label.r = grid::unit(0, "pt"),
               label.padding = grid::unit(1, "pt"), show.legend = FALSE, na.rm = TRUE)
  }

  # A and D: overall agreement.
  make_agreement <- function(cohort_name, panel_label) {
    dd <- metrics %>%
      filter(cohort == cohort_name) %>%
      mutate(period = factor(period, levels = period_levels))
    ggplot(dd, aes(period, agreement)) +
      geom_point(color = COL_CRUDE, size = 5.3, na.rm = TRUE) +
      percent_label(aes(label = agreement_label), vjust = -0.64, size = 7.0) +
      scale_x_discrete(drop = FALSE) +
      scale_y_continuous(
        limits = c(0.60, 1.00), breaks = seq(0.60, 1.00, 0.10),
        labels = percent_format(accuracy = 1), expand = expansion(mult = c(0.01, 0.04))
      ) +
      labs(title = panel_label, x = NULL, y = "Agreement (%)") +
      base_theme
  }

  # B and E: agreement conditional on the subphenotype at the start of each interval.
  # Both cohorts share the same y-axis range.
  class_floor <- min(0.50, floor(10 * class_metrics$agreement) / 10, na.rm = TRUE)
  class_span <- 1 - class_floor

  # Choose among all 16 above/below layouts for each set of four labels.
  # Penalise clipping and close labels without changing the height of any point.
  place_labels <- function(y) {
    pos <- (y - class_floor) / class_span
    sides <- as.matrix(expand.grid(rep(list(c(1, -1)), length(y))))
    loss <- apply(sides, 1, function(s) {
      txt <- pos + s * 0.083
      gap <- abs(diff(txt))
      1000 * sum(txt < 0.005 | txt > 1.015, na.rm = TRUE) +
        100 * sum(pmax(0, 0.115 - gap), na.rm = TRUE) + sum(s < 0) -
        0.1 * sum(pmin(gap, 0.20), na.rm = TRUE)
    })
    y + sides[which.min(loss), ] * 0.083 * class_span
  }

  make_by_class <- function(cohort_name, panel_label) {
    dd <- class_metrics %>%
      filter(cohort == cohort_name) %>%
      group_by(period) %>%
      arrange(subtype, .by_group = TRUE) %>%
      mutate(
        x = match(period, period_levels) + (as.integer(subtype) - 2.5) * 0.21,
        label_y = place_labels(agreement)
      ) %>%
      ungroup()

    ggplot(dd, aes(x, agreement)) +
      geom_vline(xintercept = c(1.5, 2.5), color = "#D7DDE4",
                 linetype = "dotted", linewidth = 0.55) +
      geom_point(aes(shape = subtype), color = COL_CRUDE, fill = "white",
                 size = 5.2, stroke = 1.4, na.rm = TRUE, show.legend = panel_label == "B") +
      percent_label(aes(y = label_y, label = agreement_label), size = 5.95) +
      scale_shape_manual(name = NULL, values = class_shapes, breaks = class_levels,
                         drop = FALSE, guide = guide_legend(order = 1, nrow = 1)) +
      scale_x_continuous(breaks = 1:3, labels = period_levels,
                         limits = c(0.5, 3.5), expand = expansion(mult = 0)) +
      scale_y_continuous(breaks = seq(class_floor, 1, 0.10),
                         labels = percent_format(accuracy = 1)) +
      coord_cartesian(ylim = c(class_floor - 0.04 * class_span, 1 + 0.06 * class_span),
                      expand = FALSE) +
      labs(title = panel_label, x = NULL, y = "Subphenotype-specific\nagreement (%)") +
      base_theme
  }

  # C and F: Rand Index for consecutive windows and comparisons with 24 h.
  series_consecutive <- "Cohesion between ti and ti+1"
  series_baseline <- "Cohesion between ti and 24 h"
  linetype_values <- c(
    "Cohesion between ti and ti+1" = "solid",
    "Cohesion between ti and 24 h" = "dashed"
  )

  make_ri <- function(cohort_name, panel_label) {
    dd <- filter(metrics, cohort == cohort_name)
    curves <- bind_rows(
      filter(dd, (start == 24 & end == 48) | (start == 48 & end == 72)) %>% mutate(series = series_consecutive),
      filter(dd, start == 24) %>% mutate(series = series_baseline)
    ) %>%
      mutate(
        series = factor(series, levels = c(series_consecutive, series_baseline)),
        endpoint = factor(end, levels = c(48, 72))
      )
    labels <- curves %>%
      filter(!(end == 48 & series == series_baseline)) %>%
      mutate(vjust = ifelse(end == 48, -0.99, ifelse(series == series_consecutive, -0.64, 1.64)))

    ggplot(curves, aes(endpoint, ri, group = series, linetype = series)) +
      geom_line(color = COL_CRUDE, linewidth = 1.65, na.rm = TRUE, show.legend = panel_label == "C") +
      geom_point(color = COL_CRUDE, size = 5.2, na.rm = TRUE, show.legend = FALSE) +
      percent_label(aes(label = ri_label, vjust = vjust), data = labels, size = 6.9) +
      scale_linetype_manual(name = NULL, values = linetype_values,
                            breaks = c(series_consecutive, series_baseline),
                            guide = guide_legend(order = 2, nrow = 1, keywidth = grid::unit(2.5, "cm"))) +
      scale_x_discrete(labels = c("48 h", "72 h"), drop = FALSE) +
      scale_y_continuous(
        limits = c(0.70, 1.00), breaks = seq(0.70, 1.00, 0.10),
        labels = percent_format(accuracy = 1), expand = expansion(mult = c(0.015, 0.025))
      ) +
      labs(title = panel_label, x = NULL, y = "Rand Index (%)") +
      base_theme
  }

  make_strip <- function(label) {
    ggplot() +
      annotate("rect", xmin = 0.22, xmax = 1.78, ymin = -0.08, ymax = 2.08,
               fill = box_fill, color = box_border, linewidth = 1.0) +
      annotate("text", x = 1, y = 1, label = label, angle = 90, fontface = "bold",
               size = 6.25, family = font_family, color = "#111111", hjust = 0.5, vjust = 0.5) +
      coord_cartesian(xlim = c(0, 2), ylim = c(-0.12, 2.12), expand = FALSE, clip = "off") +
      theme_void() + theme(plot.margin = margin(0, 0, 0, 0))
  }

  # Shared legend, then a cohort strip and three panels per row.
  # The layout letters denote patchwork areas, independent of the panel labels.
  fig <- wrap_plots(
    guide_area(),
    make_strip("Primary cohort"),
    make_agreement("Primary cohort", "A"),
    make_by_class("Primary cohort", "B"),
    make_ri("Primary cohort", "C"),
    make_strip("Temporal validation cohort"),
    make_agreement("Temporal validation cohort", "D"),
    make_by_class("Temporal validation cohort", "E"),
    make_ri("Temporal validation cohort", "F"),
    design = "AAAA\nBCDE\nFGHI", widths = c(0.19, 1, 1.90, 0.92),
    heights = c(0.115, 1, 1), guides = "collect"
  ) & theme(
    legend.position = "top", legend.direction = "horizontal", legend.box = "horizontal",
    legend.justification = "center", legend.spacing.x = grid::unit(1.1, "cm"),
    legend.box.margin = margin(t = 0, b = 0), legend.box.spacing = grid::unit(0, "pt"),
    plot.background = element_rect(fill = "white", color = NA)
  )

  if (!capabilities("cairo")) stop("Cairo support is required for vector PDF output.")
  ggsave(
    filename = output_file, plot = fig,
    width = figure_width, height = figure_height, units = "in",
    device = grDevices::cairo_pdf, family = font_family,
    bg = "white", limitsize = FALSE
  )
})


run_module("Table 1 and Tables S1–S4", {
  MAIN <- "mimiciv.csv"
  PRIMARY_ID_FILE <- "mimiciv2.csv"
  GROUPS <- c("HSR", "HFR", "NT", "HT")
  GROUP_LABELS <- c(
    HSR = "Hyperthermic\nSlow Resolvers",
    HFR = "Hyperthermic\nFast Resolvers",
    NT = "Normothermic",
    HT = "Hypothermic"
  )
  MU <- 37.00390749
  SD <- 0.59453999
  TIME_COLS <- paste0("time", 1:72)
  TEMP_COLS <- paste0("temp", 1:72)
  
  OUT_DOCX <- "Table 1. Patient characteristics and outcomes by 72-h temperature-trajectory subphenotype in the primary cohort.docx"
  OUT_PRIMARY <- "Table S1. Patient characteristics and outcomes by 72-h temperature-trajectory subphenotype in the primary cohort.docx"
  OUT_TEMPORAL <- "Table S2. Patient characteristics and outcomes by 72-h temperature-trajectory subphenotype in the temporal validation cohort.docx"
  OUT_PRIMARY_LONG <- "Table S3. Longitudinal laboratory measurements according to 24-h and 72-h temperature-trajectory classifications in the primary cohort.docx"
  OUT_TEMPORAL_LONG <- "Table S4. Longitudinal laboratory measurements according to 24-h and 72-h temperature-trajectory classifications in the temporal validation cohort.docx"
  
  TABLE_TITLE <- "Table 1. Patient characteristics and outcomes by 72-h temperature-trajectory subphenotype in the primary cohort"
  TITLE_PRIMARY <- "Table S1. Patient characteristics and outcomes by 72-h temperature-trajectory subphenotype in the primary cohort"
  TITLE_TEMPORAL <- "Table S2. Patient characteristics and outcomes by 72-h temperature-trajectory subphenotype in the temporal validation cohort"
  TITLE_PRIMARY_LONG <- "Table S3. Longitudinal laboratory measurements according to 24-h and 72-h temperature-trajectory classifications in the primary cohort"
  TITLE_TEMPORAL_LONG <- "Table S4. Longitudinal laboratory measurements according to 24-h and 72-h temperature-trajectory classifications in the temporal validation cohort"
  
  CONTINUOUS_LABELS <- c(
    age = "Age, years", height = "Height, cm", weight = "Weight, kg",
    bmi = "Body mass index, kg/m²", charlson = "Charlson Comorbidity Index",
    sofa_baseline = "Baseline SOFA score", sofa_72h = "Maximum SOFA score within 72 hours",
    map_base = "Mean arterial pressure, mmHg", hr_base = "Heart rate, beats/min",
    rr_base = "Respiratory rate, breaths/min", temp_base = "Temperature, °C",
    wbc_base = "White blood cell count, ×10⁹/L", hb_base = "Hemoglobin, g/L",
    plt_base = "Platelet count, ×10⁹/L", lactate_base = "Lactate, mmol/L",
    creatinine_base = "Creatinine, mg/dL", glob_base = "Globulin, g/L",
    n_temp_hours = "Total valid hourly temperature observations",
    temp_day0_nhour = "Valid hourly temperature observations, D0",
    temp_day1_nhour = "Valid hourly temperature observations, D1",
    temp_day2_nhour = "Valid hourly temperature observations, D2",
    first_temp_hour = "Time to first valid temperature, hours",
    ivig_time_h = "Time to first IVIG administration, hours"
  )
  
  BINARY_LABELS <- c(
    sex = "Male sex, No. (%)",
    htn = "Hypertension, No. (%)", chf = "Congestive heart failure, No. (%)",
    cpd = "Chronic pulmonary disease, No. (%)", dm = "Diabetes mellitus, No. (%)",
    ckd = "Chronic kidney disease, No. (%)", liver_dz = "Chronic liver disease, No. (%)",
    met_cancer = "Metastatic cancer, No. (%)", immune_dys = "Potential immune dysfunction, No. (%)",
    mv_pre = "Prior mechanical ventilation, No. (%)",
    vaso_pre = "Prior vasoactive agent use, No. (%)", crrt_pre = "Prior CRRT, No. (%)",
    mv = "Mechanical ventilation within 72 hours, No. (%)",
    vaso = "Vasoactive agent use within 72 hours, No. (%)", crrt = "CRRT within 72 hours, No. (%)",
    culture_gn = "Gram-negative pathogen, No. (%)", culture_gp = "Gram-positive pathogen, No. (%)",
    culture_fungal = "Fungal pathogen, No. (%)", culture_other = "Other pathogen, No. (%)",
    culture_negative = "Negative culture, No. (%)",
    site_abd = "Abdominal infection, No. (%)", site_pna = "Pulmonary infection, No. (%)",
    site_ssti = "Skin and soft tissue infection, No. (%)", site_blood = "Bloodstream infection, No. (%)",
    site_urine = "Urinary tract infection, No. (%)", site_cns = "Central nervous system infection, No. (%)",
    site_other = "Other infection site, No. (%)", multi_site = "Multiple infection sites, No. (%)",
    ivig_flag = "IVIG administration, No. (%)", hosp_death = "In-hospital mortality, No. (%)",
    icu_death = "ICU mortality, No. (%)", death_30d = "30-day all-cause mortality, No. (%)",
    death_180d = "180-day all-cause mortality, No. (%)"
  )
  
  SECTIONS <- list(
    "Demographics" = c("age", "sex", "height", "weight", "bmi"),
    "Comorbidities" = c("charlson", "htn", "chf", "cpd", "dm", "ckd", "liver_dz", "met_cancer", "immune_dys"),
    "Disease severity and organ support" = c("sofa_baseline", "sofa_72h", "mv_pre", "vaso_pre", "crrt_pre", "mv", "vaso", "crrt"),
    "Vital signs" = c("hr_base", "rr_base", "temp_base", "map_base"),
    "Laboratory measurements" = c("wbc_base", "hb_base", "plt_base", "lactate_base", "creatinine_base", "glob_base"),
    "Temperature data availability" = c("n_temp_hours", "temp_day0_nhour", "temp_day1_nhour", "temp_day2_nhour", "first_temp_hour"),
    "Microbiological characteristics" = c("culture_gn", "culture_gp", "culture_fungal", "culture_other", "culture_negative"),
    "Infection sites" = c("site_abd", "site_pna", "site_ssti", "site_blood", "site_urine", "site_cns", "multi_site"),
    "IVIG treatment" = c("ivig_flag", "ivig_time_h"),
    "Clinical outcomes" = c("icu_death", "hosp_death", "death_30d", "death_180d")
  )
  
  LONGITUDINAL_LABELS <- c(
    neut = "Neutrophils, ×10⁹/L", lymph = "Lymphocytes, ×10⁹/L",
    nlr = "NLR", plt = "Platelets, ×10⁹/L", pt = "PT, seconds",
    aptt = "aPTT, seconds", fibrinogen = "Fibrinogen, mg/dL", inr = "INR"
  )
  LONGITUDINAL_DAYS <- 0:6
  LONGITUDINAL_VARS <- unlist(lapply(names(LONGITUDINAL_LABELS), function(x) paste0(x, "_d", LONGITUDINAL_DAYS)), use.names = FALSE)
  
  DIGITS <- c(
    age = 1, height = 1, weight = 1, bmi = 1, charlson = 1, sofa_baseline = 1, sofa_72h = 1,
    map_base = 0, hr_base = 0, rr_base = 0, temp_base = 1, wbc_base = 1, hb_base = 0,
    plt_base = 0, lactate_base = 1, creatinine_base = 1, glob_base = 1,
    n_temp_hours = 0, temp_day0_nhour = 0, temp_day1_nhour = 0, temp_day2_nhour = 0,
    first_temp_hour = 1, ivig_time_h = 1
  )
  
  MAIN_SECTIONS <- list(
    "Demographics" = c(age = "Age, years", sex = "Sex, male, No. (%)", bmi = "Body mass index, kg/m²"),
    "Comorbidities" = c(charlson = "Charlson Comorbidity Index", htn = "Hypertension, No. (%)",
                        dm = "Diabetes mellitus, No. (%)", chf = "Congestive heart failure, No. (%)",
                        cpd = "Chronic pulmonary disease, No. (%)", ckd = "Chronic kidney disease, No. (%)",
                        liver_dz = "Chronic liver disease, No. (%)", met_cancer = "Metastatic cancer, No. (%)"),
    "Disease severity" = c(sofa_baseline = "SOFA score", mv_pre = "Prior mechanical ventilation, No. (%)",
                           vaso_pre = "Prior vasoactive agent use, No. (%)", crrt_pre = "Prior CRRT, No. (%)"),
    "Vital signs" = c(hr_base = "Heart rate, beats/min", rr_base = "Respiratory rate, breaths/min",
                      temp_base = "Temperature, °C", map_base = "Mean arterial pressure, mmHg"),
    "Laboratory measurements" = c(wbc_base = "White blood cell count, ×10⁹/L",
                                  hb_base = "Hemoglobin, g/L", plt_base = "Platelet count, ×10⁹/L",
                                  lactate_base = "Lactate, mmol/L", creatinine_base = "Creatinine, mg/dL"),
    "Culture results" = c(culture_gn = "Gram-negative, No. (%)", culture_gp = "Gram-positive, No. (%)",
                          culture_fungal = "Fungal, No. (%)", culture_other = "Other, No. (%)",
                          culture_negative = "Negative, No. (%)"),
    "Infection sites" = c(site_abd = "Abdominal infection, No. (%)",
                          site_pna = "Pulmonary infection, No. (%)", site_ssti = "Skin and soft tissue infection, No. (%)",
                          site_blood = "Bloodstream infection, No. (%)", site_urine = "Urinary tract infection, No. (%)",
                          site_cns = "Central nervous system infection, No. (%)",
                          multi_site = "Multiple infection sites, No. (%)"),
    "Clinical outcomes" = c(icu_death = "ICU mortality, No. (%)",
                            hosp_death = "In-hospital mortality, No. (%)", death_30d = "30-day all-cause mortality, No. (%)")
  )
  
  missing_like <- function(x) {
    z <- toupper(trimws(as.character(x)))
    is.na(z) | z %in% c("", "NA", "N/A", "NULL", "NAN", "NONE", "MISSING", ".")
  }
  
  to_num <- function(x) {
    z <- trimws(as.character(x))
    z[missing_like(z)] <- NA_character_
    suppressWarnings(as.numeric(z))
  }
  
  to_bin <- function(x, variable) {
    z <- tolower(trimws(as.character(x)))
    z[missing_like(z)] <- NA_character_
    out <- rep(NA_real_, length(z))
    out[z %in% c("1", "1.0", "true", "t", "yes", "y", "positive", "male", "m")] <- 1
    out[z %in% c("0", "0.0", "false", "f", "no", "n", "negative", "female")] <- 0
    invalid <- !is.na(z) & is.na(out)
    if (any(invalid)) stop("Unexpected values in ", variable, ": ", paste(head(unique(z[invalid]), 10), collapse = ", "))
    out
  }
  
  fmt_cont <- function(x, digits = 1) {
    x <- x[is.finite(x)]
    if (!length(x)) return("—")
    q <- quantile(x, c(0.25, 0.50, 0.75), type = 2, names = FALSE, na.rm = TRUE)
    paste0(formatC(q[2], format = "f", digits = digits, big.mark = ""), " [",
           formatC(q[1], format = "f", digits = digits, big.mark = ""), "–",
           formatC(q[3], format = "f", digits = digits, big.mark = ""), "]")
  }
  
  fmt_bin <- function(x) {
    x <- x[!is.na(x) & x %in% c(0, 1)]
    if (!length(x)) return("—")
    n <- sum(x == 1)
    paste0(formatC(n, format = "d", big.mark = ""), " (", sprintf("%.1f", 100 * n / length(x)), "%)")
  }
  
  fmt_p <- function(p) {
    if (!length(p) || is.na(p) || !is.finite(p)) return("")
    if (p < 0.001) return("<0.001")
    sprintf("%.3f", p)
  }
  
  test_cont <- function(x, g) {
    ok <- is.finite(x) & !is.na(g)
    x <- x[ok]
    g <- droplevels(factor(g[ok]))
    if (length(unique(g)) < 2 || length(unique(x)) < 2) return(NA_real_)
    tryCatch(kruskal.test(x ~ g)$p.value, error = function(e) NA_real_)
  }
  
  test_bin <- function(x, g) {
    ok <- !is.na(x) & !is.na(g) & x %in% c(0, 1)
    x <- x[ok]
    g <- droplevels(factor(g[ok]))
    if (length(unique(x)) < 2 || length(unique(g)) < 2) return(NA_real_)
    tab <- table(factor(x, levels = c(0, 1)), g)
    if (any(rowSums(tab) == 0) || any(colSums(tab) == 0)) return(NA_real_)
    tryCatch({
      chi <- suppressWarnings(chisq.test(tab, correct = FALSE))
      if (any(chi$expected < 5)) fisher.test(tab, simulate.p.value = TRUE, B = 20000)$p.value else chi$p.value
    }, error = function(e) NA_real_)
  }
  
  if (!file.exists(MAIN) || !file.exists(PRIMARY_ID_FILE)) {
    stop("Place mimiciv.csv and mimiciv2.csv in the working directory.")
  }
  
  dat <- read_csv(MAIN, col_types = cols(.default = col_character()), na = character(), show_col_types = FALSE, progress = FALSE)
  primary_id_data <- read_csv(PRIMARY_ID_FILE, col_types = cols(.default = col_character()), na = character(), show_col_types = FALSE, progress = FALSE)
  names(dat) <- trimws(names(dat))
  names(primary_id_data) <- trimws(names(primary_id_data))
  
  if (!all(c("stay_id", names(CONTINUOUS_LABELS), names(BINARY_LABELS), LONGITUDINAL_VARS, TIME_COLS, TEMP_COLS) %in% names(dat)) ||
      !"stay_id" %in% names(primary_id_data)) {
    stop("Required columns are missing from mimiciv.csv or mimiciv2.csv.")
  }
  dat$stay_id <- trimws(dat$stay_id)
  primary_id_data$stay_id <- trimws(primary_id_data$stay_id)
  if (any(is.na(dat$stay_id) | dat$stay_id == "") || anyDuplicated(dat$stay_id)) {
    stop("mimiciv.csv must contain one non-missing row per stay_id.")
  }
  
  primary_ids <- unique(primary_id_data$stay_id)
  primary_ids <- primary_ids[!is.na(primary_ids) & primary_ids != ""]
  primary_data_raw <- filter(dat, stay_id %in% primary_ids)
  temporal_data_raw <- filter(dat, !stay_id %in% primary_ids)
  
  classify_window <- function(data, hours) {
    temperature_long <- data %>%
      select(stay_id, all_of(TIME_COLS), all_of(TEMP_COLS)) %>%
      mutate(across(all_of(c(TIME_COLS, TEMP_COLS)), to_num)) %>%
      pivot_longer(
        cols = all_of(c(TIME_COLS, TEMP_COLS)),
        names_to = c(".value", "idx"),
        names_pattern = "^(time|temp)([0-9]+)$"
      ) %>%
      mutate(idx = as.integer(idx)) %>%
      filter(is.finite(time), is.finite(temp), time >= 0, time < hours, temp >= 32, temp <= 44) %>%
      arrange(stay_id, time, idx) %>%
      mutate(
        z = (temp - MU) / SD,
        e_HT = (z - (-0.89548 - 0.00298 * time + 0.00010 * time^2))^2,
        e_NT = (z - (-0.00667 + 0.00050 * time - 0.00001 * time^2))^2,
        e_HFR = (z - (1.35157 - 0.06946 * time + 0.00065 * time^2))^2,
        e_HSR = (z - (1.22203 - 0.00590 * time - 0.00007 * time^2))^2
      )
    
    temperature_long %>%
      group_by(stay_id) %>%
      summarise(
        e_HT = sum(e_HT), e_NT = sum(e_NT),
        e_HFR = sum(e_HFR), e_HSR = sum(e_HSR),
        .groups = "drop"
      ) %>%
      mutate(
        best = pmin(e_HT, e_NT, e_HFR, e_HSR),
        class = case_when(
          best == e_HT ~ "HT",
          best == e_NT ~ "NT",
          best == e_HFR ~ "HFR",
          best == e_HSR ~ "HSR",
          TRUE ~ NA_character_
        )
      ) %>%
      select(stay_id, class)
  }
  
  prepare_cohort <- function(raw_data, cohort_name) {
    class24 <- classify_window(raw_data, 24) %>% rename(class24 = class)
    class72 <- classify_window(raw_data, 72) %>% rename(class72 = class)
    
    cohort <- raw_data %>%
      left_join(class24, by = "stay_id") %>%
      left_join(class72, by = "stay_id") %>%
      filter(class72 %in% GROUPS)
    
    if (!nrow(cohort)) stop("No classified patients in ", cohort_name, ".")
    if (anyNA(cohort$class72)) stop("Some patients lack a 72-h classification in ", cohort_name, ".")
    
    for (v in c(names(CONTINUOUS_LABELS), LONGITUDINAL_VARS)) cohort[[v]] <- to_num(cohort[[v]])
    for (v in names(BINARY_LABELS)) cohort[[v]] <- to_bin(cohort[[v]], v)
    
    cohort$class24 <- factor(cohort$class24, levels = GROUPS)
    cohort$class72 <- factor(cohort$class72, levels = GROUPS)
    cohort$class <- cohort$class72
    
    if (any(table(cohort$class72) == 0)) stop("A 72-h subphenotype is absent in ", cohort_name, ".")
    cohort
  }
  
  primary_data <- prepare_cohort(primary_data_raw, "Primary cohort")
  temporal_data <- prepare_cohort(temporal_data_raw, "Temporal validation cohort")
  
  build_table_data <- function(cohort_data) {
    subtype_data <- setNames(lapply(GROUPS, function(g) filter(cohort_data, class == g)), GROUPS)
    results <- list()
    
    add_section <- function(label) {
      results[[length(results) + 1]] <<- tibble(
        Variable = NA_character_, Characteristic = label,
        HSR = "", HFR = "", NT = "", HT = "", p = NA_real_, q = NA_real_,
        Row_type = "section"
      )
    }
    
    add_cont <- function(label, variable) {
      digits <- if (variable %in% names(DIGITS)) as.integer(DIGITS[[variable]]) else 1L
      results[[length(results) + 1]] <<- tibble(
        Variable = variable, Characteristic = label,
        HSR = fmt_cont(subtype_data[["HSR"]][[variable]], digits),
        HFR = fmt_cont(subtype_data[["HFR"]][[variable]], digits),
        NT = fmt_cont(subtype_data[["NT"]][[variable]], digits),
        HT = fmt_cont(subtype_data[["HT"]][[variable]], digits),
        p = as.numeric(test_cont(cohort_data[[variable]], cohort_data$class)),
        q = NA_real_, Row_type = "data"
      )
    }
    
    add_bin <- function(label, variable) {
      results[[length(results) + 1]] <<- tibble(
        Variable = variable, Characteristic = label,
        HSR = fmt_bin(subtype_data[["HSR"]][[variable]]),
        HFR = fmt_bin(subtype_data[["HFR"]][[variable]]),
        NT = fmt_bin(subtype_data[["NT"]][[variable]]),
        HT = fmt_bin(subtype_data[["HT"]][[variable]]),
        p = as.numeric(test_bin(cohort_data[[variable]], cohort_data$class)),
        q = NA_real_, Row_type = "data"
      )
    }
    
    for (section_name in names(SECTIONS)) {
      vars <- intersect(SECTIONS[[section_name]], c(names(CONTINUOUS_LABELS), names(BINARY_LABELS)))
      add_section(section_name)
      for (v in vars) {
        if (v %in% names(CONTINUOUS_LABELS)) add_cont(unname(CONTINUOUS_LABELS[[v]]), v)
        else add_bin(unname(BINARY_LABELS[[v]]), v)
      }
    }
    
    table_data <- bind_rows(results)
    test_rows <- which(table_data$Row_type == "data" & is.finite(table_data$p))
    if (length(test_rows)) table_data$q[test_rows] <- p.adjust(table_data$p[test_rows], method = "BH")
    table_data$p_display <- vapply(seq_len(nrow(table_data)), function(i) {
      if (table_data$Row_type[i] == "data" && is.na(table_data$p[i])) "—" else fmt_p(table_data$p[i])
    }, character(1))
    table_data$q_display <- vapply(seq_len(nrow(table_data)), function(i) {
      if (table_data$Row_type[i] == "data" && is.na(table_data$q[i])) "—" else fmt_p(table_data$q[i])
    }, character(1))
    
    group_n <- vapply(GROUPS, function(g) as.integer(sum(cohort_data$class == g)), integer(1))
    list(data = table_data, group_n = group_n)
  }
  
  build_main_table_data <- function(full_table_data, cohort_data) {
    rows <- list()
    for (section_name in names(MAIN_SECTIONS)) {
      rows[[length(rows) + 1]] <- tibble(
        Variable = NA_character_, Characteristic = section_name,
        HSR = "", HFR = "", NT = "", HT = "", p = NA_real_, q = NA_real_,
        Row_type = "section", p_display = "", q_display = ""
      )
      for (v in names(MAIN_SECTIONS[[section_name]])) {
        if (section_name == "Culture results" && !any(!is.na(cohort_data[[v]]))) next
        row <- full_table_data[match(v, full_table_data$Variable), , drop = FALSE]
        row$Characteristic <- unname(MAIN_SECTIONS[[section_name]][[v]])
        rows[[length(rows) + 1]] <- row
      }
    }
    bind_rows(rows)
  }
  
  make_characteristics_flextable <- function(table_data, group_n, main_table = FALSE) {
    output <- table_data %>% select(Characteristic, HSR, HFR, NT, HT, p = p_display, q = q_display)
    ft <- flextable(output)
    ft <- set_header_labels(
      ft,
      Characteristic = "Characteristic",
      HSR = paste0(GROUP_LABELS[["HSR"]], "\n(n = ", formatC(group_n[["HSR"]], format = "d", big.mark = ""), ")"),
      HFR = paste0(GROUP_LABELS[["HFR"]], "\n(n = ", formatC(group_n[["HFR"]], format = "d", big.mark = ""), ")"),
      NT = paste0(GROUP_LABELS[["NT"]], "\n(n = ", formatC(group_n[["NT"]], format = "d", big.mark = ""), ")"),
      HT = paste0(GROUP_LABELS[["HT"]], "\n(n = ", formatC(group_n[["HT"]], format = "d", big.mark = ""), ")"),
      p = "p", q = "q"
    )
    ft <- compose(ft, j = "p", part = "header", value = as_paragraph(as_i("p")))
    ft <- compose(ft, j = "q", part = "header", value = as_paragraph(as_i("q")))
    ft <- font(ft, fontname = "Arial", part = "all")
    ft <- fontsize(ft, size = if (main_table) 9 else 8.5, part = "all")
    ft <- fontsize(ft, size = if (main_table) 9.5 else 9, part = "header")
    ft <- bold(ft, bold = TRUE, part = "header")
    ft <- bold(ft, bold = FALSE, part = "body")
    
    section_rows <- which(table_data$Row_type == "section")
    for (i in section_rows) {
      ft <- merge_at(ft, i = i, j = 1:7, part = "body")
      ft <- bold(ft, i = i, j = 1, bold = TRUE, part = "body")
    }
    ft <- align(ft, j = 1, align = "left", part = "all")
    ft <- align(ft, j = 2:7, align = "center", part = "all")
    ft <- valign(ft, valign = "center", part = "all")
    pad <- if (main_table) 3 else 2.5
    ft <- padding(ft, padding.top = pad, padding.bottom = pad, padding.left = 3, padding.right = 3, part = "all")
    data_rows <- which(table_data$Row_type == "data")
    if (length(data_rows)) ft <- padding(ft, i = data_rows, j = 1, padding.left = 7, part = "body")
    ft <- width(ft, j = 1, width = if (main_table) 2.75 else 3.35)
    ft <- width(ft, j = 2:5, width = if (main_table) 1.55 else 1.48)
    ft <- width(ft, j = 6:7, width = 0.55)
    ft <- border_remove(ft)
    line <- fp_border(color = "#000000", width = 0.8)
    ft <- hline_top(ft, border = line, part = "header")
    ft <- hline_bottom(ft, border = line, part = "header")
    ft <- hline_bottom(ft, border = line, part = "body")
    set_table_properties(ft, layout = "fixed", width = 1, align = "center",
                         opts_word = list(split = FALSE, repeat_headers = TRUE))
  }
  
  write_characteristics_doc <- function(table_data, group_n, table_title, output_file, notes, main_table = FALSE) {
    ft <- make_characteristics_flextable(table_data, group_n, main_table)
    doc <- read_docx()
    doc <- body_set_default_section(
      doc,
      value = prop_section(
        page_size = page_size(width = 11.69, height = 8.27, orient = "landscape"),
        page_margins = page_mar(top = 0.45, bottom = 0.45, left = 0.55, right = 0.55, header = 0.2, footer = 0.2)
      )
    )
    doc <- body_add_fpar(doc, fpar(
      ftext(table_title, fp_text(font.family = "Arial", font.size = 10.5, bold = TRUE)),
      fp_p = fp_par(text.align = "left", padding.bottom = 4)
    ))
    doc <- body_add_par(doc, "", style = "Normal")
    doc <- body_add_flextable(doc, value = ft)
    note_size <- if (main_table) 8 else 7.5
    for (note in notes) {
      doc <- body_add_fpar(doc, fpar(
        ftext(note, fp_text(font.family = "Arial", font.size = note_size)),
        fp_p = fp_par(text.align = "left")
      ))
    }
    print(doc, target = output_file)
  }
  
  fmt_lab_n <- function(x) {
    x <- x[is.finite(x)]
    if (!length(x)) return("—")
    q <- quantile(x, c(0.25, 0.50, 0.75), type = 2, names = FALSE, na.rm = TRUE)
    paste0(formatC(q[2], format = "f", digits = 1, big.mark = ""), " [", formatC(q[1], format = "f", digits = 1, big.mark = ""), "–",
           formatC(q[3], format = "f", digits = 1, big.mark = ""), "] (n = ", formatC(length(x), format = "d", big.mark = ""), ")")
  }
  
  fmt_lab_mean <- function(cohort_data, lab, group, class_var) {
    daily_means <- vapply(LONGITUDINAL_DAYS, function(day) {
      variable <- paste0(lab, "_d", day)
      in_group <- !is.na(cohort_data[[class_var]]) & cohort_data[[class_var]] == group
      x <- cohort_data[[variable]][in_group]
      x <- x[is.finite(x)]
      if (!length(x)) NA_real_ else mean(x)
    }, numeric(1))
    daily_means <- daily_means[is.finite(daily_means)]
    if (!length(daily_means)) return("—")
    formatC(mean(daily_means), format = "f", digits = 1, big.mark = "")
  }
  
  build_longitudinal_data <- function(cohort_data) {
    rows <- list()
    
    for (lab in names(LONGITUDINAL_LABELS)) {
      for (window in c("24-h classification", "72-h classification")) {
        class_var <- if (window == "24-h classification") "class24" else "class72"
        
        for (day in LONGITUDINAL_DAYS) {
          variable <- paste0(lab, "_d", day)
          rows[[length(rows) + 1]] <- tibble(
            Laboratory = unname(LONGITUDINAL_LABELS[[lab]]),
            Classification = window,
            Day = paste0("D", day),
            HSR = fmt_lab_n(cohort_data[[variable]][!is.na(cohort_data[[class_var]]) & cohort_data[[class_var]] == "HSR"]),
            HFR = fmt_lab_n(cohort_data[[variable]][!is.na(cohort_data[[class_var]]) & cohort_data[[class_var]] == "HFR"]),
            NT = fmt_lab_n(cohort_data[[variable]][!is.na(cohort_data[[class_var]]) & cohort_data[[class_var]] == "NT"]),
            HT = fmt_lab_n(cohort_data[[variable]][!is.na(cohort_data[[class_var]]) & cohort_data[[class_var]] == "HT"]),
            Lab_id = lab, Window_id = window, Row_type = "data"
          )
        }
        
        rows[[length(rows) + 1]] <- tibble(
          Laboratory = unname(LONGITUDINAL_LABELS[[lab]]),
          Classification = window,
          Day = "Mean",
          HSR = fmt_lab_mean(cohort_data, lab, "HSR", class_var),
          HFR = fmt_lab_mean(cohort_data, lab, "HFR", class_var),
          NT = fmt_lab_mean(cohort_data, lab, "NT", class_var),
          HT = fmt_lab_mean(cohort_data, lab, "HT", class_var),
          Lab_id = lab, Window_id = window, Row_type = "mean"
        )
      }
    }
    
    bind_rows(rows)
  }
  
  write_longitudinal_doc <- function(cohort_data, table_title, output_file) {
    tab <- build_longitudinal_data(cohort_data)
    ft <- flextable(select(tab, Laboratory, Classification, Day, HSR, HFR, NT, HT))
    ft <- set_header_labels(
      ft,
      Laboratory = "Laboratory variable",
      Classification = "Classification",
      Day = "Day",
      HSR = GROUP_LABELS[["HSR"]],
      HFR = GROUP_LABELS[["HFR"]],
      NT = GROUP_LABELS[["NT"]],
      HT = GROUP_LABELS[["HT"]]
    )
    ft <- font(ft, fontname = "Arial", part = "all")
    ft <- fontsize(ft, size = 8, part = "all")
    ft <- fontsize(ft, size = 8.5, part = "header")
    ft <- bold(ft, bold = TRUE, part = "header")
    ft <- bold(ft, bold = FALSE, part = "body")
    
    lab_groups <- split(seq_len(nrow(tab)), factor(tab$Lab_id, levels = unique(tab$Lab_id)))
    window_groups <- split(seq_len(nrow(tab)), interaction(
      factor(tab$Lab_id, levels = unique(tab$Lab_id)),
      factor(tab$Window_id, levels = c("24-h classification", "72-h classification")),
      drop = TRUE
    ))
    for (idx in lab_groups) {
      if (length(idx) > 1) ft <- merge_at(ft, i = idx, j = 1, part = "body")
    }
    for (idx in window_groups) {
      if (length(idx) > 1) ft <- merge_at(ft, i = idx, j = 2, part = "body")
    }
    
    mean_rows <- which(tab$Row_type == "mean")
    ft <- bold(ft, i = mean_rows, j = 3:7, bold = TRUE, part = "body")
    ft <- align(ft, j = 1:2, align = "left", part = "all")
    ft <- align(ft, j = 3, align = "center", part = "all")
    ft <- align(ft, j = 4:7, align = "center", part = "all")
    ft <- valign(ft, valign = "center", part = "all")
    ft <- padding(ft, padding.top = 2, padding.bottom = 2, padding.left = 3, padding.right = 3, part = "all")
    ft <- width(ft, j = 1, width = 1.65)
    ft <- width(ft, j = 2, width = 1.35)
    ft <- width(ft, j = 3, width = 0.5)
    ft <- width(ft, j = 4:7, width = 1.8)
    ft <- border_remove(ft)
    line <- fp_border(color = "#000000", width = 0.8)
    lab_starts <- vapply(lab_groups, min, integer(1))
    ft <- hline_top(ft, border = line, part = "body")
    lab_separator_rows <- lab_starts[lab_starts > 1L] - 1L
    if (length(lab_separator_rows)) {
      ft <- hline(ft, i = lab_separator_rows, border = line, part = "body")
    }
    ft <- hline_top(ft, border = line, part = "header")
    ft <- hline_bottom(ft, border = line, part = "header")
    ft <- hline_bottom(ft, border = line, part = "body")
    ft <- set_table_properties(ft, layout = "fixed", width = 1, align = "center",
                               opts_word = list(split = FALSE, repeat_headers = TRUE))
    
    doc <- read_docx()
    doc <- body_set_default_section(
      doc,
      value = prop_section(
        page_size = page_size(width = 11.69, height = 8.27, orient = "landscape"),
        page_margins = page_mar(top = 0.45, bottom = 0.45, left = 0.45, right = 0.45)
      )
    )
    doc <- body_add_fpar(doc, fpar(
      ftext(table_title, fp_text(font.family = "Arial", font.size = 11, bold = TRUE)),
      fp_p = fp_par(text.align = "left", padding.bottom = 4)
    ))
    doc <- body_add_par(doc, "", style = "Normal")
    doc <- body_add_flextable(doc, value = ft)
    note_style <- fp_text(font.family = "Arial", font.size = 7.5)
    doc <- body_add_fpar(doc, fpar(
      ftext("Patients were classified separately using temperature measurements from the first 24 hours (24-h classification) or 72 hours (72-h classification) after suspected infection. Results are presented separately for each classification window and subphenotype.", note_style),
      fp_p = fp_par(text.align = "left")
    ))
    doc <- body_add_fpar(doc, fpar(
      ftext("Values for D0–D6 are medians [interquartile ranges]; ", note_style),
      ftext("n", fp_text(font.family = "Arial", font.size = 7.5, italic = TRUE)),
      ftext(" indicates the number of patients with an available measurement for that day. Mean is the unweighted average of the available day-specific means from D0 to D6; days without data are excluded.", note_style),
      fp_p = fp_par(text.align = "left")
    ))
    doc <- body_add_fpar(doc, fpar(
      ftext("D0–D6, successive 24-hour periods after suspected infection; HSR, Hyperthermic slow resolvers; HFR, Hyperthermic fast resolvers; NT, Normothermic; HT, Hypothermic; NLR, neutrophil-to-lymphocyte ratio; PT, prothrombin time; aPTT, activated partial thromboplastin time; INR, international normalized ratio.", note_style),
      fp_p = fp_par(text.align = "left")
    ))
    print(doc, target = output_file)
  }
  
  main_notes <- c(
    "Data are presented as medians (interquartile range) or absolute numbers (%).",
    "Continuous variables were compared using the Kruskal–Wallis test; categorical variables were compared using the chi-square test or Fisher exact test, as appropriate. False discovery rate correction for multiple testing was applied.",
    "SOFA: the maximum SOFA score within 0–24 hours after suspected infection. Vital signs and laboratory measurements: the closest valid observations within 24 hours before or after suspected infection. Culture results: all identified organisms from hospital admission to 24 hours after suspected infection.",
    "HSR, Hyperthermic slow resolvers; HFR, Hyperthermic fast resolvers; NT, Normothermic; HT, Hypothermic; SOFA, Sequential Organ Failure Assessment; CRRT, continuous renal replacement therapy; ICU, intensive care unit."
  )
  
  supplementary_notes <- c(
    "Data are presented as medians (interquartile range) or absolute numbers (%).",
    "Continuous variables were compared using the Kruskal–Wallis test; categorical variables were compared using the chi-square test or Fisher exact test, as appropriate. False discovery rate correction for multiple testing was applied.",
    "SOFA: the maximum SOFA score within 0–24 hours after suspected infection. 72-hour SOFA: the maximum value within 72 hours after suspected infection. Vital signs and laboratory measurements: the closest valid observations within 24 hours before or after suspected infection. Culture results: all identified organisms from hospital admission to 24 hours after suspected infection. Time to first IVIG administration was calculated from suspected infection.",
    "D0, 0–24 hours; D1, 24–48 hours; D2, 48–72 hours after suspected infection. HSR, Hyperthermic slow resolvers; HFR, Hyperthermic fast resolvers; NT, Normothermic; HT, Hypothermic; SOFA, Sequential Organ Failure Assessment; CRRT, continuous renal replacement therapy; IVIG, intravenous immunoglobulin; ICU, intensive care unit."
  )
  
  primary_built <- build_table_data(primary_data)
  temporal_built <- build_table_data(temporal_data)
  main_table_data <- build_main_table_data(primary_built$data, primary_data)
  
  write_characteristics_doc(main_table_data, primary_built$group_n, TABLE_TITLE, OUT_DOCX, main_notes, main_table = TRUE)
  write_characteristics_doc(primary_built$data, primary_built$group_n, TITLE_PRIMARY, OUT_PRIMARY, supplementary_notes)
  write_characteristics_doc(temporal_built$data, temporal_built$group_n, TITLE_TEMPORAL, OUT_TEMPORAL, supplementary_notes)
  write_longitudinal_doc(primary_data, TITLE_PRIMARY_LONG, OUT_PRIMARY_LONG)
  write_longitudinal_doc(temporal_data, TITLE_TEMPORAL_LONG, OUT_TEMPORAL_LONG)
})


# Diagnose the fitted multivariable models without refitting or re-imputing.
schoenfeld_diagnostics <- function(fits, cohort, window) {
  tests <- lapply(seq_along(fits), function(m) {
    tryCatch({
      tab <- survival::cox.zph(fits[[m]], transform = "km", terms = TRUE,
                               singledf = FALSE, global = TRUE)$table
      if (!all(c("subtype", "GLOBAL") %in% rownames(tab)) ||
          !all(is.finite(tab[c("subtype", "GLOBAL"), "p"]))) {
        stop("Missing or invalid subphenotype or global test.")
      }
      tab
    }, error = function(e) {
      paste0("Imputation ", m, " failed: ", conditionMessage(e))
    })
  })
  ok <- vapply(tests, is.matrix, logical(1))
  failures <- unlist(tests[!ok], use.names = FALSE)
  heading <- paste(cohort, window, sep = " | ")
  if (length(failures)) warning(heading, ": ", paste(failures, collapse = "; "))
  terms <- unique(c("subtype", "GLOBAL", unlist(lapply(tests[ok], rownames))))
  labels <- c(subtype = "Overall subphenotype term", GLOBAL = "Global model test")
  summaries <- vapply(terms, function(term) {
    p <- vapply(tests[ok], function(tab) {
      if (term %in% rownames(tab)) tab[term, "p"] else NA_real_
    }, numeric(1))
    p <- p[is.finite(p)]
    label <- if (term %in% names(labels)) labels[[term]] else term
    if (!length(p)) return(paste0(label, ": no valid tests."))
    sprintf("%s: p < 0.05 in %d of %d valid tests (%d planned); median p = %.5g (range %.5g to %.5g).",
            label, sum(p < 0.05), length(p), length(fits), median(p), min(p), max(p))
  }, character(1))
  details <- vapply(which(ok), function(m) {
    tab <- tests[[m]]
    describe <- function(term) {
      sprintf("chi-square = %.6g (df = %g), p = %.8g", tab[term, "chisq"],
              tab[term, "df"], tab[term, "p"])
    }
    sprintf("Imputation %d: overall subphenotype term %s; global model test %s.",
            m, describe("subtype"), describe("GLOBAL"))
  }, character(1))
  list(summary = c(heading, summaries[1:2], failures),
       details = c(heading, details, "Other model terms:", summaries[-(1:2)]))
}

write_schoenfeld_report <- function(results, horizon) {
  path <- paste0("Schoenfeld_residual_tests_", horizon, "d.txt")
  summary_lines <- c(
    paste0("Multivariable left-truncated Cox models for ", horizon, "-day all-cause mortality"),
    "Scaled Schoenfeld residual tests with the Kaplan-Meier time transformation.",
    "The subphenotype test is joint across contrasts with NT. Counts and p values are descriptive across imputations, not pooled tests.",
    unlist(lapply(results, function(x) c("", x$ph$summary)), use.names = FALSE)
  )
  writeLines(c(summary_lines, "", "Individual tests and other model terms",
               unlist(lapply(results, function(x) c("", x$ph$details)), use.names = FALSE)), path)
  cat("\n", paste(summary_lines, collapse = "\n"), "\nSaved: ", path, "\n", sep = "")
}


run_module("Figure 2 and Table S5", {
  MAIN_FILE <- "mimiciv.csv"
  DEV_FILE  <- "mimiciv2.csv"
  
  FIG_FILE <- paste0(
    "Fig. 2 Associations of 24-h and 72-h temperature-trajectory sepsis subphenotypes ",
    "with 30-day all-cause mortality.pdf"
  )
  TABLE5_FILE <- paste0(
    "Table S5. Associations of 24-h and 72-h temperature-trajectory sepsis ",
    "subphenotypes with 30-day all-cause mortality in the primary and temporal validation cohorts.docx"
  )
  TABLE5_TITLE <- paste0(
    "Table S5. Associations of 24-h and 72-h temperature-trajectory sepsis ",
    "subphenotypes with 30-day all-cause mortality in the primary and temporal validation cohorts"
  )
  
  MIMIC_MEAN <- 37.00390749
  MIMIC_SD   <- 0.59453999
  SUBTYPES   <- c("HSR", "HFR", "NT", "HT")
  FACTOR_LEVELS <- c("NT", "HSR", "HFR", "HT")
  PLOT_LEVELS <- c("HT", "NT", "HFR", "HSR")
  
  MI_M     <- 20L
  MI_MAXIT <- 20L
  SEED     <- 20260101L
  
  FIG_WIDTH  <- 6.85
  FIG_HEIGHT <- 5.60
  FONT       <- "Helvetica"
  TITLE_FONT <- "Helvetica"
  
  COL_CRUDE <- "#6B7785"
  COL_ADJ   <- "#B13A3A"
  
  missing_like <- function(x) {
    z <- trimws(as.character(x))
    is.na(z) | toupper(z) %in% c(
      "", "NA", "N/A", "NULL", "NAN", "NONE", "MISSING", "."
    )
  }
  
  to_num <- function(x) {
    z <- trimws(as.character(x))
    z[missing_like(z)] <- NA_character_
    suppressWarnings(as.numeric(z))
  }
  
  to_bin <- function(x) {
    z <- tolower(trimws(as.character(x)))
    z[missing_like(z)] <- NA_character_
    out <- rep(NA_real_, length(z))
    out[z %in% c("1", "1.0", "true", "t", "yes", "y", "male", "m",
                 "positive")] <- 1
    out[z %in% c("0", "0.0", "false", "f", "no", "n", "female",
                 "negative")] <- 0
    bad <- !missing_like(z) & is.na(out)
    if (any(bad)) {
      stop("Unrecognized binary values: ",
           paste(unique(z[bad]), collapse = ", "))
    }
    out
  }
  
  parse_datetime <- function(x) {
    z <- trimws(as.character(x))
    z[missing_like(z)] <- NA_character_
    result <- as.POSIXct(
      rep(NA_real_, length(z)),
      origin = "1970-01-01",
      tz = "UTC"
    )
    for (fmt in c("%Y-%m-%d %H:%M:%S", "%Y-%m-%d %H:%M", "%Y-%m-%d")) {
      ii <- which(is.na(result) & !is.na(z))
      if (!length(ii)) break
      result[ii] <- as.POSIXct(z[ii], format = fmt, tz = "UTC")
    }
    result
  }
  
  fmt_ci <- function(hr, low, high, reference = FALSE) {
    if (reference) return("1.00 (reference)")
    if (!all(is.finite(c(hr, low, high)))) return("Not estimable")
    sprintf("%.2f (%.2f–%.2f)", hr, low, high)
  }
  
  safe_median <- function(x) {
    if (!length(x) || all(is.na(x))) return(NA_real_)
    median(x, na.rm = TRUE)
  }
  
  safe_quantile <- function(x, probability) {
    if (!length(x) || all(is.na(x))) return(NA_real_)
    as.numeric(quantile(x, probs = probability, na.rm = TRUE, names = FALSE))
  }
  
  if (!file.exists(MAIN_FILE)) stop("Cannot find ", MAIN_FILE)
  if (!file.exists(DEV_FILE)) stop("Cannot find ", DEV_FILE)
  
  raw <- readr::read_csv(
    MAIN_FILE,
    col_types = readr::cols(.default = readr::col_character()),
    na = character(),
    show_col_types = FALSE,
    progress = FALSE
  )
  dev <- readr::read_csv(
    DEV_FILE,
    col_types = readr::cols(.default = readr::col_character()),
    na = character(),
    show_col_types = FALSE,
    progress = FALSE
  )
  names(raw) <- trimws(names(raw))
  names(dev) <- trimws(names(dev))
  
  covariates <- c(
    "sex", "age", "bmi", "charlson", "sofa_baseline",
    "wbc_base", "hb_base", "plt_base", "lactate_base", "creatinine_base",
    "culture_gn", "culture_gp", "culture_fungal", "culture_other",
    "culture_negative",
    "site_abd", "site_pna", "site_ssti", "site_blood",
    "site_urine", "site_cns"
  )
  binary_covariates <- c(
    "sex",
    "culture_gn", "culture_gp", "culture_fungal", "culture_other",
    "culture_negative",
    "site_abd", "site_pna", "site_ssti", "site_blood",
    "site_urine", "site_cns"
  )
  continuous_covariates <- setdiff(covariates, binary_covariates)
  
  required <- c(
    "stay_id", "si_time", "death_time", "death_30d",
    covariates
  )
  missing_required <- setdiff(required, names(raw))
  if (length(missing_required)) {
    stop("Missing fields in main CSV: ",
         paste(missing_required, collapse = ", "))
  }
  if (!"stay_id" %in% names(dev)) stop("mimiciv2.csv has no stay_id field")
  
  raw$stay_id <- trimws(as.character(raw$stay_id))
  if (any(missing_like(raw$stay_id)) || anyDuplicated(raw$stay_id)) {
    stop("Missing or duplicated stay_id in the main CSV")
  }
  
  dev_ids <- unique(trimws(as.character(dev$stay_id)))
  dev_ids <- dev_ids[!missing_like(dev_ids)]
  raw$cohort <- ifelse(
    raw$stay_id %in% dev_ids,
    "Primary cohort",
    "Temporal validation cohort"
  )
  
  cat("\nCohort distribution in the supplied input file:\n")
  print(table(raw$cohort))
  
  time_ids <- as.integer(sub(
    "^time", "", grep("^time[0-9]+$", names(raw), value = TRUE)
  ))
  temp_ids <- as.integer(sub(
    "^temp", "", grep("^temp[0-9]+$", names(raw), value = TRUE)
  ))
  ids <- sort(intersect(time_ids, temp_ids))
  if (!length(ids)) stop("Cannot find paired timeN/tempN columns")
  
  time_cols <- paste0("time", ids)
  temp_cols <- paste0("temp", ids)
  
  cat("\nPaired temperature columns:", length(ids), "\n")
  
  tlong <- raw %>%
    select(stay_id, all_of(time_cols), all_of(temp_cols)) %>%
    mutate(across(all_of(c(time_cols, temp_cols)), to_num)) %>%
    pivot_longer(
      cols = all_of(c(time_cols, temp_cols)),
      names_to = c(".value", "idx"),
      names_pattern = "^(time|temp)([0-9]+)$"
    ) %>%
    mutate(idx = as.integer(idx)) %>%
    filter(
      is.finite(time),
      is.finite(temp),
      time >= 0,
      time < 72,
      temp >= 32,
      temp <= 44
    ) %>%
    arrange(stay_id, time, idx) %>%
    mutate(
      z = (temp - MIMIC_MEAN) / MIMIC_SD,
      e_HT = (z - (-0.89548 - 0.00298 * time + 0.00010 * time^2))^2,
      e_NT = (z - (-0.00667 + 0.00050 * time - 0.00001 * time^2))^2,
      e_HFR = (z - (1.35157 - 0.06946 * time + 0.00065 * time^2))^2,
      e_HSR = (z - (1.22203 - 0.00590 * time - 0.00007 * time^2))^2
    )
  
  observation_counts <- tlong %>%
    group_by(stay_id) %>%
    summarise(
      n_0_24 = sum(time >= 0 & time < 24),
      n_24_72 = sum(time >= 24 & time < 72),
      last_temp_time_24h = if (any(time >= 0 & time < 24)) {
        max(time[time >= 0 & time < 24], na.rm = TRUE)
      } else {
        NA_real_
      },
      last_temp_time_72h = max(time, na.rm = TRUE),
      .groups = "drop"
    )
  
  classify_at <- function(hours) {
    if (!nrow(tlong)) {
      return(tibble(stay_id = character(), phenotype = character()))
    }
    
    tlong %>%
      filter(time < hours) %>%
      group_by(stay_id) %>%
      summarise(
        e_HT = sum(e_HT),
        e_NT = sum(e_NT),
        e_HFR = sum(e_HFR),
        e_HSR = sum(e_HSR),
        .groups = "drop"
      ) %>%
      mutate(
        best = pmin(e_HT, e_NT, e_HFR, e_HSR),
        phenotype = case_when(
          best == e_HT  ~ "HT",
          best == e_NT  ~ "NT",
          best == e_HFR ~ "HFR",
          best == e_HSR ~ "HSR",
          TRUE ~ NA_character_
        )
      ) %>%
      select(stay_id, phenotype)
  }
  
  cls24 <- classify_at(24) %>% rename(class24 = phenotype)
  cls72 <- classify_at(72) %>% rename(class72 = phenotype)
  
  dat <- raw %>%
    left_join(observation_counts, by = "stay_id") %>%
    left_join(cls24, by = "stay_id") %>%
    left_join(cls72, by = "stay_id")
  
  stopifnot(nrow(dat) == nrow(raw), !anyDuplicated(dat$stay_id))
  
  dat$n_0_24[is.na(dat$n_0_24)] <- 0L
  dat$n_24_72[is.na(dat$n_24_72)] <- 0L
  
  cat("\nTemperature observation eligibility in the supplied input:\n")
  print(dat %>%
          summarise(
            total = n(),
            with_3_or_more_0_24 = sum(n_0_24 >= 3),
            with_3_or_more_24_72 = sum(n_24_72 >= 3),
            eligible_24h_measurements = sum(n_0_24 >= 3),
            eligible_72h_measurements = sum(n_0_24 >= 3 & n_24_72 >= 3)
          )
  )
  
  if (sum(dat$n_0_24 >= 3 & dat$n_24_72 < 3, na.rm = TRUE) == 0L) {
    warning(
      "No records in the supplied input have >=3 observations in 0-24h ",
      "but <3 in 24-72h. If mimiciv.csv was pre-filtered using both ",
      "temperature windows, the 24h analysis cannot recover patients ",
      "excluded before this file was created. Use the pre-24-72h-filter ",
      "dataset to obtain the intended broader 24h risk set."
    )
  }
  
  si_dt <- parse_datetime(dat$si_time)
  death_dt <- parse_datetime(dat$death_time)
  death_indicator <- to_bin(dat$death_30d)
  death_days <- as.numeric(difftime(death_dt, si_dt, units = "days"))
  
  inconsistent <- which(
    death_indicator == 1 &
      (is.na(death_days) | death_days <= 0 | death_days > 30)
  )
  if (length(inconsistent)) {
    cat("\nExamples of inconsistent 30-day all-cause mortality data:\n")
    print(head(data.frame(
      stay_id = dat$stay_id[inconsistent],
      si_time = dat$si_time[inconsistent],
      death_time = dat$death_time[inconsistent],
      death_30d = dat$death_30d[inconsistent]
    ), 12))
    stop(
      "death_30d conflicts with death_time or si_time in ",
      length(inconsistent), " stays. Review the source data."
    )
  }
  
  dat$event <- death_indicator
  dat$exit_days <- ifelse(death_indicator == 1, death_days, 30)
  dat$entry24_days <- dat$last_temp_time_24h / 24
  dat$entry72_days <- dat$last_temp_time_72h / 24
  
  valid_survival <- !is.na(si_dt) &
    !is.na(dat$event) &
    is.finite(dat$exit_days) &
    dat$exit_days > 0
  
  if (any(!valid_survival)) {
    warning(
      sum(!valid_survival),
      " records lack an interpretable 30-day survival endpoint ",
      "and cannot enter either Cox analysis."
    )
  }
  dat <- dat[valid_survival, , drop = FALSE]
  
  for (nm in continuous_covariates) dat[[nm]] <- to_num(dat[[nm]])
  for (nm in binary_covariates) dat[[nm]] <- to_bin(dat[[nm]])
  
  make_analysis_dataset <- function(d, window) {
    if (window == "24h") {
      dd <- d %>%
        filter(
          n_0_24 >= 3,
          !is.na(class24),
          is.finite(entry24_days),
          exit_days > entry24_days
        ) %>%
        mutate(
          entry_days = entry24_days,
          subtype = factor(class24, levels = FACTOR_LEVELS)
        )
    } else if (window == "72h") {
      dd <- d %>%
        filter(
          n_0_24 >= 3,
          n_24_72 >= 3,
          !is.na(class72),
          is.finite(entry72_days),
          exit_days > entry72_days
        ) %>%
        mutate(
          entry_days = entry72_days,
          subtype = factor(class72, levels = FACTOR_LEVELS)
        )
    } else {
      stop("Unknown analysis window: ", window)
    }
    
    dd %>%
      filter(
        is.finite(entry_days),
        is.finite(exit_days),
        entry_days < exit_days,
        !is.na(event)
      )
  }
  
  fit_cox_safely <- function(form, data) {
    tryCatch(
      suppressWarnings(survival::coxph(
        form,
        data = data,
        ties = "efron",
        singular.ok = TRUE,
        model = TRUE,
        x = TRUE,
        control = survival::coxph.control(iter.max = 40)
      )),
      error = function(e) {
        warning("Cox model not estimable: ", conditionMessage(e))
        NULL
      }
    )
  }
  
  get_beta_se <- function(fit, term) {
    bad <- list(beta = NA_real_, se = NA_real_)
    if (is.null(fit)) return(bad)
    
    sm <- tryCatch(summary(fit)$coefficients, error = function(e) NULL)
    if (is.null(sm) || !(term %in% rownames(sm))) return(bad)
    
    sename <- if ("robust se" %in% colnames(sm)) {
      "robust se"
    } else {
      "se(coef)"
    }
    b <- as.numeric(sm[term, "coef"])
    se <- as.numeric(sm[term, sename])
    
    if (!is.finite(b) || !is.finite(se) || se <= 0) return(bad)
    list(beta = b, se = se)
  }
  
  single_cox_result <- function(fit, term) {
    z <- get_beta_se(fit, term)
    if (!is.finite(z$beta)) {
      return(c(HR = NA_real_, low = NA_real_, high = NA_real_, p = NA_real_))
    }
    
    b <- z$beta
    s <- z$se
    c(
      HR = exp(b),
      low = exp(b - qnorm(.975) * s),
      high = exp(b + qnorm(.975) * s),
      p = 2 * pnorm(abs(b / s), lower.tail = FALSE)
    )
  }
  
  pool_cox_term <- function(model_list, term) {
    estimates <- lapply(model_list, get_beta_se, term = term)
    beta <- vapply(estimates, function(x) x$beta, numeric(1))
    se <- vapply(estimates, function(x) x$se, numeric(1))
    
    if (length(beta) != MI_M || any(!is.finite(beta)) ||
        any(!is.finite(se)) || any(se <= 0)) {
      return(c(HR = NA_real_, low = NA_real_, high = NA_real_, p = NA_real_))
    }
    
    pooled <- mice::pool.scalar(
      Q = beta,
      U = se^2,
      n = Inf,
      k = 1,
      rule = "rubin1987"
    )
    
    qbar <- pooled$qbar
    total_var <- pooled$t
    df <- pooled$df
    
    if (!is.finite(qbar) || !is.finite(total_var) || total_var <= 0) {
      return(c(HR = NA_real_, low = NA_real_, high = NA_real_, p = NA_real_))
    }
    
    pooled_se <- sqrt(total_var)
    critical_value <- if (is.finite(df) && df > 0) {
      qt(0.975, df = df)
    } else {
      qnorm(0.975)
    }
    p_value <- if (is.finite(df) && df > 0) {
      2 * pt(abs(qbar / pooled_se), df = df, lower.tail = FALSE)
    } else {
      2 * pnorm(abs(qbar / pooled_se), lower.tail = FALSE)
    }
    
    c(
      HR = exp(qbar),
      low = exp(qbar - critical_value * pooled_se),
      high = exp(qbar + critical_value * pooled_se),
      p = p_value
    )
  }
  
  nelson_aalen_left_truncated <- function(d) {
    event_times <- sort(unique(d$exit_days[d$event == 1]))
    
    if (!length(event_times)) return(rep(0, nrow(d)))
    
    increments <- vapply(event_times, function(t) {
      risk_set <- d$entry_days < t & d$exit_days >= t
      n_risk <- sum(risk_set)
      n_event <- sum(d$event == 1 & d$exit_days == t)
      
      if (n_risk < 1L) NA_real_ else n_event / n_risk
    }, numeric(1))
    
    if (any(!is.finite(increments))) {
      stop("Could not calculate the left-truncated Nelson-Aalen estimator.")
    }
    
    cumulative_hazard <- cumsum(increments)
    index <- findInterval(d$exit_days, event_times)
    out <- numeric(nrow(d))
    has_event_time <- index > 0L
    out[has_event_time] <- cumulative_hazard[index[has_event_time]]
    out
  }
  
  get_completed_datasets <- function(d, seed = SEED) {
    nmiss <- colSums(is.na(d[, covariates, drop = FALSE]))
    
    if (!any(nmiss > 0)) {
      cat("No missing baseline covariates; adjusted estimates are unchanged across imputations.\n")
      return(rep(list(d), MI_M))
    }
    
    impdata <- d[, covariates, drop = FALSE]
    impdata$event_predictor <- as.numeric(d$event)
    impdata$na_hazard_predictor <- nelson_aalen_left_truncated(d)
    impdata$entry_time_predictor <- d$entry_days
    impdata$subtype_predictor <- droplevels(factor(d$subtype))
    
    methods <- mice::make.method(impdata)
    methods[] <- ""
    
    for (nm in covariates) {
      if (nmiss[nm] > 0) {
        observed <- unique(impdata[[nm]][!is.na(impdata[[nm]])])
        
        if (!length(observed)) {
          stop("Covariate has no observed values in this analysis: ", nm)
        }
        
        if (length(observed) == 1L) {
          impdata[[nm]][is.na(impdata[[nm]])] <- observed[1]
        } else if (nm %in% binary_covariates) {
          methods[nm] <- "logreg"
        } else {
          methods[nm] <- "pmm"
        }
      }
    }
    
    need_impute <- names(methods)[methods != ""]
    if (!length(need_impute)) return(rep(list(d), MI_M))
    
    predictor_candidates <- names(impdata)[vapply(
      impdata,
      function(x) length(unique(x[!is.na(x)])) > 1L,
      logical(1)
    )]
    
    predictors <- mice::make.predictorMatrix(impdata)
    predictors[,] <- 0L
    predictors[need_impute, predictor_candidates] <- 1L
    diag(predictors) <- 0L
    
    cat(
      "\nMICE: ", MI_M, " imputations; ", MI_MAXIT,
      " iterations; PMM for continuous and logistic regression for binary covariates.\n",
      sep = ""
    )
    
    imp <- mice::mice(
      data = impdata,
      m = MI_M,
      maxit = MI_MAXIT,
      method = methods,
      predictorMatrix = predictors,
      remove.constant = TRUE,
      remove.collinear = TRUE,
      seed = seed,
      printFlag = FALSE
    )
    
    if (!is.null(imp$loggedEvents) && nrow(imp$loggedEvents) > 0L) {
      message(
        "MICE logged events were recorded. Review imp$loggedEvents if ",
        "imputation diagnostics are required."
      )
    }
    
    lapply(seq_len(MI_M), function(i) {
      complete_data <- mice::complete(imp, action = i)
      completed <- d
      
      for (nm in covariates) {
        completed[[nm]] <- complete_data[[nm]]
      }
      
      if (anyNA(completed[, covariates, drop = FALSE])) {
        stop("Incomplete MI result after imputation ", i,
             "; inspect the MICE logged events.")
      }
      
      completed
    })
  }
  
  survival_formula_crude <- survival::Surv(
    entry_days, exit_days, event
  ) ~ subtype
  
  survival_formula_adjusted <- as.formula(paste(
    "survival::Surv(entry_days, exit_days, event) ~ subtype +",
    paste(covariates, collapse = " + ")
  ))
  
  ref_result <- c(HR = 1, low = 1, high = 1, p = NA_real_)
  
  as_result_row <- function(cohort, window, subtype, model, estimate, d_sub) {
    entry_hours <- d_sub$entry_days * 24
    
    tibble(
      cohort = cohort,
      analysis_window = window,
      subtype = subtype,
      model = model,
      HR = unname(estimate["HR"]),
      CI_low = unname(estimate["low"]),
      CI_high = unname(estimate["high"]),
      p = unname(estimate["p"]),
      n = nrow(d_sub),
      deaths = sum(d_sub$event),
      median_entry_h = safe_median(entry_hours),
      entry_q1_h = safe_quantile(entry_hours, 0.25),
      entry_q3_h = safe_quantile(entry_hours, 0.75)
    )
  }
  
  run_analysis <- function(d, cohort_name, window, seed) {
    cat(
      "\n", strrep("=", 65), "\n",
      cohort_name, " | ", window, " analysis\n",
      strrep("=", 65), "\n",
      sep = ""
    )
    
    dd <- make_analysis_dataset(d, window)
    if (!nrow(dd)) {
      stop("No eligible patients for ", cohort_name, " / ", window)
    }
    
    if (!any(dd$subtype == "NT", na.rm = TRUE)) {
      stop("NT reference group is absent in ", cohort_name, " / ", window)
    }
    
    cat(
      "Eligible patients:", nrow(dd),
      "| 30-day deaths after entry:", sum(dd$event), "\n"
    )
    cat("Subtype distribution:\n")
    print(dd %>% count(subtype, .drop = FALSE))
    
    crude_fit <- fit_cox_safely(survival_formula_crude, dd)
    completed <- get_completed_datasets(dd, seed = seed)
    adjusted_fits <- lapply(completed, function(x) {
      fit_cox_safely(survival_formula_adjusted, x)
    })
    
    if (length(adjusted_fits) != MI_M ||
        any(vapply(adjusted_fits, is.null, logical(1)))) {
      stop("At least one adjusted Cox model failed; pooled inference was not calculated.")
    }
    
    ph_results <- schoenfeld_diagnostics(adjusted_fits, cohort_name, window)

    out <- list()
    counts <- dd %>%
      group_by(subtype, .drop = FALSE) %>%
      summarise(
        n = n(),
        deaths = sum(event),
        median_entry_h = safe_median(entry_days * 24),
        entry_q1_h = safe_quantile(entry_days * 24, 0.25),
        entry_q3_h = safe_quantile(entry_days * 24, 0.75),
        .groups = "drop"
      ) %>%
      mutate(cohort = cohort_name, analysis_window = window) %>%
      select(cohort, analysis_window, subtype, everything())
    
    for (subtype in SUBTYPES) {
      d_sub <- dd[dd$subtype == subtype & !is.na(dd$subtype), , drop = FALSE]
      n_sub <- nrow(d_sub)
      
      for (model in c("Unadjusted", "Adjusted")) {
        if (subtype == "NT" && n_sub > 0) {
          estimate <- ref_result
        } else if (n_sub == 0) {
          estimate <- c(HR = NA_real_, low = NA_real_,
                        high = NA_real_, p = NA_real_)
        } else {
          term <- paste0("subtype", subtype)
          estimate <- if (model == "Unadjusted") {
            single_cox_result(crude_fit, term)
          } else {
            pool_cox_term(adjusted_fits, term)
          }
        }
        
        out[[length(out) + 1L]] <- as_result_row(
          cohort_name, window, subtype, model, estimate, d_sub
        )
      }
    }
    
    list(
      results = bind_rows(out),
      counts = counts,
      ph = ph_results
    )
  }
  
  cohort_names <- c("Primary cohort", "Temporal validation cohort")
  analysis_windows <- c("24h", "72h")
  
  analysis_results <- list()
  for (i in seq_along(cohort_names)) {
    cohort_name <- cohort_names[i]
    cohort_data <- dat[dat$cohort == cohort_name, , drop = FALSE]
    if (!nrow(cohort_data)) stop("No patients in cohort: ", cohort_name)
    
    for (j in seq_along(analysis_windows)) {
      window <- analysis_windows[j]
      key <- paste(cohort_name, window, sep = " | ")
      analysis_results[[key]] <- run_analysis(
        cohort_data,
        cohort_name,
        window,
        seed = SEED + i * 10L + j
      )
    }
  }
  
  results <- bind_rows(lapply(analysis_results, `[[`, "results"))
  counts <- bind_rows(lapply(analysis_results, `[[`, "counts"))
  
  cat("\nCox HR and 95% CI:\n")
  print(
    results %>%
      select(
        cohort, analysis_window, subtype, model,
        HR, CI_low, CI_high, p, n, deaths
      ),
    n = Inf
  )
  
  cat("\nAnalysis group counts:\n")
  print(counts, n = Inf)
  
  write_schoenfeld_report(analysis_results, 30L)

  fmt_p_value <- function(p) {
    if (!is.finite(p)) return("—")
    if (p < 0.001) return("<0.001")
    sprintf("%.3f", p)
  }
  
  table5_long <- results %>%
    mutate(
      HR_display = ifelse(
        subtype == "NT",
        "1.00 (reference)",
        mapply(fmt_ci, HR, CI_low, CI_high)
      ),
      P_display = ifelse(subtype == "NT", "—", vapply(p, fmt_p_value, character(1)))
    ) %>%
    select(
      cohort, analysis_window, subtype, model, n, deaths,
      HR_display, P_display
    )
  
  table5_wide <- table5_long %>%
    tidyr::pivot_wider(
      id_cols = c(cohort, analysis_window, subtype, n, deaths),
      names_from = model,
      values_from = c(HR_display, P_display),
      names_glue = "{.value}_{model}"
    ) %>%
    mutate(
      cohort = factor(cohort, levels = c("Primary cohort", "Temporal validation cohort")),
      analysis_window = factor(analysis_window, levels = c("24h", "72h")),
      subtype = factor(subtype, levels = PLOT_LEVELS)
    ) %>%
    arrange(cohort, analysis_window, subtype) %>%
    transmute(
      Cohort = as.character(cohort),
      `Classification window` = sub("h$", " h", as.character(analysis_window)),
      Subphenotype = as.character(subtype),
      `No. of patients` = formatC(n, format = "d", big.mark = ""),
      `No. of deaths` = formatC(deaths, format = "d", big.mark = ""),
      `Unadjusted HR (95% CI)` = HR_display_Unadjusted,
      `Unadjusted p` = P_display_Unadjusted,
      `Adjusted HR (95% CI)` = HR_display_Adjusted,
      `Adjusted p` = P_display_Adjusted
    )
  
  export_word_table <- function(
    data, title, output_file, widths, notes,
    italic_headers = character(),
    merge_columns = character()
  ) {
    ft <- flextable::flextable(data)
    ft <- flextable::font(ft, fontname = "Arial", part = "all")
    ft <- flextable::fontsize(ft, size = 8, part = "all")
    ft <- flextable::fontsize(ft, size = 8.5, part = "header")
    ft <- flextable::bold(ft, bold = TRUE, part = "header")
    ft <- flextable::bold(ft, bold = FALSE, part = "body")
    for (column_name in merge_columns) {
      if (column_name %in% names(data)) {
        ft <- flextable::merge_v(ft, j = column_name, part = "body")
      }
    }
    for (header_name in italic_headers) {
      if (identical(header_name, "p")) {
        ft <- flextable::compose(
          ft, j = header_name, part = "header",
          value = flextable::as_paragraph(flextable::as_i("p"))
        )
      } else if (identical(header_name, "Unadjusted p")) {
        ft <- flextable::compose(
          ft, j = header_name, part = "header",
          value = flextable::as_paragraph(
            flextable::as_chunk("Unadjusted "), flextable::as_i("p")
          )
        )
      } else if (identical(header_name, "Adjusted p")) {
        ft <- flextable::compose(
          ft, j = header_name, part = "header",
          value = flextable::as_paragraph(
            flextable::as_chunk("Adjusted "), flextable::as_i("p")
          )
        )
      }
    }
    ft <- flextable::bold(ft, bold = TRUE, part = "header")
    ft <- flextable::align(ft, j = 1, align = "left", part = "all")
    if (ncol(data) > 1L) {
      ft <- flextable::align(ft, j = 2:ncol(data), align = "center", part = "all")
    }
    ft <- flextable::valign(ft, valign = "center", part = "all")
    ft <- flextable::padding(
      ft,
      padding.top = 2,
      padding.bottom = 2,
      padding.left = 2,
      padding.right = 2,
      part = "all"
    )
    for (j in seq_along(widths)) {
      ft <- flextable::width(ft, j = j, width = widths[[j]])
    }
    ft <- flextable::border_remove(ft)
    line <- officer::fp_border(color = "#000000", width = 0.8)
    ft <- flextable::hline_top(ft, border = line, part = "header")
    ft <- flextable::hline_bottom(ft, border = line, part = "header")
    ft <- flextable::hline_bottom(ft, border = line, part = "body")
    ft <- flextable::set_table_properties(
      ft,
      layout = "fixed",
      width = 1,
      align = "center",
      opts_word = list(split = FALSE, repeat_headers = TRUE)
    )
    
    doc <- officer::read_docx()
    doc <- officer::body_set_default_section(
      doc,
      value = officer::prop_section(
        page_size = officer::page_size(width = 11.69, height = 8.27, orient = "landscape"),
        page_margins = officer::page_mar(
          top = 0.45, bottom = 0.45, left = 0.45, right = 0.45,
          header = 0.2, footer = 0.2
        )
      )
    )
    title_style <- officer::fp_text(font.family = "Arial", font.size = 11, bold = TRUE)
    note_style <- officer::fp_text(font.family = "Arial", font.size = 7.5)
    italic_style <- officer::fp_text(font.family = "Arial", font.size = 7.5, italic = TRUE)
    doc <- officer::body_add_fpar(
      doc,
      officer::fpar(
        officer::ftext(title, title_style),
        fp_p = officer::fp_par(text.align = "left", padding.bottom = 4)
      )
    )
    doc <- officer::body_add_par(doc, "", style = "Normal")
    doc <- flextable::body_add_flextable(doc, value = ft)
    for (note in notes) {
      if (is.list(note) && identical(note$type, "italic_p")) {
        doc <- officer::body_add_fpar(
          doc,
          officer::fpar(
            officer::ftext(note$before, note_style),
            officer::ftext("p", italic_style),
            officer::ftext(note$after, note_style),
            fp_p = officer::fp_par(text.align = "left")
          )
        )
      } else {
        doc <- officer::body_add_fpar(
          doc,
          officer::fpar(
            officer::ftext(as.character(note), note_style),
            fp_p = officer::fp_par(text.align = "left")
          )
        )
      }
    }
    print(doc, target = output_file)
  }
  
  export_word_table(
    data = table5_wide,
    title = TABLE5_TITLE,
    output_file = TABLE5_FILE,
    widths = c(1.75, 1.00, 1.00, 0.75, 0.75, 1.80, 0.95, 1.80, 0.95),
    italic_headers = c("Unadjusted p", "Adjusted p"),
    merge_columns = c("Cohort", "Classification window"),
    notes = list(
      paste0(
        "Values are hazard ratios (HRs) with 95% confidence intervals. The number of patients and deaths are shown for each subphenotype. ",
        "NT was the reference category in each classification window."
      ),
      paste0(
        "Both analyses used delayed entry at the last valid temperature measurement within the corresponding classification window: ",
        "0–24 h for the 24-h model and 0–72 h for the 72-h model."
      ),
      paste0(
        "Adjusted models included age, sex, BMI, Charlson Comorbidity Index, baseline SOFA score, ",
        "five pathogen indicators (gram-negative, gram-positive, fungal, other, and culture-negative), ",
        "six infection-site indicators (abdominal, pulmonary, skin and soft tissue, bloodstream, urinary tract, ",
        "and central nervous system), and baseline WBC, hemoglobin, platelet count, lactate, and creatinine. Baseline SOFA score was defined as the maximum SOFA score within 0–24 hours after suspected infection. ",
        "Missing covariates were imputed using chained equations (20 imputations, 20 iterations; predictive mean matching for continuous ",
        "and logistic regression for binary variables). Event status, the left-truncated Nelson–Aalen cumulative hazard, entry time, ",
        "and subphenotype were included as predictors; estimates were pooled using Rubin's rules."
      ),
      list(
        type = "italic_p",
        before = "Unadjusted and adjusted Cox models are shown. ",
        after = " values are two-sided."
      ),
      paste0(
        "BMI, body mass index; CI, confidence interval; HR, hazard ratio; SOFA, Sequential Organ Failure Assessment; ",
        "WBC, white blood cell count; HSR, Hyperthermic slow resolvers; HFR, Hyperthermic fast resolvers; NT, Normothermic; HT, Hypothermic."
      )
    )
  )
  
  cat("\nSaved Word table:\n", TABLE5_FILE, "\n", sep = "")
  
  results$analysis_window <- factor(
    results$analysis_window,
    levels = c("24h", "72h")
  )
  results$subtype <- factor(results$subtype, levels = PLOT_LEVELS)
  results$model <- factor(
    results$model,
    levels = c("Unadjusted", "Adjusted")
  )
  
  AXIS_EXPANSION <- 1.40
  
  get_symmetric_radius <- function(window) {
    zz <- results[
      results$analysis_window == window &
        is.finite(results$CI_low) &
        is.finite(results$CI_high) &
        results$CI_low > 0 &
        results$CI_high > 0,
      ,
      drop = FALSE
    ]
    
    if (!nrow(zz)) return(log(1.50))
    radius <- max(abs(log(c(zz$CI_low, zz$CI_high))), na.rm = TRUE)
    max(radius * AXIS_EXPANSION, log(1.25))
  }
  
  get_axis_breaks <- function(radius) {
    limits <- exp(c(-radius, radius))
    
    if (radius <= log(1.42)) {
      ticks <- c(0.75, 0.85, 1.00, 1.15, 1.30)
    } else if (radius <= log(1.9)) {
      ticks <- c(0.60, 0.75, 1.00, 1.30, 1.60)
    } else if (radius <= log(2.7)) {
      ticks <- c(0.40, 0.60, 1.00, 1.50, 2.00)
    } else {
      ticks <- c(0.25, 0.50, 1.00, 2.00, 4.00)
    }
    
    ticks <- ticks[ticks >= limits[1] & ticks <= limits[2]]
    sort(unique(c(ticks, 1.00)))
  }
  
  make_forest <- function(cohort, window, panel_tag, panel_title, radius) {
    dd <- results[
      results$cohort == cohort &
        results$analysis_window == window,
      ,
      drop = FALSE
    ]
    if (!nrow(dd)) stop("No Cox results for: ", cohort, ", ", window)
    
    dd <- dd %>%
      mutate(
        y = as.numeric(subtype) +
          ifelse(model == "Unadjusted", 0.105, -0.105),
        numeric_ok = is.finite(HR) &
          is.finite(CI_low) &
          is.finite(CI_high) &
          HR > 0 &
          CI_low > 0 &
          CI_high > 0,
        is_ref = subtype == "NT"
      )
    
    axis_lim <- exp(c(-radius, radius))
    axis_breaks <- get_axis_breaks(radius)
    
    y_labels <- expression(
      bold("HT"),
      bold("NT"^"*"),
      bold("HFR"),
      bold("HSR")
    )
    
    ggplot(dd, aes(colour = model)) +
      geom_vline(
        xintercept = 1.00,
        linetype = "dashed",
        color = "#98A2AC",
        linewidth = 0.50
      ) +
      geom_hline(
        yintercept = c(1.5, 2.5, 3.5),
        linewidth = 0.25,
        colour = "#E7EAED"
      ) +
      geom_segment(
        data = dd[dd$numeric_ok & !dd$is_ref, , drop = FALSE],
        aes(x = CI_low, xend = CI_high, y = y, yend = y),
        linewidth = 0.80,
        lineend = "round"
      ) +
      geom_point(
        data = dd[dd$numeric_ok, , drop = FALSE],
        aes(x = HR, y = y),
        size = 2.35
      ) +
      scale_color_manual(
        values = c("Unadjusted" = COL_CRUDE, "Adjusted" = COL_ADJ),
        breaks = c("Unadjusted", "Adjusted"),
        drop = FALSE
      ) +
      scale_y_continuous(
        breaks = 1:4,
        labels = y_labels,
        limits = c(0.49, 4.48),
        expand = c(0, 0)
      ) +
      scale_x_log10(
        breaks = axis_breaks,
        labels = function(x) sprintf("%.2f", x),
        expand = c(0, 0)
      ) +
      coord_cartesian(
        xlim = axis_lim,
        clip = "on",
        expand = FALSE
      ) +
      labs(
        title = panel_title,
        tag = panel_tag,
        x = "Hazard ratio",
        y = NULL,
        colour = NULL
      ) +
      theme_classic(base_size = 9.5, base_family = FONT) +
      theme(
        plot.title.position = "panel",
        plot.title = element_text(
          family = TITLE_FONT,
          face = "bold",
          size = 10.5,
          color = "#18232F",
          hjust = 0.5,
          margin = margin(b = 3)
        ),
        plot.tag = element_text(
          family = TITLE_FONT,
          face = "bold",
          size = 10.5,
          color = "#18232F",
          hjust = 0,
          vjust = 1
        ),
        plot.tag.location = "plot",
        plot.tag.position = c(0.14, 0.995),
        plot.subtitle = element_blank(),
        plot.caption = element_blank(),
        axis.title.x = element_text(
          size = 9.5,
          face = "bold",
          margin = margin(t = 4)
        ),
        axis.text.x = element_text(size = 8.5, colour = "#29313A"),
        axis.text.y = element_text(
          size = 9.5,
          colour = "#222222",
          face = "bold",
          margin = margin(r = 4)
        ),
        axis.ticks.x = element_line(linewidth = 0.45),
        axis.ticks.y = element_blank(),
        axis.line.y = element_blank(),
        axis.line.x = element_line(
          linewidth = 0.50,
          colour = "#343D47"
        ),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "bottom",
        legend.text = element_text(size = 9, face = "bold"),
        legend.key.width = grid::unit(0.55, "cm"),
        legend.spacing.x = grid::unit(0.16, "cm"),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(t = 1, r = 0, b = 0, l = 0),
        plot.margin = margin(t = 3, r = 4, b = 3, l = 3)
      ) +
      guides(colour = guide_legend(
        override.aes = list(size = 2.5, linewidth = 0.8),
        nrow = 1,
        byrow = TRUE
      ))
  }
  
  # Fixed common log-scale axis for Figure 2 and Figure S4.
  radius24 <- log(1.80)
  radius72 <- radius24
  axis_limits <- exp(c(-radius24, radius24))
  if (any(is.finite(results$CI_low) & results$CI_low < axis_limits[1] |
          is.finite(results$CI_high) & results$CI_high > axis_limits[2], na.rm = TRUE)) {
    warning("A confidence interval extends beyond the fixed forest-plot axis limits.")
  }
  
  pA <- make_forest(
    "Primary cohort", "24h", "A",
    "24-h subphenotypes", radius24
  )
  pB <- make_forest(
    "Primary cohort", "72h", "B",
    "72-h subphenotypes", radius72
  )
  pC <- make_forest(
    "Temporal validation cohort", "24h", "C",
    "24-h subphenotypes", radius24
  )
  pD <- make_forest(
    "Temporal validation cohort", "72h", "D",
    "72-h subphenotypes", radius72
  )
  
  make_cohort_strip <- function(label_text) {
    ggplot() +
      annotate(
        "rect",
        xmin = 0.22,
        xmax = 1.78,
        ymin = -0.08,
        ymax = 2.08,
        fill = "#F4F6F8",
        colour = "#2A2A2A",
        linewidth = 0.55
      ) +
      annotate(
        "text",
        x = 1,
        y = 1,
        label = label_text,
        angle = 90,
        family = FONT,
        fontface = "bold",
        size = 3.0,
        colour = "#111111",
        hjust = 0.5,
        vjust = 0.5
      ) +
      coord_cartesian(
        xlim = c(0, 2),
        ylim = c(-0.12, 2.12),
        expand = FALSE,
        clip = "off"
      ) +
      theme_void() +
      theme(
        plot.margin = margin(0, 0, 0, 0),
        plot.background = element_rect(fill = "white", colour = NA)
      )
  }
  
  strip_primary <- make_cohort_strip("Primary cohort")
  strip_temporal <- make_cohort_strip("Temporal validation cohort")
  
  fig <- patchwork::wrap_plots(
    strip_primary, pA, pB,
    strip_temporal, pC, pD,
    ncol = 3,
    byrow = TRUE,
    widths = c(0.14, 1, 1.03),
    heights = c(1, 1)
  ) +
    patchwork::plot_layout(guides = "collect") &
    theme(
      legend.position = "bottom",
      plot.background = element_rect(fill = "white", colour = NA),
      text = element_text(family = FONT)
    )
  
  ggplot2::ggsave(
    filename = FIG_FILE,
    plot = fig,
    width = FIG_WIDTH,
    height = FIG_HEIGHT,
    units = "in",
    device = grDevices::cairo_pdf,
    family = "Helvetica",
    bg = "white",
    limitsize = FALSE
  )
  
  print(fig)
  
  cat("\n", strrep("=", 65), "\nOUTPUT FILES\n",
      strrep("=", 65), "\n", sep = "")
  cat(
    FIG_FILE, "\n",
    TABLE5_FILE, "\n",
    sep = ""
  )
  
  cat(
    "\nAnalysis definitions:\n",
    "24h: delayed entry at the last valid temperature measurement within 0-24h.\n",
    "72h: delayed entry at the last valid temperature measurement within 0-72h.\n",
    "Both models use SI as the common time scale and censor at SI+30 days.\n",
    "Adjusted models include age, sex, BMI, Charlson, baseline SOFA, five pathogen indicators, ",
    "six infection-site indicators, and five baseline laboratory variables.\n",
    "Baseline SOFA was defined as the maximum SOFA score within 0–24 hours after suspected infection.\n",
    "Missing covariates: MICE with 20 imputations and 20 iterations; PMM for continuous and logistic regression for binary variables. ",
    "The imputation model includes event status and the left-truncated Nelson-Aalen cumulative hazard; estimates are pooled using Rubin's rules.\n",
    sep = ""
  )
})


run_module("Figure S4 and Table S6", {
  MAIN_FILE <- "mimiciv.csv"
  DEV_FILE  <- "mimiciv2.csv"
  
  FIG4_FILE <- paste0(
    "Figure S4. Associations of 24-h and 72-h temperature-trajectory sepsis subphenotypes ",
    "with 180-day all-cause mortality in the primary and temporal validation cohorts.pdf"
  )
  TABLE6_FILE <- paste0(
    "Table S6. Associations of 24-h and 72-h temperature-trajectory sepsis ",
    "subphenotypes with 180-day all-cause mortality in the primary and temporal validation cohorts.docx"
  )
  TABLE6_TITLE <- paste0(
    "Table S6. Associations of 24-h and 72-h temperature-trajectory sepsis ",
    "subphenotypes with 180-day all-cause mortality in the primary and temporal validation cohorts"
  )
  
  MIMIC_MEAN <- 37.00390749
  MIMIC_SD   <- 0.59453999
  SUBTYPES   <- c("HSR", "HFR", "NT", "HT")
  FACTOR_LEVELS <- c("NT", "HSR", "HFR", "HT")
  PLOT_LEVELS <- c("HT", "NT", "HFR", "HSR")
  
  MI_M     <- 20L
  MI_MAXIT <- 20L
  SEED     <- 20260101L
  
  FIG_WIDTH  <- 6.85
  FIG_HEIGHT <- 5.60
  FONT       <- "Helvetica"
  TITLE_FONT <- "Helvetica"
  
  COL_CRUDE <- "#6B7785"
  COL_ADJ   <- "#B13A3A"
  
  missing_like <- function(x) {
    z <- trimws(as.character(x))
    is.na(z) | toupper(z) %in% c(
      "", "NA", "N/A", "NULL", "NAN", "NONE", "MISSING", "."
    )
  }
  
  to_num <- function(x) {
    z <- trimws(as.character(x))
    z[missing_like(z)] <- NA_character_
    suppressWarnings(as.numeric(z))
  }
  
  to_bin <- function(x) {
    z <- tolower(trimws(as.character(x)))
    z[missing_like(z)] <- NA_character_
    out <- rep(NA_real_, length(z))
    out[z %in% c("1", "1.0", "true", "t", "yes", "y", "male", "m",
                 "positive")] <- 1
    out[z %in% c("0", "0.0", "false", "f", "no", "n", "female",
                 "negative")] <- 0
    bad <- !missing_like(z) & is.na(out)
    if (any(bad)) {
      stop("Unrecognized binary values: ",
           paste(unique(z[bad]), collapse = ", "))
    }
    out
  }
  
  parse_datetime <- function(x) {
    z <- trimws(as.character(x))
    z[missing_like(z)] <- NA_character_
    result <- as.POSIXct(
      rep(NA_real_, length(z)),
      origin = "1970-01-01",
      tz = "UTC"
    )
    for (fmt in c("%Y-%m-%d %H:%M:%S", "%Y-%m-%d %H:%M", "%Y-%m-%d")) {
      ii <- which(is.na(result) & !is.na(z))
      if (!length(ii)) break
      result[ii] <- as.POSIXct(z[ii], format = fmt, tz = "UTC")
    }
    result
  }
  
  fmt_ci <- function(hr, low, high, reference = FALSE) {
    if (reference) return("1.00 (reference)")
    if (!all(is.finite(c(hr, low, high)))) return("Not estimable")
    sprintf("%.2f (%.2f–%.2f)", hr, low, high)
  }
  
  safe_median <- function(x) {
    if (!length(x) || all(is.na(x))) return(NA_real_)
    median(x, na.rm = TRUE)
  }
  
  safe_quantile <- function(x, probability) {
    if (!length(x) || all(is.na(x))) return(NA_real_)
    as.numeric(quantile(x, probs = probability, na.rm = TRUE, names = FALSE))
  }
  
  if (!file.exists(MAIN_FILE)) stop("Cannot find ", MAIN_FILE)
  if (!file.exists(DEV_FILE)) stop("Cannot find ", DEV_FILE)
  
  raw <- readr::read_csv(
    MAIN_FILE,
    col_types = readr::cols(.default = readr::col_character()),
    na = character(),
    show_col_types = FALSE,
    progress = FALSE
  )
  dev <- readr::read_csv(
    DEV_FILE,
    col_types = readr::cols(.default = readr::col_character()),
    na = character(),
    show_col_types = FALSE,
    progress = FALSE
  )
  names(raw) <- trimws(names(raw))
  names(dev) <- trimws(names(dev))
  
  covariates <- c(
    "sex", "age", "bmi", "charlson", "sofa_baseline",
    "wbc_base", "hb_base", "plt_base", "lactate_base", "creatinine_base",
    "culture_gn", "culture_gp", "culture_fungal", "culture_other",
    "culture_negative",
    "site_abd", "site_pna", "site_ssti", "site_blood",
    "site_urine", "site_cns"
  )
  binary_covariates <- c(
    "sex",
    "culture_gn", "culture_gp", "culture_fungal", "culture_other",
    "culture_negative",
    "site_abd", "site_pna", "site_ssti", "site_blood",
    "site_urine", "site_cns"
  )
  continuous_covariates <- setdiff(covariates, binary_covariates)
  
  required <- c(
    "stay_id", "si_time", "death_time", "death_180d",
    covariates
  )
  missing_required <- setdiff(required, names(raw))
  if (length(missing_required)) {
    stop("Missing fields in main CSV: ",
         paste(missing_required, collapse = ", "))
  }
  if (!"stay_id" %in% names(dev)) stop("mimiciv2.csv has no stay_id field")
  
  raw$stay_id <- trimws(as.character(raw$stay_id))
  if (any(missing_like(raw$stay_id)) || anyDuplicated(raw$stay_id)) {
    stop("Missing or duplicated stay_id in the main CSV")
  }
  
  dev_ids <- unique(trimws(as.character(dev$stay_id)))
  dev_ids <- dev_ids[!missing_like(dev_ids)]
  raw$cohort <- ifelse(
    raw$stay_id %in% dev_ids,
    "Primary cohort",
    "Temporal validation cohort"
  )
  
  cat("\nCohort distribution in the supplied input file:\n")
  print(table(raw$cohort))
  
  time_ids <- as.integer(sub(
    "^time", "", grep("^time[0-9]+$", names(raw), value = TRUE)
  ))
  temp_ids <- as.integer(sub(
    "^temp", "", grep("^temp[0-9]+$", names(raw), value = TRUE)
  ))
  ids <- sort(intersect(time_ids, temp_ids))
  if (!length(ids)) stop("Cannot find paired timeN/tempN columns")
  
  time_cols <- paste0("time", ids)
  temp_cols <- paste0("temp", ids)
  
  cat("\nPaired temperature columns:", length(ids), "\n")
  
  tlong <- raw %>%
    select(stay_id, all_of(time_cols), all_of(temp_cols)) %>%
    mutate(across(all_of(c(time_cols, temp_cols)), to_num)) %>%
    pivot_longer(
      cols = all_of(c(time_cols, temp_cols)),
      names_to = c(".value", "idx"),
      names_pattern = "^(time|temp)([0-9]+)$"
    ) %>%
    mutate(idx = as.integer(idx)) %>%
    filter(
      is.finite(time),
      is.finite(temp),
      time >= 0,
      time < 72,
      temp >= 32,
      temp <= 44
    ) %>%
    arrange(stay_id, time, idx) %>%
    mutate(
      z = (temp - MIMIC_MEAN) / MIMIC_SD,
      e_HT = (z - (-0.89548 - 0.00298 * time + 0.00010 * time^2))^2,
      e_NT = (z - (-0.00667 + 0.00050 * time - 0.00001 * time^2))^2,
      e_HFR = (z - (1.35157 - 0.06946 * time + 0.00065 * time^2))^2,
      e_HSR = (z - (1.22203 - 0.00590 * time - 0.00007 * time^2))^2
    )
  
  observation_counts <- tlong %>%
    group_by(stay_id) %>%
    summarise(
      n_0_24 = sum(time >= 0 & time < 24),
      n_24_72 = sum(time >= 24 & time < 72),
      last_temp_time_24h = if (any(time >= 0 & time < 24)) {
        max(time[time >= 0 & time < 24], na.rm = TRUE)
      } else {
        NA_real_
      },
      last_temp_time_72h = max(time, na.rm = TRUE),
      .groups = "drop"
    )
  
  classify_at <- function(hours) {
    if (!nrow(tlong)) {
      return(tibble(stay_id = character(), phenotype = character()))
    }
    
    tlong %>%
      filter(time < hours) %>%
      group_by(stay_id) %>%
      summarise(
        e_HT = sum(e_HT),
        e_NT = sum(e_NT),
        e_HFR = sum(e_HFR),
        e_HSR = sum(e_HSR),
        .groups = "drop"
      ) %>%
      mutate(
        best = pmin(e_HT, e_NT, e_HFR, e_HSR),
        phenotype = case_when(
          best == e_HT  ~ "HT",
          best == e_NT  ~ "NT",
          best == e_HFR ~ "HFR",
          best == e_HSR ~ "HSR",
          TRUE ~ NA_character_
        )
      ) %>%
      select(stay_id, phenotype)
  }
  
  cls24 <- classify_at(24) %>% rename(class24 = phenotype)
  cls72 <- classify_at(72) %>% rename(class72 = phenotype)
  
  dat <- raw %>%
    left_join(observation_counts, by = "stay_id") %>%
    left_join(cls24, by = "stay_id") %>%
    left_join(cls72, by = "stay_id")
  
  stopifnot(nrow(dat) == nrow(raw), !anyDuplicated(dat$stay_id))
  
  dat$n_0_24[is.na(dat$n_0_24)] <- 0L
  dat$n_24_72[is.na(dat$n_24_72)] <- 0L
  
  cat("\nTemperature observation eligibility in the supplied input:\n")
  print(dat %>%
          summarise(
            total = n(),
            with_3_or_more_0_24 = sum(n_0_24 >= 3),
            with_3_or_more_24_72 = sum(n_24_72 >= 3),
            eligible_24h_measurements = sum(n_0_24 >= 3),
            eligible_72h_measurements = sum(n_0_24 >= 3 & n_24_72 >= 3)
          )
  )
  
  if (sum(dat$n_0_24 >= 3 & dat$n_24_72 < 3, na.rm = TRUE) == 0L) {
    warning(
      "No records in the supplied input have >=3 observations in 0-24h ",
      "but <3 in 24-72h. If mimiciv.csv was pre-filtered using both ",
      "temperature windows, the 24h analysis cannot recover patients ",
      "excluded before this file was created. Use the pre-24-72h-filter ",
      "dataset to obtain the intended broader 24h risk set."
    )
  }
  
  si_dt <- parse_datetime(dat$si_time)
  death_dt <- parse_datetime(dat$death_time)
  death_indicator <- to_bin(dat$death_180d)
  death_days <- as.numeric(difftime(death_dt, si_dt, units = "days"))
  
  inconsistent <- which(
    death_indicator == 1 &
      (is.na(death_days) | death_days <= 0 | death_days > 180)
  )
  if (length(inconsistent)) {
    cat("\nExamples of inconsistent 180-day mortality data:\n")
    print(head(data.frame(
      stay_id = dat$stay_id[inconsistent],
      si_time = dat$si_time[inconsistent],
      death_time = dat$death_time[inconsistent],
      death_180d = dat$death_180d[inconsistent]
    ), 12))
    stop(
      "death_180d conflicts with death_time or si_time in ",
      length(inconsistent), " stays. Review the source data."
    )
  }
  
  dat$event <- death_indicator
  dat$exit_days <- ifelse(death_indicator == 1, death_days, 180)
  dat$entry24_days <- dat$last_temp_time_24h / 24
  dat$entry72_days <- dat$last_temp_time_72h / 24
  
  valid_survival <- !is.na(si_dt) &
    !is.na(dat$event) &
    is.finite(dat$exit_days) &
    dat$exit_days > 0
  
  if (any(!valid_survival)) {
    warning(
      sum(!valid_survival),
      " records lack an interpretable 180-day survival endpoint ",
      "and cannot enter either Cox analysis."
    )
  }
  dat <- dat[valid_survival, , drop = FALSE]
  
  for (nm in continuous_covariates) dat[[nm]] <- to_num(dat[[nm]])
  for (nm in binary_covariates) dat[[nm]] <- to_bin(dat[[nm]])
  
  make_analysis_dataset <- function(d, window) {
    if (window == "24h") {
      dd <- d %>%
        filter(
          n_0_24 >= 3,
          !is.na(class24),
          is.finite(entry24_days),
          exit_days > entry24_days
        ) %>%
        mutate(
          entry_days = entry24_days,
          subtype = factor(class24, levels = FACTOR_LEVELS)
        )
    } else if (window == "72h") {
      dd <- d %>%
        filter(
          n_0_24 >= 3,
          n_24_72 >= 3,
          !is.na(class72),
          is.finite(entry72_days),
          exit_days > entry72_days
        ) %>%
        mutate(
          entry_days = entry72_days,
          subtype = factor(class72, levels = FACTOR_LEVELS)
        )
    } else {
      stop("Unknown analysis window: ", window)
    }
    
    dd %>%
      filter(
        is.finite(entry_days),
        is.finite(exit_days),
        entry_days < exit_days,
        !is.na(event)
      )
  }
  
  fit_cox_safely <- function(form, data) {
    tryCatch(
      suppressWarnings(survival::coxph(
        form,
        data = data,
        ties = "efron",
        singular.ok = TRUE,
        model = TRUE,
        x = TRUE,
        control = survival::coxph.control(iter.max = 40)
      )),
      error = function(e) {
        warning("Cox model not estimable: ", conditionMessage(e))
        NULL
      }
    )
  }
  
  get_beta_se <- function(fit, term) {
    bad <- list(beta = NA_real_, se = NA_real_)
    if (is.null(fit)) return(bad)
    
    sm <- tryCatch(summary(fit)$coefficients, error = function(e) NULL)
    if (is.null(sm) || !(term %in% rownames(sm))) return(bad)
    
    sename <- if ("robust se" %in% colnames(sm)) {
      "robust se"
    } else {
      "se(coef)"
    }
    b <- as.numeric(sm[term, "coef"])
    se <- as.numeric(sm[term, sename])
    
    if (!is.finite(b) || !is.finite(se) || se <= 0) return(bad)
    list(beta = b, se = se)
  }
  
  single_cox_result <- function(fit, term) {
    z <- get_beta_se(fit, term)
    if (!is.finite(z$beta)) {
      return(c(HR = NA_real_, low = NA_real_, high = NA_real_, p = NA_real_))
    }
    
    b <- z$beta
    s <- z$se
    c(
      HR = exp(b),
      low = exp(b - qnorm(.975) * s),
      high = exp(b + qnorm(.975) * s),
      p = 2 * pnorm(abs(b / s), lower.tail = FALSE)
    )
  }
  
  pool_cox_term <- function(model_list, term) {
    estimates <- lapply(model_list, get_beta_se, term = term)
    beta <- vapply(estimates, function(x) x$beta, numeric(1))
    se <- vapply(estimates, function(x) x$se, numeric(1))
    
    if (length(beta) != MI_M || any(!is.finite(beta)) ||
        any(!is.finite(se)) || any(se <= 0)) {
      return(c(HR = NA_real_, low = NA_real_, high = NA_real_, p = NA_real_))
    }
    
    pooled <- mice::pool.scalar(
      Q = beta,
      U = se^2,
      n = Inf,
      k = 1,
      rule = "rubin1987"
    )
    
    qbar <- pooled$qbar
    total_var <- pooled$t
    df <- pooled$df
    
    if (!is.finite(qbar) || !is.finite(total_var) || total_var <= 0) {
      return(c(HR = NA_real_, low = NA_real_, high = NA_real_, p = NA_real_))
    }
    
    pooled_se <- sqrt(total_var)
    critical_value <- if (is.finite(df) && df > 0) {
      qt(0.975, df = df)
    } else {
      qnorm(0.975)
    }
    p_value <- if (is.finite(df) && df > 0) {
      2 * pt(abs(qbar / pooled_se), df = df, lower.tail = FALSE)
    } else {
      2 * pnorm(abs(qbar / pooled_se), lower.tail = FALSE)
    }
    
    c(
      HR = exp(qbar),
      low = exp(qbar - critical_value * pooled_se),
      high = exp(qbar + critical_value * pooled_se),
      p = p_value
    )
  }
  
  nelson_aalen_left_truncated <- function(d) {
    event_times <- sort(unique(d$exit_days[d$event == 1]))
    
    if (!length(event_times)) return(rep(0, nrow(d)))
    
    increments <- vapply(event_times, function(t) {
      risk_set <- d$entry_days < t & d$exit_days >= t
      n_risk <- sum(risk_set)
      n_event <- sum(d$event == 1 & d$exit_days == t)
      
      if (n_risk < 1L) NA_real_ else n_event / n_risk
    }, numeric(1))
    
    if (any(!is.finite(increments))) {
      stop("Could not calculate the left-truncated Nelson-Aalen estimator.")
    }
    
    cumulative_hazard <- cumsum(increments)
    index <- findInterval(d$exit_days, event_times)
    out <- numeric(nrow(d))
    has_event_time <- index > 0L
    out[has_event_time] <- cumulative_hazard[index[has_event_time]]
    out
  }
  
  get_completed_datasets <- function(d, seed = SEED) {
    nmiss <- colSums(is.na(d[, covariates, drop = FALSE]))
    
    if (!any(nmiss > 0)) {
      cat("No missing baseline covariates; adjusted estimates are unchanged across imputations.\n")
      return(rep(list(d), MI_M))
    }
    
    impdata <- d[, covariates, drop = FALSE]
    impdata$event_predictor <- as.numeric(d$event)
    impdata$na_hazard_predictor <- nelson_aalen_left_truncated(d)
    impdata$entry_time_predictor <- d$entry_days
    impdata$subtype_predictor <- droplevels(factor(d$subtype))
    
    methods <- mice::make.method(impdata)
    methods[] <- ""
    
    for (nm in covariates) {
      if (nmiss[nm] > 0) {
        observed <- unique(impdata[[nm]][!is.na(impdata[[nm]])])
        
        if (!length(observed)) {
          stop("Covariate has no observed values in this analysis: ", nm)
        }
        
        if (length(observed) == 1L) {
          impdata[[nm]][is.na(impdata[[nm]])] <- observed[1]
        } else if (nm %in% binary_covariates) {
          methods[nm] <- "logreg"
        } else {
          methods[nm] <- "pmm"
        }
      }
    }
    
    need_impute <- names(methods)[methods != ""]
    if (!length(need_impute)) return(rep(list(d), MI_M))
    
    predictor_candidates <- names(impdata)[vapply(
      impdata,
      function(x) length(unique(x[!is.na(x)])) > 1L,
      logical(1)
    )]
    
    predictors <- mice::make.predictorMatrix(impdata)
    predictors[,] <- 0L
    predictors[need_impute, predictor_candidates] <- 1L
    diag(predictors) <- 0L
    
    cat(
      "\nMICE: ", MI_M, " imputations; ", MI_MAXIT,
      " iterations; PMM for continuous and logistic regression for binary covariates.\n",
      sep = ""
    )
    
    imp <- mice::mice(
      data = impdata,
      m = MI_M,
      maxit = MI_MAXIT,
      method = methods,
      predictorMatrix = predictors,
      remove.constant = TRUE,
      remove.collinear = TRUE,
      seed = seed,
      printFlag = FALSE
    )
    
    if (!is.null(imp$loggedEvents) && nrow(imp$loggedEvents) > 0L) {
      message(
        "MICE logged events were recorded. Review imp$loggedEvents if ",
        "imputation diagnostics are required."
      )
    }
    
    lapply(seq_len(MI_M), function(i) {
      complete_data <- mice::complete(imp, action = i)
      completed <- d
      
      for (nm in covariates) {
        completed[[nm]] <- complete_data[[nm]]
      }
      
      if (anyNA(completed[, covariates, drop = FALSE])) {
        stop("Incomplete MI result after imputation ", i,
             "; inspect the MICE logged events.")
      }
      
      completed
    })
  }
  
  survival_formula_crude <- survival::Surv(
    entry_days, exit_days, event
  ) ~ subtype
  
  survival_formula_adjusted <- as.formula(paste(
    "survival::Surv(entry_days, exit_days, event) ~ subtype +",
    paste(covariates, collapse = " + ")
  ))
  
  ref_result <- c(HR = 1, low = 1, high = 1, p = NA_real_)
  
  as_result_row <- function(cohort, window, subtype, model, estimate, d_sub) {
    entry_hours <- d_sub$entry_days * 24
    
    tibble(
      cohort = cohort,
      analysis_window = window,
      subtype = subtype,
      model = model,
      HR = unname(estimate["HR"]),
      CI_low = unname(estimate["low"]),
      CI_high = unname(estimate["high"]),
      p = unname(estimate["p"]),
      n = nrow(d_sub),
      deaths = sum(d_sub$event),
      median_entry_h = safe_median(entry_hours),
      entry_q1_h = safe_quantile(entry_hours, 0.25),
      entry_q3_h = safe_quantile(entry_hours, 0.75)
    )
  }
  
  run_analysis <- function(d, cohort_name, window, seed) {
    cat(
      "\n", strrep("=", 65), "\n",
      cohort_name, " | ", window, " analysis\n",
      strrep("=", 65), "\n",
      sep = ""
    )
    
    dd <- make_analysis_dataset(d, window)
    if (!nrow(dd)) {
      stop("No eligible patients for ", cohort_name, " / ", window)
    }
    
    if (!any(dd$subtype == "NT", na.rm = TRUE)) {
      stop("NT reference group is absent in ", cohort_name, " / ", window)
    }
    
    cat(
      "Eligible patients:", nrow(dd),
      "| 180-day deaths after entry:", sum(dd$event), "\n"
    )
    cat("Subtype distribution:\n")
    print(dd %>% count(subtype, .drop = FALSE))
    
    crude_fit <- fit_cox_safely(survival_formula_crude, dd)
    completed <- get_completed_datasets(dd, seed = seed)
    adjusted_fits <- lapply(completed, function(x) {
      fit_cox_safely(survival_formula_adjusted, x)
    })
    
    if (length(adjusted_fits) != MI_M ||
        any(vapply(adjusted_fits, is.null, logical(1)))) {
      stop("At least one adjusted Cox model failed; pooled inference was not calculated.")
    }
    
    ph_results <- schoenfeld_diagnostics(adjusted_fits, cohort_name, window)

    out <- list()
    counts <- dd %>%
      group_by(subtype, .drop = FALSE) %>%
      summarise(
        n = n(),
        deaths = sum(event),
        median_entry_h = safe_median(entry_days * 24),
        entry_q1_h = safe_quantile(entry_days * 24, 0.25),
        entry_q3_h = safe_quantile(entry_days * 24, 0.75),
        .groups = "drop"
      ) %>%
      mutate(cohort = cohort_name, analysis_window = window) %>%
      select(cohort, analysis_window, subtype, everything())
    
    for (subtype in SUBTYPES) {
      d_sub <- dd[dd$subtype == subtype & !is.na(dd$subtype), , drop = FALSE]
      n_sub <- nrow(d_sub)
      
      for (model in c("Unadjusted", "Adjusted")) {
        if (subtype == "NT" && n_sub > 0) {
          estimate <- ref_result
        } else if (n_sub == 0) {
          estimate <- c(HR = NA_real_, low = NA_real_,
                        high = NA_real_, p = NA_real_)
        } else {
          term <- paste0("subtype", subtype)
          estimate <- if (model == "Unadjusted") {
            single_cox_result(crude_fit, term)
          } else {
            pool_cox_term(adjusted_fits, term)
          }
        }
        
        out[[length(out) + 1L]] <- as_result_row(
          cohort_name, window, subtype, model, estimate, d_sub
        )
      }
    }
    
    list(
      results = bind_rows(out),
      counts = counts,
      ph = ph_results
    )
  }
  
  cohort_names <- c("Primary cohort", "Temporal validation cohort")
  analysis_windows <- c("24h", "72h")
  
  analysis_results <- list()
  for (i in seq_along(cohort_names)) {
    cohort_name <- cohort_names[i]
    cohort_data <- dat[dat$cohort == cohort_name, , drop = FALSE]
    if (!nrow(cohort_data)) stop("No patients in cohort: ", cohort_name)
    
    for (j in seq_along(analysis_windows)) {
      window <- analysis_windows[j]
      key <- paste(cohort_name, window, sep = " | ")
      analysis_results[[key]] <- run_analysis(
        cohort_data,
        cohort_name,
        window,
        seed = SEED + i * 10L + j
      )
    }
  }
  
  results <- bind_rows(lapply(analysis_results, `[[`, "results"))
  counts <- bind_rows(lapply(analysis_results, `[[`, "counts"))
  
  cat("\nCox HR and 95% CI:\n")
  print(
    results %>%
      select(
        cohort, analysis_window, subtype, model,
        HR, CI_low, CI_high, p, n, deaths
      ),
    n = Inf
  )
  
  cat("\nAnalysis group counts:\n")
  print(counts, n = Inf)
  
  write_schoenfeld_report(analysis_results, 180L)

  fmt_p_value <- function(p) {
    if (!is.finite(p)) return("—")
    if (p < 0.001) return("<0.001")
    sprintf("%.3f", p)
  }
  
  table6_long <- results %>%
    mutate(
      HR_display = ifelse(
        subtype == "NT",
        "1.00 (reference)",
        mapply(fmt_ci, HR, CI_low, CI_high)
      ),
      P_display = ifelse(subtype == "NT", "—", vapply(p, fmt_p_value, character(1)))
    ) %>%
    select(
      cohort, analysis_window, subtype, model, n, deaths,
      HR_display, P_display
    )
  
  table6_wide <- table6_long %>%
    tidyr::pivot_wider(
      id_cols = c(cohort, analysis_window, subtype, n, deaths),
      names_from = model,
      values_from = c(HR_display, P_display),
      names_glue = "{.value}_{model}"
    ) %>%
    mutate(
      cohort = factor(cohort, levels = c("Primary cohort", "Temporal validation cohort")),
      analysis_window = factor(analysis_window, levels = c("24h", "72h")),
      subtype = factor(subtype, levels = PLOT_LEVELS)
    ) %>%
    arrange(cohort, analysis_window, subtype) %>%
    transmute(
      Cohort = as.character(cohort),
      `Classification window` = sub("h$", " h", as.character(analysis_window)),
      Subphenotype = as.character(subtype),
      `No. of patients` = formatC(n, format = "d", big.mark = ""),
      `No. of deaths` = formatC(deaths, format = "d", big.mark = ""),
      `Unadjusted HR (95% CI)` = HR_display_Unadjusted,
      `Unadjusted p` = P_display_Unadjusted,
      `Adjusted HR (95% CI)` = HR_display_Adjusted,
      `Adjusted p` = P_display_Adjusted
    )
  
  export_word_table <- function(
    data, title, output_file, widths, notes,
    italic_headers = character(),
    merge_columns = character()
  ) {
    ft <- flextable::flextable(data)
    ft <- flextable::font(ft, fontname = "Arial", part = "all")
    ft <- flextable::fontsize(ft, size = 8, part = "all")
    ft <- flextable::fontsize(ft, size = 8.5, part = "header")
    ft <- flextable::bold(ft, bold = TRUE, part = "header")
    ft <- flextable::bold(ft, bold = FALSE, part = "body")
    for (column_name in merge_columns) {
      if (column_name %in% names(data)) {
        ft <- flextable::merge_v(ft, j = column_name, part = "body")
      }
    }
    for (header_name in italic_headers) {
      if (identical(header_name, "p")) {
        ft <- flextable::compose(
          ft, j = header_name, part = "header",
          value = flextable::as_paragraph(flextable::as_i("p"))
        )
      } else if (identical(header_name, "Unadjusted p")) {
        ft <- flextable::compose(
          ft, j = header_name, part = "header",
          value = flextable::as_paragraph(
            flextable::as_chunk("Unadjusted "), flextable::as_i("p")
          )
        )
      } else if (identical(header_name, "Adjusted p")) {
        ft <- flextable::compose(
          ft, j = header_name, part = "header",
          value = flextable::as_paragraph(
            flextable::as_chunk("Adjusted "), flextable::as_i("p")
          )
        )
      }
    }
    ft <- flextable::bold(ft, bold = TRUE, part = "header")
    ft <- flextable::align(ft, j = 1, align = "left", part = "all")
    if (ncol(data) > 1L) {
      ft <- flextable::align(ft, j = 2:ncol(data), align = "center", part = "all")
    }
    ft <- flextable::valign(ft, valign = "center", part = "all")
    ft <- flextable::padding(
      ft,
      padding.top = 2,
      padding.bottom = 2,
      padding.left = 2,
      padding.right = 2,
      part = "all"
    )
    for (j in seq_along(widths)) {
      ft <- flextable::width(ft, j = j, width = widths[[j]])
    }
    ft <- flextable::border_remove(ft)
    line <- officer::fp_border(color = "#000000", width = 0.8)
    ft <- flextable::hline_top(ft, border = line, part = "header")
    ft <- flextable::hline_bottom(ft, border = line, part = "header")
    ft <- flextable::hline_bottom(ft, border = line, part = "body")
    ft <- flextable::set_table_properties(
      ft,
      layout = "fixed",
      width = 1,
      align = "center",
      opts_word = list(split = FALSE, repeat_headers = TRUE)
    )
    
    doc <- officer::read_docx()
    doc <- officer::body_set_default_section(
      doc,
      value = officer::prop_section(
        page_size = officer::page_size(width = 11.69, height = 8.27, orient = "landscape"),
        page_margins = officer::page_mar(
          top = 0.45, bottom = 0.45, left = 0.45, right = 0.45,
          header = 0.2, footer = 0.2
        )
      )
    )
    title_style <- officer::fp_text(font.family = "Arial", font.size = 11, bold = TRUE)
    note_style <- officer::fp_text(font.family = "Arial", font.size = 7.5)
    italic_style <- officer::fp_text(font.family = "Arial", font.size = 7.5, italic = TRUE)
    doc <- officer::body_add_fpar(
      doc,
      officer::fpar(
        officer::ftext(title, title_style),
        fp_p = officer::fp_par(text.align = "left", padding.bottom = 4)
      )
    )
    doc <- officer::body_add_par(doc, "", style = "Normal")
    doc <- flextable::body_add_flextable(doc, value = ft)
    for (note in notes) {
      if (is.list(note) && identical(note$type, "italic_p")) {
        doc <- officer::body_add_fpar(
          doc,
          officer::fpar(
            officer::ftext(note$before, note_style),
            officer::ftext("p", italic_style),
            officer::ftext(note$after, note_style),
            fp_p = officer::fp_par(text.align = "left")
          )
        )
      } else {
        doc <- officer::body_add_fpar(
          doc,
          officer::fpar(
            officer::ftext(as.character(note), note_style),
            fp_p = officer::fp_par(text.align = "left")
          )
        )
      }
    }
    print(doc, target = output_file)
  }
  
  export_word_table(
    data = table6_wide,
    title = TABLE6_TITLE,
    output_file = TABLE6_FILE,
    widths = c(1.75, 1.00, 1.00, 0.75, 0.75, 1.80, 0.95, 1.80, 0.95),
    italic_headers = c("Unadjusted p", "Adjusted p"),
    merge_columns = c("Cohort", "Classification window"),
    notes = list(
      paste0(
        "Values are hazard ratios (HRs) with 95% confidence intervals. The number of patients and deaths are shown for each subphenotype. ",
        "NT was the reference category in each classification window."
      ),
      paste0(
        "Both analyses used delayed entry at the last valid temperature measurement within the corresponding classification window: ",
        "0–24 h for the 24-h model and 0–72 h for the 72-h model."
      ),
      paste0(
        "Adjusted models included age, sex, BMI, Charlson Comorbidity Index, baseline SOFA score, ",
        "five pathogen indicators (gram-negative, gram-positive, fungal, other, and culture-negative), ",
        "six infection-site indicators (abdominal, pulmonary, skin and soft tissue, bloodstream, urinary tract, ",
        "and central nervous system), and baseline WBC, hemoglobin, platelet count, lactate, and creatinine. Baseline SOFA score was defined as the maximum SOFA score within 0–24 hours after suspected infection. ",
        "Missing covariates were imputed using chained equations (20 imputations, 20 iterations; predictive mean matching for continuous ",
        "and logistic regression for binary variables). Event status, the left-truncated Nelson–Aalen cumulative hazard, entry time, ",
        "and subphenotype were included as predictors; estimates were pooled using Rubin's rules."
      ),
      list(
        type = "italic_p",
        before = "Unadjusted and adjusted Cox models are shown. ",
        after = " values are two-sided."
      ),
      paste0(
        "BMI, body mass index; CI, confidence interval; HR, hazard ratio; SOFA, Sequential Organ Failure Assessment; ",
        "WBC, white blood cell count; HSR, Hyperthermic slow resolvers; HFR, Hyperthermic fast resolvers; NT, Normothermic; HT, Hypothermic."
      )
    )
  )
  
  cat("\nSaved Word table:\n", TABLE6_FILE, "\n", sep = "")
  
  results$analysis_window <- factor(
    results$analysis_window,
    levels = c("24h", "72h")
  )
  results$subtype <- factor(results$subtype, levels = PLOT_LEVELS)
  results$model <- factor(
    results$model,
    levels = c("Unadjusted", "Adjusted")
  )
  
  AXIS_EXPANSION <- 1.40
  
  get_symmetric_radius <- function(window) {
    zz <- results[
      results$analysis_window == window &
        is.finite(results$CI_low) &
        is.finite(results$CI_high) &
        results$CI_low > 0 &
        results$CI_high > 0,
      ,
      drop = FALSE
    ]
    
    if (!nrow(zz)) return(log(1.50))
    radius <- max(abs(log(c(zz$CI_low, zz$CI_high))), na.rm = TRUE)
    max(radius * AXIS_EXPANSION, log(1.25))
  }
  
  get_axis_breaks <- function(radius) {
    limits <- exp(c(-radius, radius))
    
    if (radius <= log(1.42)) {
      ticks <- c(0.75, 0.85, 1.00, 1.15, 1.30)
    } else if (radius <= log(1.9)) {
      ticks <- c(0.60, 0.75, 1.00, 1.30, 1.60)
    } else if (radius <= log(2.7)) {
      ticks <- c(0.40, 0.60, 1.00, 1.50, 2.00)
    } else {
      ticks <- c(0.25, 0.50, 1.00, 2.00, 4.00)
    }
    
    ticks <- ticks[ticks >= limits[1] & ticks <= limits[2]]
    sort(unique(c(ticks, 1.00)))
  }
  
  make_forest <- function(cohort, window, panel_tag, panel_title, radius) {
    dd <- results[
      results$cohort == cohort &
        results$analysis_window == window,
      ,
      drop = FALSE
    ]
    if (!nrow(dd)) stop("No Cox results for: ", cohort, ", ", window)
    
    dd <- dd %>%
      mutate(
        y = as.numeric(subtype) +
          ifelse(model == "Unadjusted", 0.105, -0.105),
        numeric_ok = is.finite(HR) &
          is.finite(CI_low) &
          is.finite(CI_high) &
          HR > 0 &
          CI_low > 0 &
          CI_high > 0,
        is_ref = subtype == "NT"
      )
    
    axis_lim <- exp(c(-radius, radius))
    axis_breaks <- get_axis_breaks(radius)
    
    y_labels <- expression(
      bold("HT"),
      bold("NT"^"*"),
      bold("HFR"),
      bold("HSR")
    )
    
    ggplot(dd, aes(colour = model)) +
      geom_vline(
        xintercept = 1.00,
        linetype = "dashed",
        color = "#98A2AC",
        linewidth = 0.50
      ) +
      geom_hline(
        yintercept = c(1.5, 2.5, 3.5),
        linewidth = 0.25,
        colour = "#E7EAED"
      ) +
      geom_segment(
        data = dd[dd$numeric_ok & !dd$is_ref, , drop = FALSE],
        aes(x = CI_low, xend = CI_high, y = y, yend = y),
        linewidth = 0.80,
        lineend = "round"
      ) +
      geom_point(
        data = dd[dd$numeric_ok, , drop = FALSE],
        aes(x = HR, y = y),
        size = 2.35
      ) +
      scale_color_manual(
        values = c("Unadjusted" = COL_CRUDE, "Adjusted" = COL_ADJ),
        breaks = c("Unadjusted", "Adjusted"),
        drop = FALSE
      ) +
      scale_y_continuous(
        breaks = 1:4,
        labels = y_labels,
        limits = c(0.49, 4.48),
        expand = c(0, 0)
      ) +
      scale_x_log10(
        breaks = axis_breaks,
        labels = function(x) sprintf("%.2f", x),
        expand = c(0, 0)
      ) +
      coord_cartesian(
        xlim = axis_lim,
        clip = "on",
        expand = FALSE
      ) +
      labs(
        title = panel_title,
        tag = panel_tag,
        x = "Hazard ratio",
        y = NULL,
        colour = NULL
      ) +
      theme_classic(base_size = 9.5, base_family = FONT) +
      theme(
        plot.title.position = "panel",
        plot.title = element_text(
          family = TITLE_FONT,
          face = "bold",
          size = 10.5,
          color = "#18232F",
          hjust = 0.5,
          margin = margin(b = 3)
        ),
        plot.tag = element_text(
          family = TITLE_FONT,
          face = "bold",
          size = 10.5,
          color = "#18232F",
          hjust = 0,
          vjust = 1
        ),
        plot.tag.location = "plot",
        plot.tag.position = c(0.14, 0.995),
        plot.subtitle = element_blank(),
        plot.caption = element_blank(),
        axis.title.x = element_text(
          size = 9.5,
          face = "bold",
          margin = margin(t = 4)
        ),
        axis.text.x = element_text(size = 8.5, colour = "#29313A"),
        axis.text.y = element_text(
          size = 9.5,
          colour = "#222222",
          face = "bold",
          margin = margin(r = 4)
        ),
        axis.ticks.x = element_line(linewidth = 0.45),
        axis.ticks.y = element_blank(),
        axis.line.y = element_blank(),
        axis.line.x = element_line(
          linewidth = 0.50,
          colour = "#343D47"
        ),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "bottom",
        legend.text = element_text(size = 9, face = "bold"),
        legend.key.width = grid::unit(0.55, "cm"),
        legend.spacing.x = grid::unit(0.16, "cm"),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(t = 1, r = 0, b = 0, l = 0),
        plot.margin = margin(t = 3, r = 4, b = 3, l = 3)
      ) +
      guides(colour = guide_legend(
        override.aes = list(size = 2.5, linewidth = 0.8),
        nrow = 1,
        byrow = TRUE
      ))
  }
  
  # Fixed common log-scale axis for Figure 2 and Figure S4.
  radius24 <- log(1.80)
  radius72 <- radius24
  axis_limits <- exp(c(-radius24, radius24))
  if (any(is.finite(results$CI_low) & results$CI_low < axis_limits[1] |
          is.finite(results$CI_high) & results$CI_high > axis_limits[2], na.rm = TRUE)) {
    warning("A confidence interval extends beyond the fixed forest-plot axis limits.")
  }
  
  pA <- make_forest(
    "Primary cohort", "24h", "A",
    "24-h subphenotypes", radius24
  )
  pB <- make_forest(
    "Primary cohort", "72h", "B",
    "72-h subphenotypes", radius72
  )
  pC <- make_forest(
    "Temporal validation cohort", "24h", "C",
    "24-h subphenotypes", radius24
  )
  pD <- make_forest(
    "Temporal validation cohort", "72h", "D",
    "72-h subphenotypes", radius72
  )
  
  make_cohort_strip <- function(label_text) {
    ggplot() +
      annotate(
        "rect",
        xmin = 0.22,
        xmax = 1.78,
        ymin = -0.08,
        ymax = 2.08,
        fill = "#F4F6F8",
        colour = "#2A2A2A",
        linewidth = 0.55
      ) +
      annotate(
        "text",
        x = 1,
        y = 1,
        label = label_text,
        angle = 90,
        family = FONT,
        fontface = "bold",
        size = 3.0,
        colour = "#111111",
        hjust = 0.5,
        vjust = 0.5
      ) +
      coord_cartesian(
        xlim = c(0, 2),
        ylim = c(-0.12, 2.12),
        expand = FALSE,
        clip = "off"
      ) +
      theme_void() +
      theme(
        plot.margin = margin(0, 0, 0, 0),
        plot.background = element_rect(fill = "white", colour = NA)
      )
  }
  
  strip_primary <- make_cohort_strip("Primary cohort")
  strip_temporal <- make_cohort_strip("Temporal validation cohort")
  
  fig <- patchwork::wrap_plots(
    strip_primary, pA, pB,
    strip_temporal, pC, pD,
    ncol = 3,
    byrow = TRUE,
    widths = c(0.14, 1, 1.03),
    heights = c(1, 1)
  ) +
    patchwork::plot_layout(guides = "collect") &
    theme(
      legend.position = "bottom",
      plot.background = element_rect(fill = "white", colour = NA),
      text = element_text(family = FONT)
    )
  
  ggplot2::ggsave(
    filename = FIG4_FILE,
    plot = fig,
    width = FIG_WIDTH,
    height = FIG_HEIGHT,
    units = "in",
    device = grDevices::cairo_pdf,
    family = "Helvetica",
    bg = "white",
    limitsize = FALSE
  )
  
  print(fig)
  
  cat("\n", strrep("=", 65), "\nOUTPUT FILES\n",
      strrep("=", 65), "\n", sep = "")
  cat(
    FIG4_FILE, "\n",
    TABLE6_FILE, "\n",
    sep = ""
  )
  
  cat(
    "\nAnalysis definitions:\n",
    "24h: delayed entry at the last valid temperature measurement within 0-24h.\n",
    "72h: delayed entry at the last valid temperature measurement within 0-72h.\n",
    "Both models use SI as the common time scale and censor at SI+180 days.\n",
    "Adjusted models include age, sex, BMI, Charlson, baseline SOFA, five pathogen indicators ",
    "(gram-negative, gram-positive, fungal, other, and culture-negative), ",
    "six infection-site indicators, and five baseline laboratory variables.\n",
    "Baseline SOFA was defined as the maximum SOFA score within 0–24 hours after suspected infection.\n",
    "Missing covariates: MICE with 20 imputations and 20 iterations; PMM for continuous and logistic regression for binary variables. ",
    "The imputation model includes event status and the left-truncated Nelson-Aalen cumulative hazard; estimates are pooled using Rubin's rules.\n",
    sep = ""
  )
})


run_module("Table S7", {
  MAIN <- "mimiciv.csv"
  PRIMARY_ID_FILE <- "mimiciv2.csv"
  
  TABLE_TITLE <- "Table S7. Missingness of clinical variables across temperature-trajectory sepsis subphenotypes in the primary and temporal validation cohorts"
  OUT_FILE <- paste0(TABLE_TITLE, ".docx")
  
  GROUPS <- c("HSR", "HFR", "NT", "HT")
  MU <- 37.00390749
  SD <- 0.59453999
  TIME_COLS <- paste0("time", 1:72)
  TEMP_COLS <- paste0("temp", 1:72)
  
  CONTINUOUS_LABELS <- c(
    age = "Age, years", height = "Height, cm", weight = "Weight, kg",
    bmi = "Body mass index, kg/m²", charlson = "Charlson Comorbidity Index",
    sofa_baseline = "Baseline SOFA score", sofa_72h = "Maximum SOFA score within 72 hours",
    map_base = "Mean arterial pressure, mmHg", hr_base = "Heart rate, beats/min",
    rr_base = "Respiratory rate, breaths/min", temp_base = "Temperature, °C",
    wbc_base = "White blood cell count, ×10⁹/L", hb_base = "Hemoglobin, g/L",
    plt_base = "Platelet count, ×10⁹/L", lactate_base = "Lactate, mmol/L",
    creatinine_base = "Creatinine, mg/dL", glob_base = "Globulin, g/L",
    n_temp_hours = "Total valid hourly temperature observations",
    temp_day0_nhour = "Valid hourly temperature observations, D0",
    temp_day1_nhour = "Valid hourly temperature observations, D1",
    temp_day2_nhour = "Valid hourly temperature observations, D2",
    first_temp_hour = "Time to first valid temperature, hours",
    ivig_time_h = "Time to first IVIG administration, hours"
  )
  
  BINARY_LABELS <- c(
    sex = "Male sex, No. (%)",
    htn = "Hypertension, No. (%)", chf = "Congestive heart failure, No. (%)",
    cpd = "Chronic pulmonary disease, No. (%)", dm = "Diabetes mellitus, No. (%)",
    ckd = "Chronic kidney disease, No. (%)", liver_dz = "Chronic liver disease, No. (%)",
    met_cancer = "Metastatic cancer, No. (%)", immune_dys = "Potential immune dysfunction, No. (%)",
    mv_pre = "Prior mechanical ventilation, No. (%)",
    vaso_pre = "Prior vasoactive agent use, No. (%)", crrt_pre = "Prior CRRT, No. (%)",
    mv = "Mechanical ventilation within 72 hours, No. (%)",
    vaso = "Vasoactive agent use within 72 hours, No. (%)", crrt = "CRRT within 72 hours, No. (%)",
    culture_gn = "Gram-negative pathogen, No. (%)", culture_gp = "Gram-positive pathogen, No. (%)",
    culture_fungal = "Fungal pathogen, No. (%)", culture_other = "Other pathogen, No. (%)",
    culture_negative = "Negative culture, No. (%)",
    site_abd = "Abdominal infection, No. (%)", site_pna = "Pulmonary infection, No. (%)",
    site_ssti = "Skin and soft tissue infection, No. (%)", site_blood = "Bloodstream infection, No. (%)",
    site_urine = "Urinary tract infection, No. (%)", site_cns = "Central nervous system infection, No. (%)",
    multi_site = "Multiple infection sites, No. (%)",
    ivig_flag = "IVIG administration, No. (%)", hosp_death = "In-hospital mortality, No. (%)",
    icu_death = "ICU mortality, No. (%)", death_30d = "30-day all-cause mortality, No. (%)",
    death_180d = "180-day all-cause mortality, No. (%)"
  )
  
  SECTIONS <- list(
    "Demographics" = c("age", "sex", "height", "weight", "bmi"),
    "Comorbidities" = c("charlson", "htn", "chf", "cpd", "dm", "ckd", "liver_dz", "met_cancer", "immune_dys"),
    "Disease severity and organ support" = c("sofa_baseline", "sofa_72h", "mv_pre", "vaso_pre", "crrt_pre", "mv", "vaso", "crrt"),
    "Vital signs" = c("hr_base", "rr_base", "temp_base", "map_base"),
    "Laboratory measurements" = c("wbc_base", "hb_base", "plt_base", "lactate_base", "creatinine_base", "glob_base"),
    "Temperature data availability" = c("n_temp_hours", "temp_day0_nhour", "temp_day1_nhour", "temp_day2_nhour", "first_temp_hour"),
    "Microbiological characteristics" = c("culture_gn", "culture_gp", "culture_fungal", "culture_other", "culture_negative"),
    "Infection sites" = c("site_abd", "site_pna", "site_ssti", "site_blood", "site_urine", "site_cns", "multi_site"),
    "IVIG treatment" = c("ivig_flag", "ivig_time_h"),
    "Clinical outcomes" = c("icu_death", "hosp_death", "death_30d", "death_180d")
  )
  
  TABLE_VARIABLES <- unlist(SECTIONS, use.names = FALSE)
  UNLABELED_VARIABLES <- setdiff(TABLE_VARIABLES, c(names(CONTINUOUS_LABELS), names(BINARY_LABELS)))
  if (length(UNLABELED_VARIABLES)) stop("Missing variable labels: ", paste(UNLABELED_VARIABLES, collapse = ", "))
  
  missing_like <- function(x) {
    z <- toupper(trimws(as.character(x)))
    is.na(z) | z %in% c("", "NA", "N/A", "NULL", "NAN", "NONE", "MISSING", ".")
  }
  
  to_num <- function(x) {
    z <- trimws(as.character(x))
    z[missing_like(z)] <- NA_character_
    suppressWarnings(as.numeric(z))
  }
  
  to_bin <- function(x, variable) {
    z <- tolower(trimws(as.character(x)))
    z[missing_like(z)] <- NA_character_
    out <- rep(NA_real_, length(z))
    out[z %in% c("1", "1.0", "true", "t", "yes", "y", "positive", "male", "m")] <- 1
    out[z %in% c("0", "0.0", "false", "f", "no", "n", "negative", "female")] <- 0
    invalid <- !is.na(z) & is.na(out)
    if (any(invalid)) stop("Unexpected values in ", variable, ": ", paste(head(unique(z[invalid]), 10), collapse = ", "))
    out
  }
  
  if (!file.exists(MAIN) || !file.exists(PRIMARY_ID_FILE)) {
    stop("Place mimiciv.csv and mimiciv2.csv in the working directory.")
  }
  
  dat <- read_csv(MAIN, col_types = cols(.default = col_character()), na = character(), show_col_types = FALSE, progress = FALSE)
  primary_id_data <- read_csv(PRIMARY_ID_FILE, col_types = cols(.default = col_character()), na = character(), show_col_types = FALSE, progress = FALSE)
  names(dat) <- trimws(names(dat))
  names(primary_id_data) <- trimws(names(primary_id_data))
  
  required_vars <- unique(c("stay_id", TABLE_VARIABLES, TIME_COLS, TEMP_COLS))
  missing_cols <- setdiff(required_vars, names(dat))
  if (!"stay_id" %in% names(primary_id_data)) stop("mimiciv2.csv must contain stay_id.")
  if (length(missing_cols)) stop("Required columns are missing from mimiciv.csv: ", paste(missing_cols, collapse = ", "))
  
  dat$stay_id <- trimws(dat$stay_id)
  primary_id_data$stay_id <- trimws(primary_id_data$stay_id)
  
  if (any(is.na(dat$stay_id) | dat$stay_id == "") || anyDuplicated(dat$stay_id)) {
    stop("mimiciv.csv must contain one non-missing row per stay_id.")
  }
  
  primary_ids <- unique(primary_id_data$stay_id)
  primary_ids <- primary_ids[!is.na(primary_ids) & primary_ids != ""]
  
  primary_data_raw <- filter(dat, stay_id %in% primary_ids)
  temporal_data_raw <- filter(dat, !stay_id %in% primary_ids)
  
  classify_72h <- function(data) {
    temperature_long <- data %>%
      select(stay_id, all_of(TIME_COLS), all_of(TEMP_COLS)) %>%
      mutate(across(all_of(c(TIME_COLS, TEMP_COLS)), to_num)) %>%
      pivot_longer(
        cols = all_of(c(TIME_COLS, TEMP_COLS)),
        names_to = c(".value", "idx"),
        names_pattern = "^(time|temp)([0-9]+)$"
      ) %>%
      mutate(idx = as.integer(idx)) %>%
      filter(is.finite(time), is.finite(temp), time >= 0, time < 72, temp >= 32, temp <= 44)
    
    trajectory <- temperature_long %>%
      mutate(
        z = (temp - MU) / SD,
        HT = (z - (-0.89548 - 0.00298 * time + 0.00010 * time^2))^2,
        NT = (z - (-0.00667 + 0.00050 * time - 0.00001 * time^2))^2,
        HFR = (z - (1.35157 - 0.06946 * time + 0.00065 * time^2))^2,
        HSR = (z - (1.22203 - 0.00590 * time - 0.00007 * time^2))^2
      ) %>%
      group_by(stay_id) %>%
      summarise(
        e_HSR = sum(HSR), e_HFR = sum(HFR), e_NT = sum(NT), e_HT = sum(HT),
        .groups = "drop"
      )
    
    trajectory$class <- GROUPS[
      max.col(
        as.matrix(trajectory[c("e_HSR", "e_HFR", "e_NT", "e_HT")]) * -1,
        ties.method = "first"
      )
    ]
    
    select(trajectory, stay_id, class)
  }
  
  prepare_cohort <- function(raw_data, cohort_name) {
    cohort <- raw_data %>%
      left_join(classify_72h(raw_data), by = "stay_id") %>%
      filter(class %in% GROUPS)
    
    if (!nrow(cohort)) stop("No classified patients in ", cohort_name, ".")
    
    for (v in intersect(TABLE_VARIABLES, names(CONTINUOUS_LABELS))) {
      cohort[[v]] <- to_num(cohort[[v]])
    }
    
    for (v in intersect(TABLE_VARIABLES, names(BINARY_LABELS))) {
      cohort[[v]] <- to_bin(cohort[[v]], v)
    }
    
    cohort$class <- factor(cohort$class, levels = GROUPS)
    
    if (any(table(cohort$class) == 0)) {
      stop("A subphenotype is absent in ", cohort_name, ".")
    }
    
    cohort
  }
  
  primary_data <- prepare_cohort(primary_data_raw, "Primary cohort")
  temporal_data <- prepare_cohort(temporal_data_raw, "Temporal validation cohort")
  
  missing_pct <- function(data, variable) {
    x <- data[[variable]]
    
    if (variable == "ivig_time_h") {
      eligible <- !is.na(data$ivig_flag) & data$ivig_flag == 1
      x <- x[eligible]
    }
    
    if (!length(x)) return("—")
    
    missing <- is.na(x) | !is.finite(x)
    sprintf("%.1f%%", 100 * mean(missing))
  }
  
  variable_label <- function(variable) {
    if (variable %in% names(CONTINUOUS_LABELS)) {
      unname(CONTINUOUS_LABELS[[variable]])
    } else {
      sub(", No\\. \\(%\\)$", "", unname(BINARY_LABELS[[variable]]))
    }
  }
  
  build_missingness_table <- function(primary_data, temporal_data) {
    primary_groups <- setNames(
      lapply(GROUPS, function(g) filter(primary_data, class == g)),
      GROUPS
    )
    
    temporal_groups <- setNames(
      lapply(GROUPS, function(g) filter(temporal_data, class == g)),
      GROUPS
    )
    
    rows <- list()
    
    for (section_name in names(SECTIONS)) {
      
      section_row <- as.list(rep("", 10))
      names(section_row) <- c(
        "Characteristic",
        paste0("P_", GROUPS),
        paste0("T_", GROUPS),
        "Row_type"
      )
      
      section_row$Characteristic <- section_name
      section_row$Row_type <- "section"
      
      rows[[length(rows) + 1]] <- as_tibble(section_row)
      
      for (variable in SECTIONS[[section_name]]) {
        
        row <- list(Characteristic = variable_label(variable))
        
        for (g in GROUPS) {
          row[[paste0("P_", g)]] <- missing_pct(primary_groups[[g]], variable)
        }
        
        for (g in GROUPS) {
          row[[paste0("T_", g)]] <- missing_pct(temporal_groups[[g]], variable)
        }
        
        row$Row_type <- "data"
        rows[[length(rows) + 1]] <- as_tibble(row)
      }
    }
    
    bind_rows(rows)
  }
  
  table_data <- build_missingness_table(primary_data, temporal_data)
  output_data <- select(table_data, -Row_type)
  
  format_n <- function(x) {
    format(as.integer(x), big.mark = "", scientific = FALSE, trim = TRUE)
  }
  
  primary_n <- nrow(primary_data)
  temporal_n <- nrow(temporal_data)
  
  primary_group_n <- vapply(
    GROUPS,
    function(g) sum(primary_data$class == g),
    numeric(1)
  )
  
  temporal_group_n <- vapply(
    GROUPS,
    function(g) sum(temporal_data$class == g),
    numeric(1)
  )
  
  ft <- flextable(output_data)
  
  ft <- set_header_labels(
    ft,
    Characteristic = "Characteristic",
    P_HSR = paste0("HSR\n(n = ", format_n(primary_group_n[["HSR"]]), ")"),
    P_HFR = paste0("HFR\n(n = ", format_n(primary_group_n[["HFR"]]), ")"),
    P_NT = paste0("NT\n(n = ", format_n(primary_group_n[["NT"]]), ")"),
    P_HT = paste0("HT\n(n = ", format_n(primary_group_n[["HT"]]), ")"),
    T_HSR = paste0("HSR\n(n = ", format_n(temporal_group_n[["HSR"]]), ")"),
    T_HFR = paste0("HFR\n(n = ", format_n(temporal_group_n[["HFR"]]), ")"),
    T_NT = paste0("NT\n(n = ", format_n(temporal_group_n[["NT"]]), ")"),
    T_HT = paste0("HT\n(n = ", format_n(temporal_group_n[["HT"]]), ")")
  )
  
  ft <- add_header_row(
    ft,
    values = c(
      "",
      paste0("Primary cohort\n(N = ", format_n(primary_n), ")"),
      paste0("Temporal validation cohort\n(N = ", format_n(temporal_n), ")")
    ),
    colwidths = c(1, 4, 4),
    top = TRUE
  )
  
  ft <- font(ft, fontname = "Arial", part = "all")
  ft <- fontsize(ft, size = 8.5, part = "all")
  ft <- fontsize(ft, size = 9, part = "header")
  ft <- bold(ft, bold = TRUE, part = "header")
  ft <- bold(ft, bold = FALSE, part = "body")
  
  section_rows <- which(table_data$Row_type == "section")
  
  for (i in section_rows) {
    ft <- merge_at(ft, i = i, j = 1:9, part = "body")
    ft <- bold(ft, i = i, j = 1, bold = TRUE, part = "body")
  }
  
  ft <- align(ft, j = 1, align = "left", part = "all")
  ft <- align(ft, j = 2:9, align = "center", part = "all")
  ft <- valign(ft, valign = "center", part = "all")
  
  ft <- padding(
    ft,
    padding.top = 2.5,
    padding.bottom = 2.5,
    padding.left = 3,
    padding.right = 3,
    part = "all"
  )
  
  data_rows <- which(table_data$Row_type == "data")
  
  if (length(data_rows)) {
    ft <- padding(ft, i = data_rows, j = 1, padding.left = 7, part = "body")
  }
  
  ft <- width(ft, j = 1, width = 2.85)
  ft <- width(ft, j = 2:9, width = 0.99)
  
  ft <- border_remove(ft)
  
  line <- fp_border(color = "#000000", width = 0.8)
  
  ft <- hline_top(ft, border = line, part = "header")
  ft <- hline_bottom(ft, border = line, part = "header")
  ft <- hline_bottom(ft, border = line, part = "body")
  
  ft <- set_table_properties(
    ft,
    layout = "fixed",
    width = 1,
    align = "center",
    opts_word = list(split = FALSE, repeat_headers = TRUE)
  )
  
  doc <- read_docx()
  
  doc <- body_set_default_section(
    doc,
    value = prop_section(
      page_size = page_size(width = 11.69, height = 8.27, orient = "landscape"),
      page_margins = page_mar(
        top = 0.45,
        bottom = 0.45,
        left = 0.45,
        right = 0.45,
        header = 0.2,
        footer = 0.2
      )
    )
  )
  
  doc <- body_add_fpar(
    doc,
    fpar(
      ftext(
        TABLE_TITLE,
        fp_text(font.family = "Arial", font.size = 10.5, bold = TRUE)
      ),
      fp_p = fp_par(text.align = "left", padding.bottom = 4)
    )
  )
  
  doc <- body_add_par(doc, "", style = "Normal")
  doc <- body_add_flextable(doc, value = ft)
  
  doc <- body_add_fpar(
    doc,
    fpar(
      ftext(
        "Values are percentages of patients with missing data within each cohort and subphenotype. Baseline SOFA score was defined as the maximum SOFA score within 0–24 hours after suspected infection. Missingness for time to first IVIG administration was assessed among IVIG recipients. HSR, Hyperthermic slow resolvers; HFR, Hyperthermic fast resolvers; NT, Normothermic; HT, Hypothermic; SOFA, Sequential Organ Failure Assessment; CRRT, continuous renal replacement therapy; IVIG, intravenous immunoglobulin; ICU, intensive care unit.",
        fp_text(font.family = "Arial", font.size = 7.5)
      ),
      fp_p = fp_par(text.align = "left")
    )
  )
  
  print(doc, target = OUT_FILE)
})


run_module("Tables S8–S11", {
  MAIN_FILE <- "mimiciv.csv"
  PRIMARY_ID_FILE <- "mimiciv2.csv"
  
  TABLE8_TITLE <- paste0(
    "Table S8. Temperature measurement timing and frequency across ",
    "temperature-trajectory sepsis subphenotypes in the primary and temporal validation cohorts"
  )
  TABLE9_TITLE <- paste0(
    "Table S9. Fixed 24-h and 72-h landmark Cox sensitivity analyses of 30-day and 180-day ",
    "all-cause mortality across temperature-trajectory sepsis subphenotypes in the primary ",
    "and temporal validation cohorts"
  )
  TABLE8_FILE <- paste0(TABLE8_TITLE, ".docx")
  TABLE9_FILE <- paste0(TABLE9_TITLE, ".docx")
  
  MIMIC_MEAN <- 37.00390749
  MIMIC_SD <- 0.59453999
  SUBTYPES <- c("HSR", "HFR", "NT", "HT")
  FACTOR_LEVELS <- c("NT", "HSR", "HFR", "HT")
  TABLE_LEVELS <- c("HT", "NT", "HFR", "HSR")
  COHORT_LEVELS <- c("Primary cohort", "Temporal validation cohort")
  MI_M <- 20L
  MI_MAXIT <- 20L
  SEED <- 20260101L
  
  covariates <- c(
    "sex", "age", "bmi", "charlson", "sofa_baseline",
    "wbc_base", "hb_base", "plt_base", "lactate_base", "creatinine_base",
    "culture_gn", "culture_gp", "culture_fungal", "culture_other",
    "culture_negative",
    "site_abd", "site_pna", "site_ssti", "site_blood",
    "site_urine", "site_cns"
  )
  binary_covariates <- c(
    "sex", "culture_gn", "culture_gp", "culture_fungal", "culture_other",
    "culture_negative", "site_abd", "site_pna", "site_ssti", "site_blood",
    "site_urine", "site_cns"
  )
  continuous_covariates <- setdiff(covariates, binary_covariates)
  
  missing_like <- function(x) {
    z <- trimws(as.character(x))
    is.na(z) | toupper(z) %in% c("", "NA", "N/A", "NULL", "NAN", "NONE", "MISSING", ".")
  }
  
  to_num <- function(x) {
    z <- trimws(as.character(x))
    z[missing_like(z)] <- NA_character_
    suppressWarnings(as.numeric(z))
  }
  
  to_bin <- function(x, variable) {
    z <- tolower(trimws(as.character(x)))
    z[missing_like(z)] <- NA_character_
    out <- rep(NA_real_, length(z))
    out[z %in% c("1", "1.0", "true", "t", "yes", "y", "male", "m", "positive")] <- 1
    out[z %in% c("0", "0.0", "false", "f", "no", "n", "female", "negative")] <- 0
    bad <- !missing_like(z) & is.na(out)
    if (any(bad)) {
      stop("Unrecognized binary values in ", variable, ": ",
           paste(unique(z[bad]), collapse = ", "))
    }
    out
  }
  
  parse_datetime <- function(x) {
    z <- trimws(as.character(x))
    z[missing_like(z)] <- NA_character_
    out <- as.POSIXct(rep(NA_real_, length(z)), origin = "1970-01-01", tz = "UTC")
    for (fmt in c("%Y-%m-%d %H:%M:%S", "%Y-%m-%d %H:%M", "%Y-%m-%d")) {
      ii <- which(is.na(out) & !is.na(z))
      if (!length(ii)) break
      out[ii] <- as.POSIXct(z[ii], format = fmt, tz = "UTC")
    }
    out
  }
  
  safe_quantile <- function(x, p) {
    x <- x[is.finite(x)]
    if (!length(x)) return(NA_real_)
    as.numeric(stats::quantile(x, probs = p, na.rm = TRUE, names = FALSE))
  }
  
  fmt_med_iqr <- function(x, digits = 1L) {
    x <- x[is.finite(x)]
    if (!length(x)) return("—")
    z <- c(stats::median(x), safe_quantile(x, 0.25), safe_quantile(x, 0.75))
    paste0(
      formatC(z[1], format = "f", digits = digits, big.mark = ""),
      " [",
      formatC(z[2], format = "f", digits = digits, big.mark = ""),
      "–",
      formatC(z[3], format = "f", digits = digits, big.mark = ""),
      "]"
    )
  }
  
  fmt_n <- function(x) format(as.integer(x), big.mark = "", scientific = FALSE, trim = TRUE)
  
  fmt_ci <- function(hr, low, high, reference = FALSE) {
    if (reference) return("1.00 (reference)")
    if (!all(is.finite(c(hr, low, high)))) return("Not estimable")
    sprintf("%.2f (%.2f–%.2f)", hr, low, high)
  }
  
  fmt_p <- function(p) {
    if (!is.finite(p)) return("—")
    if (p < 0.001) return("<0.001")
    sprintf("%.3f", p)
  }
  
  if (!file.exists(MAIN_FILE)) stop("Cannot find ", MAIN_FILE)
  if (!file.exists(PRIMARY_ID_FILE)) stop("Cannot find ", PRIMARY_ID_FILE)
  
  raw <- readr::read_csv(
    MAIN_FILE, col_types = readr::cols(.default = readr::col_character()),
    na = character(), show_col_types = FALSE, progress = FALSE
  )
  primary_ids_data <- readr::read_csv(
    PRIMARY_ID_FILE, col_types = readr::cols(.default = readr::col_character()),
    na = character(), show_col_types = FALSE, progress = FALSE
  )
  names(raw) <- trimws(names(raw))
  names(primary_ids_data) <- trimws(names(primary_ids_data))
  
  required <- c(
    "stay_id", "si_time", "death_time", "death_30d", "death_180d", covariates
  )
  missing_columns <- setdiff(required, names(raw))
  if (length(missing_columns)) {
    stop("Missing columns in mimiciv.csv: ", paste(missing_columns, collapse = ", "))
  }
  if (!"stay_id" %in% names(primary_ids_data)) {
    stop("mimiciv2.csv must contain stay_id.")
  }
  
  raw$stay_id <- trimws(as.character(raw$stay_id))
  primary_ids_data$stay_id <- trimws(as.character(primary_ids_data$stay_id))
  if (any(missing_like(raw$stay_id)) || anyDuplicated(raw$stay_id)) {
    stop("mimiciv.csv must contain one unique, non-missing row per stay_id.")
  }
  primary_ids <- unique(primary_ids_data$stay_id[!missing_like(primary_ids_data$stay_id)])
  raw$cohort <- ifelse(raw$stay_id %in% primary_ids,
                       "Primary cohort", "Temporal validation cohort")
  raw$cohort <- factor(raw$cohort, levels = COHORT_LEVELS)
  cat("\nCohort distribution:\n")
  print(table(raw$cohort, useNA = "ifany"))
  
  time_ids <- as.integer(sub("^time", "", grep("^time[0-9]+$", names(raw), value = TRUE)))
  temp_ids <- as.integer(sub("^temp", "", grep("^temp[0-9]+$", names(raw), value = TRUE)))
  if (!setequal(time_ids, temp_ids)) stop("timeN and tempN columns are not fully paired.")
  ids <- sort(intersect(time_ids, temp_ids))
  if (!length(ids)) stop("No paired timeN/tempN columns were found.")
  time_cols <- paste0("time", ids)
  temp_cols <- paste0("temp", ids)
  
  tlong <- raw %>%
    select(stay_id, all_of(time_cols), all_of(temp_cols)) %>%
    mutate(across(all_of(c(time_cols, temp_cols)), to_num)) %>%
    pivot_longer(
      cols = all_of(c(time_cols, temp_cols)),
      names_to = c(".value", "idx"),
      names_pattern = "^(time|temp)([0-9]+)$"
    ) %>%
    mutate(idx = as.integer(idx)) %>%
    filter(is.finite(time), is.finite(temp), time >= 0, time < 72, temp >= 32, temp <= 44) %>%
    arrange(stay_id, time, idx) %>%
    mutate(
      z = (temp - MIMIC_MEAN) / MIMIC_SD,
      e_HT = (z - (-0.89548 - 0.00298 * time + 0.00010 * time^2))^2,
      e_NT = (z - (-0.00667 + 0.00050 * time - 0.00001 * time^2))^2,
      e_HFR = (z - (1.35157 - 0.06946 * time + 0.00065 * time^2))^2,
      e_HSR = (z - (1.22203 - 0.00590 * time - 0.00007 * time^2))^2
    )
  
  observation_counts <- tlong %>%
    group_by(stay_id) %>%
    summarise(
      n_0_24 = sum(time >= 0 & time < 24),
      n_24_72 = sum(time >= 24 & time < 72),
      .groups = "drop"
    )
  
  classify_at <- function(hours) {
    tlong %>%
      filter(time < hours) %>%
      group_by(stay_id) %>%
      summarise(
        e_HT = sum(e_HT), e_NT = sum(e_NT), e_HFR = sum(e_HFR), e_HSR = sum(e_HSR),
        .groups = "drop"
      ) %>%
      mutate(
        best = pmin(e_HT, e_NT, e_HFR, e_HSR),
        subtype = case_when(
          best == e_HT ~ "HT", best == e_NT ~ "NT",
          best == e_HFR ~ "HFR", best == e_HSR ~ "HSR",
          TRUE ~ NA_character_
        )
      ) %>%
      select(stay_id, subtype)
  }
  
  class24 <- classify_at(24) %>% rename(class24 = subtype)
  class72 <- classify_at(72) %>% rename(class72 = subtype)
  dat <- raw %>%
    left_join(observation_counts, by = "stay_id") %>%
    left_join(class24, by = "stay_id") %>%
    left_join(class72, by = "stay_id")
  dat$n_0_24[is.na(dat$n_0_24)] <- 0L
  dat$n_24_72[is.na(dat$n_24_72)] <- 0L
  stopifnot(nrow(dat) == nrow(raw), !anyDuplicated(dat$stay_id))
  
  cat("\nTemperature observation eligibility:\n")
  print(dat %>% summarise(
    total = n(),
    eligible_24h = sum(n_0_24 >= 3 & !is.na(class24)),
    eligible_72h = sum(n_0_24 >= 3 & n_24_72 >= 3 & !is.na(class72))
  ))
  
  si_dt <- parse_datetime(dat$si_time)
  death_dt <- parse_datetime(dat$death_time)
  death_days <- as.numeric(difftime(death_dt, si_dt, units = "days"))
  event30 <- to_bin(dat$death_30d, "death_30d")
  event180 <- to_bin(dat$death_180d, "death_180d")
  
  if (anyNA(event30) || anyNA(event180)) {
    stop("death_30d and death_180d must be complete for the landmark analyses.")
  }
  if (any(event30 == 1 & event180 != 1)) {
    stop("Inconsistent outcomes: every 30-day death must also be a 180-day death.")
  }
  if (any(is.finite(death_days) & death_days <= 0, na.rm = TRUE)) {
    stop("death_time must be later than si_time when both are available.")
  }
  
  check_endpoint <- function(event, horizon, label) {
    bad_event <- which(event == 1 & (is.na(death_days) | !is.finite(death_days) |
                                       death_days <= 0 | death_days > horizon))
    bad_nonevent <- which(event == 0 & is.finite(death_days) & death_days <= horizon)
    if (length(bad_event) || length(bad_nonevent)) {
      bad <- unique(c(bad_event, bad_nonevent))
      print(head(data.frame(
        stay_id = dat$stay_id[bad], si_time = dat$si_time[bad],
        death_time = dat$death_time[bad], death_days = death_days[bad],
        event = event[bad]
      ), 20))
      stop(label, " mortality indicator conflicts with death_time and si_time.")
    }
  }
  check_endpoint(event30, 30, "30-day")
  check_endpoint(event180, 180, "180-day")
  
  dat$si_dt <- si_dt
  dat$death_days <- death_days
  dat$event_30d <- event30
  dat$event_180d <- event180
  for (nm in continuous_covariates) dat[[nm]] <- to_num(dat[[nm]])
  for (nm in binary_covariates) dat[[nm]] <- to_bin(dat[[nm]], nm)
  
  measurement_summary <- function(cutoff, window_label) {
    tlong %>%
      filter(time < cutoff) %>%
      group_by(stay_id) %>%
      summarise(
        first_time_h = min(time),
        last_time_h = max(time),
        n_measurements = n(),
        mean_interval_h = if (n() > 1L) mean(diff(time)) else NA_real_,
        .groups = "drop"
      ) %>%
      mutate(measurement_window = window_label)
  }
  
  measure24 <- measurement_summary(24, "24h")
  measure72 <- measurement_summary(72, "72h")
  
  s8_24 <- dat %>%
    filter(n_0_24 >= 3, !is.na(class24)) %>%
    left_join(measure24, by = "stay_id") %>%
    transmute(
      cohort, classification_window = "24h", subtype = class24,
      first_time_h, last_time_h, n_measurements, mean_interval_h
    )
  s8_72 <- dat %>%
    filter(n_0_24 >= 3, n_24_72 >= 3, !is.na(class72)) %>%
    left_join(measure72, by = "stay_id") %>%
    transmute(
      cohort, classification_window = "72h", subtype = class72,
      first_time_h, last_time_h, n_measurements, mean_interval_h
    )
  
  s8_long <- bind_rows(s8_24, s8_72)
  if (!nrow(s8_long)) stop("No patients meet the temperature criteria for Table S8.")
  
  kw_p <- function(d, variable) {
    keep <- is.finite(d[[variable]]) & !is.na(d$subtype)
    x <- d[[variable]][keep]
    g <- droplevels(factor(d$subtype[keep], levels = FACTOR_LEVELS))
    if (nlevels(g) < 2L || length(unique(x)) < 2L) return(NA_real_)
    tryCatch(stats::kruskal.test(x, g)$p.value, error = function(e) NA_real_)
  }
  
  s8_tests <- s8_long %>%
    group_by(cohort, classification_window) %>%
    group_modify(~ tibble(
      p_first = kw_p(.x, "first_time_h"),
      p_last = kw_p(.x, "last_time_h"),
      p_count = kw_p(.x, "n_measurements"),
      p_interval = kw_p(.x, "mean_interval_h")
    )) %>%
    ungroup()
  
  table8_data <- s8_long %>%
    group_by(cohort, classification_window, subtype) %>%
    summarise(
      n = n(),
      first_display = fmt_med_iqr(first_time_h, 1),
      last_display = fmt_med_iqr(last_time_h, 1),
      count_display = fmt_med_iqr(n_measurements, 1),
      interval_display = fmt_med_iqr(mean_interval_h, 1),
      .groups = "drop"
    ) %>%
    left_join(s8_tests, by = c("cohort", "classification_window")) %>%
    mutate(
      cohort = factor(cohort, levels = COHORT_LEVELS),
      classification_window = factor(classification_window, levels = c("24h", "72h")),
      subtype = factor(subtype, levels = TABLE_LEVELS)
    ) %>%
    arrange(cohort, classification_window, subtype) %>%
    transmute(
      Cohort = as.character(cohort),
      `Classification window` = sub("h$", " h", as.character(classification_window)),
      Subphenotype = as.character(subtype),
      `No. of patients` = fmt_n(n),
      `First valid measurement, h` = first_display,
      p_first = vapply(p_first, fmt_p, character(1)),
      `Last valid measurement, h` = last_display,
      p_last = vapply(p_last, fmt_p, character(1)),
      `No. of valid measurements` = count_display,
      p_count = vapply(p_count, fmt_p, character(1)),
      `Mean interval between measurements, h` = interval_display,
      p_interval = vapply(p_interval, fmt_p, character(1))
    )
  
  cat("\nTable S8 measurement distributions:\n")
  print(table8_data, n = Inf)
  
  fit_cox_safely <- function(formula, data) {
    tryCatch(
      suppressWarnings(survival::coxph(
        formula, data = data, ties = "efron", singular.ok = TRUE,
        model = TRUE, x = TRUE, control = survival::coxph.control(iter.max = 40)
      )),
      error = function(e) {
        warning("Cox model failed: ", conditionMessage(e))
        NULL
      }
    )
  }
  
  get_beta_se <- function(fit, term) {
    bad <- list(beta = NA_real_, se = NA_real_)
    if (is.null(fit)) return(bad)
    sm <- tryCatch(summary(fit)$coefficients, error = function(e) NULL)
    if (is.null(sm) || !term %in% rownames(sm)) return(bad)
    se_name <- if ("robust se" %in% colnames(sm)) "robust se" else "se(coef)"
    beta <- as.numeric(sm[term, "coef"])
    se <- as.numeric(sm[term, se_name])
    if (!is.finite(beta) || !is.finite(se) || se <= 0) return(bad)
    list(beta = beta, se = se)
  }
  
  single_cox_result <- function(fit, term) {
    z <- get_beta_se(fit, term)
    if (!is.finite(z$beta)) return(c(HR = NA_real_, low = NA_real_, high = NA_real_, p = NA_real_))
    c(
      HR = exp(z$beta),
      low = exp(z$beta - qnorm(0.975) * z$se),
      high = exp(z$beta + qnorm(0.975) * z$se),
      p = 2 * pnorm(abs(z$beta / z$se), lower.tail = FALSE)
    )
  }
  
  pool_cox_term <- function(model_list, term) {
    estimates <- lapply(model_list, get_beta_se, term = term)
    beta <- vapply(estimates, `[[`, numeric(1), "beta")
    se <- vapply(estimates, `[[`, numeric(1), "se")
    if (length(beta) != MI_M || any(!is.finite(beta)) || any(!is.finite(se)) || any(se <= 0)) {
      return(c(HR = NA_real_, low = NA_real_, high = NA_real_, p = NA_real_))
    }
    pooled <- mice::pool.scalar(Q = beta, U = se^2, n = Inf, k = 1, rule = "rubin1987")
    if (!is.finite(pooled$qbar) || !is.finite(pooled$t) || pooled$t <= 0) {
      return(c(HR = NA_real_, low = NA_real_, high = NA_real_, p = NA_real_))
    }
    pooled_se <- sqrt(pooled$t)
    critical <- if (is.finite(pooled$df) && pooled$df > 0) qt(0.975, df = pooled$df) else qnorm(0.975)
    p_value <- if (is.finite(pooled$df) && pooled$df > 0) {
      2 * pt(abs(pooled$qbar / pooled_se), df = pooled$df, lower.tail = FALSE)
    } else {
      2 * pnorm(abs(pooled$qbar / pooled_se), lower.tail = FALSE)
    }
    c(
      HR = exp(pooled$qbar),
      low = exp(pooled$qbar - critical * pooled_se),
      high = exp(pooled$qbar + critical * pooled_se),
      p = p_value
    )
  }
  
  nelson_aalen <- function(d) {
    event_times <- sort(unique(d$followup_days[d$event == 1]))
    if (!length(event_times)) return(rep(0, nrow(d)))
    increments <- vapply(event_times, function(t) {
      n_risk <- sum(d$followup_days >= t)
      n_event <- sum(d$event == 1 & d$followup_days == t)
      if (n_risk < 1L) NA_real_ else n_event / n_risk
    }, numeric(1))
    if (any(!is.finite(increments))) stop("Could not calculate the Nelson-Aalen estimator.")
    cumulative_hazard <- cumsum(increments)
    index <- findInterval(d$followup_days, event_times)
    out <- numeric(nrow(d))
    use <- index > 0L
    out[use] <- cumulative_hazard[index[use]]
    out
  }
  
  get_completed_datasets <- function(d, seed) {
    nmiss <- colSums(is.na(d[, covariates, drop = FALSE]))
    if (!any(nmiss > 0)) return(rep(list(d), MI_M))
    
    impdata <- d[, covariates, drop = FALSE]
    impdata$event_predictor <- as.numeric(d$event)
    impdata$na_hazard_predictor <- nelson_aalen(d)
    impdata$subtype_predictor <- droplevels(factor(d$subtype))
    
    methods <- mice::make.method(impdata)
    methods[] <- ""
    for (nm in covariates[nmiss > 0]) {
      observed <- unique(impdata[[nm]][!is.na(impdata[[nm]])])
      if (!length(observed)) stop("Covariate has no observed values: ", nm)
      if (length(observed) == 1L) {
        impdata[[nm]][is.na(impdata[[nm]])] <- observed[1]
      } else {
        methods[nm] <- if (nm %in% binary_covariates) "logreg" else "pmm"
      }
    }
    need_impute <- names(methods)[methods != ""]
    if (!length(need_impute)) return(rep(list(d), MI_M))
    
    predictor_candidates <- names(impdata)[vapply(
      impdata, function(x) length(unique(x[!is.na(x)])) > 1L, logical(1)
    )]
    predictors <- mice::make.predictorMatrix(impdata)
    predictors[,] <- 0L
    predictors[need_impute, predictor_candidates] <- 1L
    diag(predictors) <- 0L
    
    cat("MICE: ", MI_M, " imputations; ", MI_MAXIT,
        " iterations; PMM for continuous and logistic regression for binary covariates.\n", sep = "")
    imp <- mice::mice(
      data = impdata, m = MI_M, maxit = MI_MAXIT, method = methods,
      predictorMatrix = predictors, remove.constant = TRUE,
      remove.collinear = TRUE, seed = seed, printFlag = FALSE
    )
    if (!is.null(imp$loggedEvents) && nrow(imp$loggedEvents)) {
      message("MICE logged events were recorded; inspect imp$loggedEvents if needed.")
    }
    lapply(seq_len(MI_M), function(i) {
      completed_data <- mice::complete(imp, action = i)
      completed <- d
      for (nm in covariates) completed[[nm]] <- completed_data[[nm]]
      if (anyNA(completed[, covariates, drop = FALSE])) {
        stop("Missing covariates remain after imputation ", i, ".")
      }
      completed
    })
  }
  
  make_landmark_dataset <- function(d, window, horizon, event_name) {
    landmark_days <- if (window == "24h") 1 else if (window == "72h") 3 else NA_real_
    if (!is.finite(landmark_days)) stop("Unknown landmark window: ", window)
    
    event <- d[[event_name]]
    exit_days <- ifelse(event == 1, d$death_days, horizon)
    
    if (window == "24h") {
      eligible <- d$n_0_24 >= 3 & !is.na(d$class24)
      subtype <- d$class24
    } else {
      eligible <- d$n_0_24 >= 3 & d$n_24_72 >= 3 & !is.na(d$class72)
      subtype <- d$class72
    }
    
    alive_at_landmark <- event == 0 | (event == 1 & is.finite(d$death_days) & d$death_days > landmark_days)
    keep <- eligible & alive_at_landmark & !is.na(d$si_dt) & !is.na(event) &
      is.finite(exit_days) & exit_days > landmark_days
    
    dd <- d[keep, , drop = FALSE]
    dd$event <- as.numeric(event[keep])
    dd$subtype <- factor(subtype[keep], levels = FACTOR_LEVELS)
    dd$followup_days <- exit_days[keep] - landmark_days
    dd$landmark_days <- landmark_days
    dd <- dd[is.finite(dd$followup_days) & dd$followup_days > 0 & !is.na(dd$subtype), , drop = FALSE]
    dd
  }
  
  # S10/S11: use S9's exact risk set and completed covariates. Only the
  # subphenotype coefficients vary by period; adjustment effects are shared.
  piecewise_landmark <- function(dd, completed, cohort_name, window, horizon) {
    if (!"subject_id" %in% names(dd) || any(missing_like(dd$subject_id))) {
      stop("Patient-clustered inference requires a complete subject_id.")
    }
    landmark <- unique(dd$landmark_days)
    stopifnot(length(landmark) == 1L, horizon %in% c(30, 180), length(completed) == MI_M)
    cuts <- (if (horizon == 30) 7 else c(7, 30)) - landmark
    periods <- seq_len(length(cuts) + 1L)
    groups <- setdiff(FACTOR_LEVELS, "NT")

    # Follow-up in S9 is measured from the landmark. Split once, keeping
    # deaths exactly on days 7 and 30 in the period ending on that day.
    base <- data.frame(row_index = seq_len(nrow(dd)), subject_id = trimws(dd$subject_id),
                       subtype = dd$subtype, followup_days = dd$followup_days, event = dd$event)
    split_data <- survival::survSplit(
      Surv(followup_days, event) ~ ., data = base, cut = cuts,
      start = "t0", end = "t1", episode = "period"
    )
    expected <- vapply(c(0, cuts), function(t) sum(dd$followup_days > t), integer(1))
    stopifnot(sum(split_data$event) == sum(dd$event),
              all(tabulate(split_data$period, nbins = length(periods)) == expected),
              all(split_data$t1 > split_data$t0))
    # First-period log HR plus later-period differences from that log HR.
    keys <- outer(groups, periods, function(s, j) paste0("effect_", s, "_", j))
    rownames(keys) <- groups
    for (s in groups) {
      member <- split_data$subtype == s
      for (j in periods) {
        split_data[[keys[s, j]]] <- as.numeric(member & (j == 1L | split_data$period == j))
      }
    }
    effects <- as.vector(keys)
    formula_pw <- reformulate(c(effects, covariates), response = "Surv(t0, t1, event)")
    estimates <- lapply(completed, function(x) {
      stopifnot(identical(x$stay_id, dd$stay_id))
      z <- cbind(split_data, x[split_data$row_index, covariates, drop = FALSE])
      fit <- survival::coxph(formula_pw, data = z, ties = "efron", cluster = subject_id,
                             robust = TRUE, na.action = na.fail)
      b <- coef(fit)[effects]
      v <- vcov(fit)[effects, effects, drop = FALSE]
      if (is.null(fit$naive.var) || any(!is.finite(b)) || any(!is.finite(v))) {
        stop("Invalid clustered piecewise model: ", cohort_name, " / ", window, " / ", horizon)
      }
      list(b = b, v = v)
    })

    # Rubin total covariance for joint Wald tests; pool each scalar contrast
    # on the log scale, accounting for covariance between model coefficients.
    m <- length(estimates)
    B <- do.call(cbind, lapply(estimates, function(x) x$b))
    beta <- rowMeans(B)
    V <- Reduce("+", lapply(estimates, function(x) x$v)) / m + (1 + 1/m) * cov(t(B))
    wald_p <- function(idx) {
      b <- beta[idx]
      chi <- drop(crossprod(b, solve(V[idx, idx, drop = FALSE], b)))
      pchisq(chi, df = length(idx), lower.tail = FALSE)
    }
    contrast <- function(idx) {
      q <- colSums(B[idx, , drop = FALSE])
      u <- vapply(estimates, function(x) sum(x$v[idx, idx, drop = FALSE]), numeric(1))
      a <- mice::pool.scalar(q, u, n = Inf, k = 1)
      se <- sqrt(a$t)
      stopifnot(is.finite(se), se > 0, abs(a$t - sum(V[idx, idx])) < 1e-8)
      ci <- exp(a$qbar + c(-1, 1) * qt(0.975, a$df) * se)
      list(hr = fmt_ci(exp(a$qbar), ci[1], ci[2]),
           p = 2 * pt(-abs(a$qbar / se), df = a$df))
    }
    overall <- wald_p(as.vector(keys[, -1, drop = FALSE]))
    bind_rows(lapply(TABLE_LEVELS, function(s) {
      row <- tibble(Cohort = cohort_name, Landmark = sub("h$", " h", window), Subphenotype = s)
      for (j in periods) {
        at_risk <- split_data$subtype == s & split_data$period == j
        row[[paste0("n", j)]] <- paste0(sum(split_data$event[at_risk]), "/", sum(at_risk))
        row[[paste0("hr", j)]] <- if (s == "NT") fmt_ci(1, 1, 1, TRUE) else
          contrast(keys[s, unique(c(1L, j))])$hr
      }
      interaction_p <- if (s == "NT") NA_real_ else if (horizon == 30) {
        contrast(keys[s, 2])$p
      } else {
        wald_p(keys[s, -1])
      }
      row$interaction_p <- fmt_p(interaction_p)
      row$overall_p <- fmt_p(overall)
      row
    }))
  }


  run_landmark_analysis <- function(d, cohort_name, outcome_name, event_name,
                                    horizon, window, seed) {
    dd <- make_landmark_dataset(d, window, horizon, event_name)
    if (!nrow(dd)) stop("No eligible patients: ", cohort_name, " / ", outcome_name, " / ", window)
    if (!any(dd$subtype == "NT", na.rm = TRUE)) {
      stop("NT reference group is absent: ", cohort_name, " / ", outcome_name, " / ", window)
    }
    
    cat("\n", cohort_name, " | ", outcome_name, " | ", window,
        " landmark: N=", nrow(dd), "; deaths after landmark=", sum(dd$event), "\n", sep = "")
    print(dd %>% count(subtype, .drop = FALSE))
    
    crude_fit <- fit_cox_safely(survival::Surv(followup_days, event) ~ subtype, dd)
    if (is.null(crude_fit)) stop("Unadjusted Cox model failed.")
    
    completed <- get_completed_datasets(dd, seed = seed)
    adjusted_formula <- as.formula(paste(
      "survival::Surv(followup_days, event) ~ subtype +",
      paste(covariates, collapse = " + ")
    ))
    adjusted_fits <- lapply(completed, function(x) fit_cox_safely(adjusted_formula, x))
    if (length(adjusted_fits) != MI_M || any(vapply(adjusted_fits, is.null, logical(1)))) {
      stop("At least one adjusted Cox model failed; pooled inference was not calculated.")
    }
    
    rows <- lapply(SUBTYPES, function(s) {
      d_sub <- dd[dd$subtype == s & !is.na(dd$subtype), , drop = FALSE]
      term <- paste0("subtype", s)
      if (s == "NT") {
        crude <- adjusted <- c(HR = 1, low = 1, high = 1, p = NA_real_)
      } else if (!nrow(d_sub)) {
        crude <- adjusted <- c(HR = NA_real_, low = NA_real_, high = NA_real_, p = NA_real_)
      } else {
        crude <- single_cox_result(crude_fit, term)
        adjusted <- pool_cox_term(adjusted_fits, term)
      }
      tibble(
        Cohort = cohort_name,
        Outcome = outcome_name,
        Landmark = window,
        Subphenotype = s,
        n = nrow(d_sub),
        deaths = sum(d_sub$event),
        HR_unadjusted = unname(crude["HR"]),
        low_unadjusted = unname(crude["low"]),
        high_unadjusted = unname(crude["high"]),
        p_unadjusted = unname(crude["p"]),
        HR_adjusted = unname(adjusted["HR"]),
        low_adjusted = unname(adjusted["low"]),
        high_adjusted = unname(adjusted["high"]),
        p_adjusted = unname(adjusted["p"])
      )
    })
    list(
      fixed = bind_rows(rows),
      horizon = horizon,
      periods = piecewise_landmark(dd, completed, cohort_name, window, horizon)
    )
  }
  
  outcomes <- list(
    "30-day" = list(event = "event_30d", horizon = 30),
    "180-day" = list(event = "event_180d", horizon = 180)
  )
  windows <- c("24h", "72h")
  landmark_results <- list()
  
  for (i in seq_along(COHORT_LEVELS)) {
    cohort_name <- COHORT_LEVELS[i]
    cohort_data <- dat[dat$cohort == cohort_name, , drop = FALSE]
    if (!nrow(cohort_data)) stop("No records in ", cohort_name)
    for (j in seq_along(names(outcomes))) {
      outcome_name <- names(outcomes)[j]
      outcome <- outcomes[[outcome_name]]
      for (k in seq_along(windows)) {
        window <- windows[k]
        key <- paste(cohort_name, outcome_name, window, sep = " | ")
        landmark_results[[key]] <- run_landmark_analysis(
          cohort_data, cohort_name, outcome_name, outcome$event,
          outcome$horizon, window,
          seed = SEED + i * 1000L + j * 100L + k * 10L
        )
      }
    }
  }
  
  results9 <- bind_rows(lapply(landmark_results, function(x) x$fixed)) %>%
    mutate(
      Cohort = factor(Cohort, levels = COHORT_LEVELS),
      Outcome = factor(Outcome, levels = c("30-day", "180-day")),
      Landmark = factor(Landmark, levels = c("24h", "72h")),
      Subphenotype = factor(Subphenotype, levels = TABLE_LEVELS)
    ) %>%
    arrange(Cohort, Outcome, Landmark, Subphenotype)
  
  cat("\nFixed-landmark Cox estimates:\n")
  print(results9, n = Inf)
  
  export_word_table <- function(data, title, output_file, widths, notes,
                                italic_p = character(), merge_columns = character(),
                                p_block_cols = character(), period_labels = NULL) {
    ft <- flextable::flextable(data)
    if (length(period_labels)) {
      n_periods <- length(period_labels)
      stopifnot(ncol(data) == 5L + 2L * n_periods, length(widths) == ncol(data))
      header <- data.frame(
        key = names(data),
        group = c(names(data)[1:3], rep(period_labels, each = 2), "interaction", "overall"),
        measure = c(names(data)[1:3], rep(c("Deaths/N", "Adjusted HR (95% CI)"), n_periods),
                    "interaction", "overall"),
        stringsAsFactors = FALSE
      )
      ft <- flextable::set_header_df(ft, mapping = header, key = "key")
      ft <- flextable::merge_h(ft, i = 1, part = "header")
      for (j in c(1:3, ncol(data) - 1L, ncol(data))) {
        ft <- flextable::merge_at(ft, i = 1:2, j = j, part = "header")
      }
      ft <- flextable::compose(ft, i = 1, j = "interaction_p", part = "header",
        value = flextable::as_paragraph(flextable::as_i("p"), " for\ninteraction"))
      ft <- flextable::compose(ft, i = 1, j = "overall_p", part = "header",
        value = flextable::as_paragraph("Overall ", flextable::as_i("p"), " for\ninteraction"))
      # Never merge identical rounded p values across different landmarks.
      blocks <- split(seq_len(nrow(data)), interaction(data$Cohort, data$Landmark, drop = TRUE))
      for (ii in blocks) {
        stopifnot(length(ii) == 4L, length(unique(data$overall_p[ii])) == 1L)
        ft <- flextable::merge_at(ft, i = ii, j = "overall_p", part = "body")
      }
      ft <- flextable::height(ft, height = 0.265, part = "body")
      ft <- flextable::hrule(ft, rule = "atleast", part = "body")
    }
    ft <- flextable::font(ft, fontname = "Arial", part = "all")
    ft <- flextable::fontsize(ft, size = 8, part = "all")
    ft <- flextable::fontsize(ft, size = 8.5, part = "header")
    ft <- flextable::bold(ft, bold = TRUE, part = "header")
    ft <- flextable::bold(ft, bold = FALSE, part = "body")
    
    for (nm in merge_columns) {
      if (nm %in% names(data)) ft <- flextable::merge_v(ft, j = nm, part = "body")
    }
    for (nm in italic_p) {
      if (nm %in% names(data)) {
        prefix <- if (nm %in% p_block_cols) "" else sub(" p$", " ", nm)
        ft <- flextable::compose(
          ft, j = nm, part = "header",
          value = flextable::as_paragraph(
            flextable::as_chunk(prefix), flextable::as_i("p")
          )
        )
      }
    }
    if (length(p_block_cols)) {
      blocks <- split(seq_len(nrow(data)), interaction(
        data$Cohort, data[["Classification window"]], drop = TRUE
      ))
      for (ii in blocks) {
        for (nm in p_block_cols) {
          ft <- flextable::merge_at(ft, i = ii, j = nm, part = "body")
        }
      }
    }
    
    ft <- flextable::align(ft, j = 1, align = "left", part = "all")
    if (ncol(data) > 1L) ft <- flextable::align(ft, j = 2:ncol(data), align = "center", part = "all")
    ft <- flextable::valign(ft, valign = "center", part = "all")
    ft <- flextable::padding(ft, padding.top = 2, padding.bottom = 2,
                             padding.left = 2, padding.right = 2, part = "all")
    for (j in seq_along(widths)) ft <- flextable::width(ft, j = j, width = widths[[j]])
    
    ft <- flextable::border_remove(ft)
    line <- officer::fp_border(color = "#000000", width = 0.8)
    ft <- flextable::hline_top(ft, border = line, part = "header")
    ft <- flextable::hline_bottom(ft, border = line, part = "header")
    ft <- flextable::hline_bottom(ft, border = line, part = "body")
    ft <- flextable::set_table_properties(
      ft, layout = "fixed", width = 1, align = "center",
      opts_word = list(split = FALSE, repeat_headers = TRUE)
    )
    
    doc <- officer::read_docx()
    doc <- officer::body_set_default_section(
      doc,
      value = officer::prop_section(
        page_size = officer::page_size(width = 11.69, height = 8.27, orient = "landscape"),
        page_margins = officer::page_mar(
          top = 0.4, bottom = 0.4, left = 0.4, right = 0.4,
          header = 0.2, footer = 0.2
        )
      )
    )
    title_style <- officer::fp_text(font.family = "Arial", font.size = 10.5, bold = TRUE)
    note_style <- officer::fp_text(font.family = "Arial", font.size = 7.5)
    doc <- officer::body_add_fpar(
      doc,
      officer::fpar(
        officer::ftext(title, title_style),
        fp_p = officer::fp_par(text.align = "left", padding.bottom = 4)
      )
    )
    doc <- flextable::body_add_flextable(doc, value = ft)
    for (note in notes) {
      if (length(period_labels) && grepl("\\bp\\b", note)) {
        pieces <- strsplit(note, "(?=\\bp\\b)|(?<=\\bp\\b)", perl = TRUE)[[1]]
        p_style <- officer::fp_text(font.family = "Arial", font.size = 7.5, italic = TRUE)
        runs <- lapply(pieces, function(x) officer::ftext(x, if (x == "p") p_style else note_style))
        doc <- officer::body_add_fpar(doc, do.call(officer::fpar, c(
          runs, list(fp_p = officer::fp_par(text.align = "left"))
        )))
      } else if (identical(note, "Unadjusted and adjusted Cox models are shown. p values are two-sided.")) {
        doc <- officer::body_add_fpar(doc, officer::fpar(
          officer::ftext("Unadjusted and adjusted Cox models are shown. ", note_style),
          officer::ftext("p", officer::fp_text(font.family = "Arial", font.size = 7.5, italic = TRUE)),
          officer::ftext(" values are two-sided.", note_style),
          fp_p = officer::fp_par(text.align = "left")
        ))
      } else {
        doc <- officer::body_add_fpar(
          doc,
          officer::fpar(
            officer::ftext(note, note_style),
            fp_p = officer::fp_par(text.align = "left")
          )
        )
      }
    }
    print(doc, target = output_file)
  }
  
  export_word_table(
    data = table8_data,
    title = TABLE8_TITLE,
    output_file = TABLE8_FILE,
    widths = c(1.15, 0.70, 0.68, 0.62, 1.27, 0.50, 1.27, 0.50,
               1.32, 0.50, 1.52, 0.50),
    merge_columns = c("Cohort", "Classification window"),
    italic_p = c("p_first", "p_last", "p_count", "p_interval"),
    p_block_cols = c("p_first", "p_last", "p_count", "p_interval"),
    notes = c(
      paste0(
        "Valid temperature measurements were paired time and oral-temperature records within 0–72 h after suspected infection and 32–44 °C. ",
        "For the 24-h classification, measurements were summarized within 0–24 h; for the 72-h classification, within 0–72 h. All patients meeting the corresponding measurement criteria were included."
      ),
      paste0(
        "First and last measurement times are hours after suspected infection. The mean inter-measurement interval was calculated for each patient ",
        "as the average difference between consecutive valid measurement times. Values are medians [IQR]. ",
        "Overall differences among the four subphenotypes were assessed using the Kruskal–Wallis test."
      ),
      "HSR, Hyperthermic slow resolvers; HFR, Hyperthermic fast resolvers; NT, Normothermic; HT, Hypothermic; IQR, interquartile range."
    )
  )
  
  results9_display <- results9 %>%
    transmute(
      Cohort = as.character(Cohort),
      Outcome = as.character(Outcome),
      Landmark = sub("h$", " h", as.character(Landmark)),
      Subphenotype = as.character(Subphenotype),
      `No. of patients` = fmt_n(n),
      `No. of deaths` = fmt_n(deaths),
      `Unadjusted HR (95% CI)` = mapply(
        fmt_ci, HR_unadjusted, low_unadjusted, high_unadjusted,
        Subphenotype == "NT", USE.NAMES = FALSE
      ),
      `Unadjusted p` = ifelse(Subphenotype == "NT", "—", vapply(p_unadjusted, fmt_p, character(1))),
      `Adjusted HR (95% CI)` = mapply(
        fmt_ci, HR_adjusted, low_adjusted, high_adjusted,
        Subphenotype == "NT", USE.NAMES = FALSE
      ),
      `Adjusted p` = ifelse(Subphenotype == "NT", "—", vapply(p_adjusted, fmt_p, character(1)))
    )
  
  export_word_table(
    data = results9_display,
    title = TABLE9_TITLE,
    output_file = TABLE9_FILE,
    widths = c(1.45, 0.75, 0.70, 0.85, 0.75, 0.65, 1.45, 0.70, 1.45, 0.70),
    italic_p = c("Unadjusted p", "Adjusted p"),
    merge_columns = c("Cohort", "Outcome", "Landmark"),
    notes = c(
      paste0(
        "Patients were included if alive at the fixed landmark and eligible for the corresponding temperature classification. ",
        "The 24-h analysis used the 24-h classification and required at least three valid measurements during 0–24 h; ",
        "the 72-h analysis used the 72-h classification and required at least three valid measurements in each of 0–24 h and 24–72 h. ",
        "Patients who died on or before the landmark were excluded."
      ),
      paste0(
        "Survival time was reset to the fixed landmark (SI + 24 h or SI + 72 h), with follow-up to death or the corresponding horizon ",
        "after suspected infection (30 or 180 days). The number of deaths represents events occurring after the landmark and within the specified horizon. NT was the reference group."
      ),
      paste0(
        "Adjusted models included age, sex, BMI, Charlson Comorbidity Index, baseline SOFA score, five pathogen indicators ",
        "(gram-negative, gram-positive, fungal, other, and culture-negative), six infection-site indicators ",
        "(abdominal, pulmonary, skin and soft tissue, bloodstream, urinary tract, and central nervous system), and baseline WBC, ",
        "hemoglobin, platelet count, lactate, and creatinine. Baseline SOFA score was defined as the maximum SOFA score within 0–24 hours after suspected infection."
      ),
      paste0(
        "Missing covariates were imputed using chained equations (20 imputations, 20 iterations; predictive mean matching for continuous ",
        "and logistic regression for binary variables). The imputation model included event status, the Nelson–Aalen cumulative hazard, ",
        "and subphenotype; estimates were pooled using Rubin's rules."
      ),
      "Unadjusted and adjusted Cox models are shown. p values are two-sided.",
      paste0(
        "BMI, body mass index; CI, confidence interval; HR, hazard ratio; SI, suspected infection; ",
        "SOFA, Sequential Organ Failure Assessment; WBC, white blood cell count; HSR, Hyperthermic slow resolvers; ",
        "HFR, Hyperthermic fast resolvers; NT, Normothermic; HT, Hypothermic."
      )
    )
  )
  
  export_piecewise <- function(horizon, number) {
    selected <- Filter(function(x) x$horizon == horizon, landmark_results)
    tab <- bind_rows(lapply(selected, function(x) x$periods))
    stopifnot(nrow(tab) == length(COHORT_LEVELS) * length(windows) * length(TABLE_LEVELS))
    title <- paste0("Table S", number, ". Period-specific associations of temperature-trajectory ",
                    "sepsis subphenotypes with ", horizon, "-day all-cause mortality")
    labels <- c("Landmark to day 7", "Days 8–30")
    if (horizon == 180) labels <- c(labels, "Days 31–180")
    widths <- if (horizon == 30) {
      c(117, 58, 78, 70, 125, 70, 125, 63, 68)
    } else {
      c(104, 48, 69, 49, 99, 49, 99, 49, 99, 54, 58)
    }
    notes <- c(
      paste0(
        "Follow-up began at the 24-h or 72-h landmark. All times are measured from suspected infection. ",
        "N denotes the number of ICU stays at risk at the start of each period."
      ),
      paste0(
        "Post hoc piecewise Cox models included the same covariates as the multivariable Cox models described in the Methods section. ",
        "NT was the reference group, and robust standard errors were clustered by patient.",
        if (horizon == 180) " The 30-day and 180-day models were fitted separately." else ""
      ),
      paste0(
        "Interaction p values assess whether HRs relative to NT vary across periods. ",
        "Overall p values are from joint Wald tests of all subphenotype-by-period interactions. ",
        "These exploratory tests were not adjusted for multiple comparisons."
      ),
      paste0(
        "CI, confidence interval; HR, hazard ratio; HSR, Hyperthermic slow resolvers; ",
        "HFR, Hyperthermic fast resolvers; NT, Normothermic; HT, Hypothermic."
      )
    )
    output_file <- paste0(title, ".docx")
    export_word_table(tab, title, output_file, widths / 72, notes,
                      merge_columns = c("Cohort", "Landmark"), period_labels = labels)
    cat("Saved: ", output_file, "\n", sep = "")
  }

  export_piecewise(30, 10L)
  export_piecewise(180, 11L)


  cat("\nSaved files:\n", TABLE8_FILE, "\n", TABLE9_FILE, "\n", sep = "")
  cat(
    "\nDefinitions:\n",
    "Table S8 summarizes measurement timing and frequency; p values are from four-group Kruskal-Wallis tests.\n",
    "Table S9 uses fixed SI+24 h and SI+72 h landmarks; survival time is reset to the landmark.\n",
    "The 30-day and 180-day outcomes are analyzed separately in each cohort and landmark risk set.\n",
    "Adjusted models use 20 imputations and 20 iterations; pooled estimates follow Rubin's rules.\n",
    sep = ""
  )
})


run_module("Figure 3 and Figures S5–S7", {
  mimic_file <- "mimiciv.csv"
  primary_file <- "mimiciv2.csv"
  
  mimic_mean <- 37.00390749
  mimic_sd <- 0.59453999
  
  font_family <- "Helvetica"
  
  figure_width <- 9.5
  figure_height <- 11.0
  
  day_seq <- 0:6
  
  phenotypes <- c("HSR", "HFR", "NT", "HT")
  
  colors <- c(
    HSR = "#B00000",
    HFR = "#3B7D23",
    NT = "#F5A623",
    HT = "#082B63",
    Survival = "#159D63",
    Death = "#111111"
  )
  
  box_fill <- "#F4F6F8"
  box_border <- "#2A2A2A"
  box_text <- "#111111"
  
  main_vars <- c(
    "lymph",
    "plt",
    "pt",
    "fibrinogen"
  )
  
  supp_vars <- c(
    "neut",
    "nlr",
    "aptt",
    "inr"
  )
  
  lab_labels <- c(
    neut = "Neutrophils (×10⁹/L)",
    lymph = "Lymphocytes (×10⁹/L)",
    nlr = "NLR",
    plt = "Platelets (×10⁹/L)",
    pt = "Prothrombin time (s)",
    aptt = "aPTT (s)",
    fibrinogen = "Fibrinogen (mg/dL)",
    inr = "INR"
  )
  
  
  missing_like <- function(x) {
    z <- trimws(as.character(x))
    
    is.na(z) |
      toupper(z) %in% c(
        "", "NA", "N/A", "NULL", "NAN",
        "NONE", "MISSING", "."
      )
  }
  
  to_num <- function(x) {
    z <- trimws(as.character(x))
    z[missing_like(z)] <- NA_character_
    
    suppressWarnings(as.numeric(z))
  }
  
  
  if (!file.exists(mimic_file) || !file.exists(primary_file)) {
    stop("Please place mimiciv.csv and mimiciv2.csv in the working directory.")
  }
  
  raw <- read_csv(
    mimic_file,
    col_types = cols(.default = col_character()),
    na = character(),
    show_col_types = FALSE,
    progress = FALSE
  )
  
  primary_ids_df <- read_csv(
    primary_file,
    col_types = cols(.default = col_character()),
    na = character(),
    show_col_types = FALSE,
    progress = FALSE
  )
  
  names(raw) <- trimws(names(raw))
  names(primary_ids_df) <- trimws(names(primary_ids_df))
  
  if (!"stay_id" %in% names(raw) ||
      !"stay_id" %in% names(primary_ids_df)) {
    stop("Both input files must contain stay_id.")
  }
  
  raw$stay_id <- trimws(as.character(raw$stay_id))
  
  if (any(missing_like(raw$stay_id)) ||
      anyDuplicated(raw$stay_id)) {
    stop("mimiciv.csv contains missing or duplicated stay_id.")
  }
  
  primary_ids <- unique(
    trimws(as.character(primary_ids_df$stay_id))
  )
  
  primary_ids <- primary_ids[!missing_like(primary_ids)]
  
  unmatched_ids <- setdiff(primary_ids, raw$stay_id)
  
  if (length(unmatched_ids)) {
    warning(
      length(unmatched_ids),
      " primary-cohort stay_id values were not found in mimiciv.csv."
    )
  }
  
  primary_ids <- intersect(primary_ids, raw$stay_id)
  
  if (!length(primary_ids)) {
    stop("No primary-cohort stay_id values matched.")
  }
  
  raw$cohort <- ifelse(
    raw$stay_id %in% primary_ids,
    "Primary cohort",
    "Temporal validation cohort"
  )
  
  
  time_ids <- as.integer(
    sub(
      "^time",
      "",
      grep("^time[0-9]+$", names(raw), value = TRUE)
    )
  )
  
  temp_ids <- as.integer(
    sub(
      "^temp",
      "",
      grep("^temp[0-9]+$", names(raw), value = TRUE)
    )
  )
  
  paired_ids <- sort(intersect(time_ids, temp_ids))
  
  if (!length(paired_ids)) {
    stop("No matching timeN/tempN columns found.")
  }
  
  time_cols <- paste0("time", paired_ids)
  temp_cols <- paste0("temp", paired_ids)
  
  tlong <- raw %>%
    select(
      stay_id,
      all_of(time_cols),
      all_of(temp_cols)
    ) %>%
    mutate(
      across(
        all_of(c(time_cols, temp_cols)),
        to_num
      )
    ) %>%
    pivot_longer(
      cols = all_of(c(time_cols, temp_cols)),
      names_to = c(".value", "idx"),
      names_pattern = "^(time|temp)([0-9]+)$"
    ) %>%
    filter(
      is.finite(time),
      is.finite(temp),
      time >= 0,
      time < 72,
      temp >= 32,
      temp <= 44
    ) %>%
    mutate(
      z = (temp - mimic_mean) / mimic_sd,
      
      e_HT = (
        z - (
          -0.89548 - 0.00298 * time +
            0.00010 * time^2
        )
      )^2,
      
      e_NT = (
        z - (
          -0.00667 + 0.00050 * time -
            0.00001 * time^2
        )
      )^2,
      
      e_HFR = (
        z - (
          1.35157 - 0.06946 * time +
            0.00065 * time^2
        )
      )^2,
      
      e_HSR = (
        z - (
          1.22203 - 0.00590 * time -
            0.00007 * time^2
        )
      )^2
    )
  
  
  classify_at <- function(hours) {
    
    tlong %>%
      filter(time < hours) %>%
      group_by(stay_id) %>%
      summarise(
        e_HT = sum(e_HT),
        e_NT = sum(e_NT),
        e_HFR = sum(e_HFR),
        e_HSR = sum(e_HSR),
        .groups = "drop"
      ) %>%
      mutate(
        best = pmin(e_HT, e_NT, e_HFR, e_HSR),
        
        class = case_when(
          best == e_HT ~ "HT",
          best == e_NT ~ "NT",
          best == e_HFR ~ "HFR",
          best == e_HSR ~ "HSR",
          TRUE ~ NA_character_
        )
      ) %>%
      select(stay_id, class)
  }
  
  c24 <- classify_at(24) %>%
    rename(class24 = class)
  
  c72 <- classify_at(72) %>%
    rename(class72 = class)
  
  patients <- raw %>%
    left_join(c24, by = "stay_id") %>%
    left_join(c72, by = "stay_id")
  
  stopifnot(
    nrow(patients) == nrow(raw),
    !anyDuplicated(patients$stay_id)
  )
  
  
  all_lab_vars <- unique(
    c(main_vars, supp_vars)
  )
  
  lab_cols <- unlist(
    lapply(
      all_lab_vars,
      function(v) paste0(v, "_d", day_seq)
    ),
    use.names = FALSE
  )
  
  missing_lab_cols <- setdiff(lab_cols, names(raw))
  
  if (length(missing_lab_cols)) {
    stop(
      "Missing D0-D6 laboratory columns: ",
      paste(missing_lab_cols, collapse = ", ")
    )
  }
  
  lab_long <- patients %>%
    select(
      stay_id,
      cohort,
      class24,
      class72,
      all_of(lab_cols)
    ) %>%
    mutate(
      across(all_of(lab_cols), to_num)
    ) %>%
    pivot_longer(
      cols = all_of(lab_cols),
      names_to = c("variable", "day"),
      names_pattern = "^(.+)_d([0-6])$",
      values_to = "value"
    ) %>%
    mutate(
      day = as.integer(day)
    ) %>%
    pivot_longer(
      cols = c(class24, class72),
      names_to = "window",
      values_to = "class"
    ) %>%
    mutate(
      window = factor(
        window,
        levels = c("class24", "class72"),
        labels = c(
          "24-h subphenotype",
          "72-h subphenotype"
        )
      ),
      class = factor(
        class,
        levels = phenotypes
      )
    ) %>%
    filter(
      is.finite(value),
      !is.na(class)
    )
  
  lab_summary <- lab_long %>%
    group_by(
      cohort,
      window,
      variable,
      class,
      day,
      .drop = TRUE
    ) %>%
    summarise(
      n = n(),
      mean_value = mean(value),
      .groups = "drop"
    )
  
  
  make_legend <- function() {
    
    legend_df <- data.frame(
      class = factor(
        phenotypes,
        levels = phenotypes
      ),
      x = c(1.0, 2.9, 4.8, 6.7)
    )
    
    ggplot() +
      
      geom_rect(
        data = legend_df,
        aes(
          xmin = x - 0.19,
          xmax = x + 0.19,
          ymin = 0.42,
          ymax = 0.58,
          fill = class
        ),
        inherit.aes = FALSE,
        color = NA
      ) +
      
      geom_text(
        data = legend_df,
        aes(
          x = x + 0.29,
          y = 0.50,
          label = class
        ),
        inherit.aes = FALSE,
        family = font_family,
        size = 5.8,
        color = "#111111",
        hjust = 0
      ) +
      
      scale_fill_manual(
        values = colors[phenotypes],
        guide = "none"
      ) +
      
      coord_cartesian(
        xlim = c(0.35, 8.0),
        ylim = c(0, 1),
        expand = FALSE,
        clip = "off"
      ) +
      
      theme_void(
        base_family = font_family
      ) +
      
      theme(
        plot.margin = margin(0, 0, 0, 0)
      )
  }
  
  
  make_strip <- function(label) {
    
    ggplot() +
      
      annotate(
        "rect",
        xmin = 0.18,
        xmax = 0.82,
        ymin = 0.15,
        ymax = 0.85,
        fill = box_fill,
        color = box_border,
        linewidth = 1.05
      ) +
      
      annotate(
        "text",
        x = 0.50,
        y = 0.50,
        label = label,
        family = font_family,
        fontface = "bold",
        size = 5.6,
        color = box_text
      ) +
      
      coord_cartesian(
        xlim = c(0, 1),
        ylim = c(0, 1),
        expand = FALSE,
        clip = "off"
      ) +
      
      theme_void() +
      
      theme(
        plot.margin = margin(0, 4, 3, 4)
      )
  }
  
  
  calc_limits <- function(df, variable_name) {
    
    x <- df$mean_value[
      df$variable == variable_name &
        is.finite(df$mean_value)
    ]
    
    if (!length(x)) {
      return(c(0, 1))
    }
    
    rg <- range(x)
    
    span <- diff(rg)
    
    padding <- if (span > 0) {
      span * 0.14
    } else {
      max(abs(rg[1]) * 0.08, 0.2)
    }
    
    lower <- rg[1] - padding
    
    if (all(x >= 0)) {
      lower <- max(0, lower)
    }
    
    c(lower, rg[2] + padding)
  }
  
  
  make_panel <- function(
    df,
    variable_name,
    window_name,
    y_limits,
    tag_label
  ) {
    
    panel_data <- df %>%
      filter(
        .data$variable == variable_name,
        as.character(.data$window) == window_name
      )
    
    ggplot(
      panel_data,
      aes(
        x = day,
        y = mean_value,
        color = class,
        group = class
      )
    ) +
      
      geom_line(
        linewidth = 1.3,
        na.rm = TRUE
      ) +
      
      geom_point(
        size = 2.6,
        na.rm = TRUE
      ) +
      
      scale_color_manual(
        values = colors[phenotypes],
        limits = phenotypes,
        breaks = phenotypes,
        drop = FALSE
      ) +
      
      scale_x_continuous(
        breaks = day_seq,
        labels = paste0("D", day_seq),
        limits = c(-0.08, 6.08),
        expand = c(0, 0)
      ) +
      
      scale_y_continuous(
        labels = scales::label_number(
          accuracy = 0.1,
          big.mark = ",",
          trim = TRUE
        ),
        expand = expansion(
          mult = c(0.02, 0.02)
        )
      ) +
      
      coord_cartesian(
        ylim = y_limits
      ) +
      
      labs(
        x = "Days since suspected infection",
        y = unname(lab_labels[variable_name]),
        tag = tag_label
      ) +
      
      theme_classic(
        base_family = font_family,
        base_size = 10.5
      ) +
      
      theme(
        axis.text.x = element_text(
          size = 10.5,
          color = "#1A1A1A"
        ),
        
        axis.text.y = element_text(
          size = 10,
          color = "#1A1A1A"
        ),
        
        axis.title.x = element_text(
          size = 11.5,
          face = "bold",
          margin = margin(t = 5)
        ),
        
        axis.title.y = element_text(
          size = 11.5,
          face = "bold",
          margin = margin(r = 6)
        ),
        
        axis.line = element_line(
          linewidth = 0.7,
          color = "#222222"
        ),
        
        axis.ticks = element_line(
          linewidth = 0.65,
          color = "#222222"
        ),
        
        axis.ticks.length = unit(2.7, "pt"),
        
        panel.grid.major.y = element_line(
          color = "#E3E8EC",
          linewidth = 0.5
        ),
        
        panel.grid.minor = element_blank(),
        
        legend.position = "none",
        
        plot.tag = element_text(
          size = 14.5,
          face = "bold",
          family = font_family,
          color = "#111111"
        ),
        
        plot.tag.position = c(0.01, 0.99),
        
        plot.margin = margin(
          4, 5, 6, 5
        )
      )
  }
  
  
  build_figure <- function(
    cohort_name,
    vars_to_plot,
    output_file
  ) {
    
    df <- lab_summary %>%
      filter(.data$cohort == cohort_name)
    
    if (!nrow(df)) {
      stop("No usable laboratory data for: ", cohort_name)
    }
    
    if (length(vars_to_plot) != 4L) {
      stop("Exactly four laboratory variables are required per figure.")
    }
    
    y_limits_list <- setNames(
      vector("list", length(vars_to_plot)),
      vars_to_plot
    )
    
    for (v in vars_to_plot) {
      y_limits_list[[v]] <- calc_limits(df, v)
    }
    
    
    left_panels <- lapply(
      seq_along(vars_to_plot),
      function(i) {
        
        make_panel(
          df = df,
          variable_name = vars_to_plot[i],
          window_name = "24-h subphenotype",
          y_limits = y_limits_list[[vars_to_plot[i]]],
          tag_label = LETTERS[i]
        )
      }
    )
    
    
    right_panels <- lapply(
      seq_along(vars_to_plot),
      function(i) {
        
        make_panel(
          df = df,
          variable_name = vars_to_plot[i],
          window_name = "72-h subphenotype",
          y_limits = y_limits_list[[vars_to_plot[i]]],
          tag_label = LETTERS[i + 4L]
        )
      }
    )
    
    left_body <- wrap_plots(
      left_panels,
      ncol = 1
    )
    
    right_body <- wrap_plots(
      right_panels,
      ncol = 1
    )
    
    left_block <- (
      make_strip("24-h subphenotype") /
        left_body
    ) +
      plot_layout(
        heights = c(0.18, 4)
      )
    
    right_block <- (
      make_strip("72-h subphenotype") /
        right_body
    ) +
      plot_layout(
        heights = c(0.18, 4)
      )
    
    figure_grid <- left_block | right_block
    
    legend_row <- make_legend()
    
    fig <- (
      legend_row /
        figure_grid
    ) +
      plot_layout(
        heights = c(0.085, 1)
      )
    
    fig <- fig &
      theme(
        plot.background = element_rect(
          fill = "white",
          color = NA
        )
      )
    
    if (!capabilities("cairo")) {
      stop("Cairo support is required for embedded-font PDF output.")
    }
    
    ggsave(
      filename = output_file,
      plot = fig,
      width = figure_width,
      height = figure_height,
      units = "in",
      device = grDevices::cairo_pdf,
      family = font_family,
      bg = "white",
      limitsize = FALSE
    )
    
    message("Saved: ", output_file)
    
    invisible(fig)
  }
  
  
  build_figure(
    cohort_name = "Primary cohort",
    vars_to_plot = main_vars,
    output_file =
      "Fig. 3 Longitudinal immune and coagulation profiles across temperature-trajectory sepsis subphenotypes in the primary cohort.pdf"
  )
  
  build_figure(
    cohort_name = "Primary cohort",
    vars_to_plot = supp_vars,
    output_file =
      "Figure S5. Additional longitudinal immune and coagulation profiles across temperature-trajectory sepsis subphenotypes in the primary cohort.pdf"
  )
  
  build_figure(
    cohort_name = "Temporal validation cohort",
    vars_to_plot = main_vars,
    output_file =
      "Figure S6. Longitudinal immune and coagulation profiles across temperature-trajectory sepsis subphenotypes in the temporal validation cohort.pdf"
  )
  
  build_figure(
    cohort_name = "Temporal validation cohort",
    vars_to_plot = supp_vars,
    output_file =
      "Figure S7. Additional longitudinal immune and coagulation profiles across temperature-trajectory sepsis subphenotypes in the temporal validation cohort.pdf"
  )
  
  cat("\nAll four PDF figures have been generated. No TXT files are created.\n")
})


run_module("Tables S12–S13", {
  MAIN_FILE <- "mimiciv.csv"
  PRIMARY_FILE <- "mimiciv2.csv"
  
  MIMIC_MEAN <- 37.00390749
  MIMIC_SD <- 0.59453999
  
  SEED <- 20260101L
  set.seed(SEED)
  
  DAY_VALUES <- 0:6
  DAY_LEVELS <- paste0("D", DAY_VALUES)
  
  FACTOR_LEVELS <- c("NT", "HSR", "HFR", "HT")
  
  LAB_VARS <- c(
    "lymph", "plt", "pt", "fibrinogen",
    "neut", "nlr", "aptt", "inr"
  )
  
  LAB_LABELS <- c(
    neut = "Neutrophils (×10⁹/L)",
    lymph = "Lymphocytes (×10⁹/L)",
    nlr = "NLR",
    plt = "Platelets (×10⁹/L)",
    pt = "Prothrombin time (s)",
    aptt = "aPTT (s)",
    fibrinogen = "Fibrinogen (mg/dL)",
    inr = "INR"
  )
  
  TABLE_S12_TITLE <- paste0(
    "Table S12. Longitudinal generalized linear mixed-effects analyses of ",
    "laboratory measurements across temperature-trajectory sepsis ",
    "subphenotypes in the primary cohort"
  )
  
  TABLE_S13_TITLE <- paste0(
    "Table S13. Longitudinal generalized linear mixed-effects analyses of ",
    "laboratory measurements across temperature-trajectory sepsis ",
    "subphenotypes in the temporal validation cohort"
  )
  
  TABLE_S12_FILE <- paste0(TABLE_S12_TITLE, ".docx")
  TABLE_S13_FILE <- paste0(TABLE_S13_TITLE, ".docx")
  
  CACHE_VERSION <- "Gamma_zero_as_missing_v2"
  
  
  missing_like <- function(x) {
    z <- trimws(as.character(x))
    is.na(z) | toupper(z) %in% c(
      "", "NA", "N/A", "NULL", "NAN",
      "NONE", "MISSING", "."
    )
  }
  
  to_num <- function(x) {
    z <- trimws(as.character(x))
    z[missing_like(z)] <- NA_character_
    suppressWarnings(as.numeric(z))
  }
  
  fmt_p <- function(p) {
    if (length(p) == 0L || !is.finite(p)) return("—")
    if (p < 0.001) return("<0.001")
    sprintf("%.3f", p)
  }
  
  fmt_chisq <- function(chisq, df, p) {
    if (!all(is.finite(c(chisq, df, p)))) {
      return("Not estimable")
    }
    
    paste0(
      "Wald χ²(", as.integer(round(df)), ") = ",
      sprintf("%.2f", chisq),
      if (p < 0.001) "; p " else "; p = ", fmt_p(p)
    )
  }
  
  safe_name <- function(x) {
    gsub("[^A-Za-z0-9]+", "_", x)
  }
  
  
  if (!file.exists(MAIN_FILE)) {
    stop(
      "Cannot find mimiciv.csv in the working directory. ",
      "Set the working directory to the folder containing both CSV files."
    )
  }
  
  if (!file.exists(PRIMARY_FILE)) {
    stop(
      "Cannot find mimiciv2.csv in the working directory. ",
      "Set the working directory to the folder containing both CSV files."
    )
  }
  
  raw <- readr::read_csv(
    MAIN_FILE,
    col_types = readr::cols(.default = readr::col_character()),
    na = character(),
    show_col_types = FALSE,
    progress = FALSE
  )
  
  primary_ids_df <- readr::read_csv(
    PRIMARY_FILE,
    col_types = readr::cols(.default = readr::col_character()),
    na = character(),
    show_col_types = FALSE,
    progress = FALSE
  )
  
  names(raw) <- trimws(names(raw))
  names(primary_ids_df) <- trimws(names(primary_ids_df))
  
  if (!"stay_id" %in% names(raw) ||
      !"stay_id" %in% names(primary_ids_df)) {
    stop("Both input files must contain stay_id.")
  }
  
  raw$stay_id <- trimws(as.character(raw$stay_id))
  
  if (any(missing_like(raw$stay_id)) || anyDuplicated(raw$stay_id)) {
    stop("mimiciv.csv contains missing or duplicated stay_id.")
  }
  
  primary_ids <- unique(trimws(as.character(primary_ids_df$stay_id)))
  primary_ids <- primary_ids[!missing_like(primary_ids)]
  
  unmatched_ids <- setdiff(primary_ids, raw$stay_id)
  
  if (length(unmatched_ids) > 0L) {
    warning(
      length(unmatched_ids),
      " primary-cohort stay_id values were not found in mimiciv.csv."
    )
  }
  
  primary_ids <- intersect(primary_ids, raw$stay_id)
  
  if (length(primary_ids) == 0L) {
    stop("No primary-cohort stay_id values matched.")
  }
  
  raw$cohort <- ifelse(
    raw$stay_id %in% primary_ids,
    "Primary cohort",
    "Temporal validation cohort"
  )
  
  cat("\nCohort distribution:\n")
  print(table(raw$cohort))
  
  
  time_ids <- as.integer(sub(
    "^time", "",
    grep("^time[0-9]+$", names(raw), value = TRUE)
  ))
  
  temp_ids <- as.integer(sub(
    "^temp", "",
    grep("^temp[0-9]+$", names(raw), value = TRUE)
  ))
  
  paired_ids <- sort(intersect(time_ids, temp_ids))
  
  if (length(paired_ids) == 0L) {
    stop("No matching timeN/tempN columns were found.")
  }
  
  time_cols <- paste0("time", paired_ids)
  temp_cols <- paste0("temp", paired_ids)
  
  tlong <- raw %>%
    dplyr::select(
      stay_id,
      dplyr::all_of(time_cols),
      dplyr::all_of(temp_cols)
    ) %>%
    dplyr::mutate(
      dplyr::across(
        dplyr::all_of(c(time_cols, temp_cols)),
        to_num
      )
    ) %>%
    tidyr::pivot_longer(
      cols = dplyr::all_of(c(time_cols, temp_cols)),
      names_to = c(".value", "idx"),
      names_pattern = "^(time|temp)([0-9]+)$"
    ) %>%
    dplyr::filter(
      is.finite(time),
      is.finite(temp),
      time >= 0,
      time < 72,
      temp >= 32,
      temp <= 44
    ) %>%
    dplyr::mutate(
      z = (temp - MIMIC_MEAN) / MIMIC_SD,
      e_HT = (
        z - (-0.89548 - 0.00298 * time + 0.00010 * time^2)
      )^2,
      e_NT = (
        z - (-0.00667 + 0.00050 * time - 0.00001 * time^2)
      )^2,
      e_HFR = (
        z - (1.35157 - 0.06946 * time + 0.00065 * time^2)
      )^2,
      e_HSR = (
        z - (1.22203 - 0.00590 * time - 0.00007 * time^2)
      )^2
    )
  
  temperature_counts <- tlong %>%
    dplyr::group_by(stay_id) %>%
    dplyr::summarise(
      n_0_24 = sum(time >= 0 & time < 24),
      n_24_72 = sum(time >= 24 & time < 72),
      .groups = "drop"
    )
  
  classify_at <- function(hours) {
    
    scores <- tlong %>%
      dplyr::filter(time < hours) %>%
      dplyr::group_by(stay_id) %>%
      dplyr::summarise(
        e_HT = sum(e_HT),
        e_NT = sum(e_NT),
        e_HFR = sum(e_HFR),
        e_HSR = sum(e_HSR),
        .groups = "drop"
      ) %>%
      dplyr::mutate(
        best = pmin(e_HT, e_NT, e_HFR, e_HSR),
        phenotype = dplyr::case_when(
          best == e_HT ~ "HT",
          best == e_NT ~ "NT",
          best == e_HFR ~ "HFR",
          best == e_HSR ~ "HSR",
          TRUE ~ NA_character_
        )
      ) %>%
      dplyr::select(stay_id, phenotype)
    
    scores <- scores %>%
      dplyr::left_join(temperature_counts, by = "stay_id")
    
    if (hours == 24) {
      scores <- scores %>%
        dplyr::mutate(
          phenotype = ifelse(
            n_0_24 >= 3,
            phenotype,
            NA_character_
          )
        )
    } else if (hours == 72) {
      scores <- scores %>%
        dplyr::mutate(
          phenotype = ifelse(
            n_0_24 >= 3 & n_24_72 >= 3,
            phenotype,
            NA_character_
          )
        )
    } else {
      stop("Classification window must be 24 or 72 hours.")
    }
    
    scores %>% dplyr::select(stay_id, phenotype)
  }
  
  class24 <- classify_at(24) %>%
    dplyr::rename(class24 = phenotype)
  
  class72 <- classify_at(72) %>%
    dplyr::rename(class72 = phenotype)
  
  patients <- raw %>%
    dplyr::left_join(class24, by = "stay_id") %>%
    dplyr::left_join(class72, by = "stay_id")
  
  stopifnot(
    nrow(patients) == nrow(raw),
    !anyDuplicated(patients$stay_id)
  )
  
  cat("\nTemperature classification eligibility:\n")
  cat("24-h classified:", sum(!is.na(patients$class24)), "\n")
  cat("72-h classified:", sum(!is.na(patients$class72)), "\n")
  
  
  lab_cols <- unlist(
    lapply(
      LAB_VARS,
      function(v) paste0(v, "_d", DAY_VALUES)
    ),
    use.names = FALSE
  )
  
  missing_lab_cols <- setdiff(lab_cols, names(raw))
  
  if (length(missing_lab_cols) > 0L) {
    stop(
      "Missing D0-D6 laboratory columns: ",
      paste(missing_lab_cols, collapse = ", ")
    )
  }
  
  lab_long <- patients %>%
    dplyr::select(
      stay_id, cohort, class24, class72,
      dplyr::all_of(lab_cols)
    ) %>%
    dplyr::mutate(
      dplyr::across(dplyr::all_of(lab_cols), to_num)
    ) %>%
    tidyr::pivot_longer(
      cols = dplyr::all_of(lab_cols),
      names_to = c("variable", "day"),
      names_pattern = "^(.+)_d([0-6])$",
      values_to = "value"
    ) %>%
    dplyr::mutate(day = as.integer(day)) %>%
    tidyr::pivot_longer(
      cols = c(class24, class72),
      names_to = "window",
      values_to = "phenotype"
    ) %>%
    dplyr::mutate(
      window = dplyr::case_when(
        window == "class24" ~ "24h",
        window == "class72" ~ "72h",
        TRUE ~ NA_character_
      )
    ) %>%
    dplyr::filter(
      is.finite(value),
      !is.na(phenotype)
    ) %>%
    dplyr::mutate(
      day = factor(
        paste0("D", day),
        levels = DAY_LEVELS
      ),
      phenotype = factor(
        phenotype,
        levels = FACTOR_LEVELS
      ),
      stay_id = factor(stay_id)
    )
  
  if (any(lab_long$value < 0, na.rm = TRUE)) {
    negative_values <- lab_long %>%
      dplyr::filter(value < 0) %>%
      dplyr::count(variable, sort = TRUE)
    
    print(negative_values)
    
    stop(
      "Negative laboratory values were detected. ",
      "Review source values and units before Gamma GLMM fitting."
    )
  }
  
  cat("\nAvailable laboratory observations before zero-value handling:\n")
  print(
    lab_long %>%
      dplyr::group_by(cohort, window, variable) %>%
      dplyr::summarise(
        patients = dplyr::n_distinct(stay_id),
        observations = dplyr::n(),
        zero_observations = sum(value == 0),
        patients_with_zero = dplyr::n_distinct(stay_id[value == 0]),
        .groups = "drop"
      ),
    n = Inf
  )
  
  
  input_md5 <- unname(tools::md5sum(c(MAIN_FILE, PRIMARY_FILE)))
  input_tag <- paste(substr(input_md5, 1, 10), collapse = "_")
  
  CACHE_DIR <- paste0(
    "GLMM_cache_",
    CACHE_VERSION,
    "_",
    input_tag
  )
  
  dir.create(
    CACHE_DIR,
    showWarnings = FALSE,
    recursive = TRUE
  )
  
  cat("\nModel cache directory: ", CACHE_DIR, "\n", sep = "")
  
  
  get_type3_test <- function(anova_table, term) {
    
    tab <- as.data.frame(anova_table)
    tab$term <- rownames(tab)
    
    p_col <- grep("^Pr\\(", names(tab), value = TRUE)
    stat_col <- grep(
      "Chisq",
      names(tab),
      value = TRUE,
      ignore.case = TRUE
    )
    df_col <- intersect(c("Df", "df"), names(tab))
    
    if (length(p_col) == 0L ||
        length(stat_col) == 0L ||
        length(df_col) == 0L) {
      stop("Could not identify Type III test columns.")
    }
    
    row <- tab[tab$term == term, , drop = FALSE]
    
    if (nrow(row) != 1L && grepl(":", term, fixed = TRUE)) {
      row <- tab[
        grepl(":", tab$term, fixed = TRUE) &
          grepl("day", tab$term, fixed = TRUE) &
          grepl("phenotype", tab$term, fixed = TRUE),
        ,
        drop = FALSE
      ]
    }
    
    if (nrow(row) != 1L) {
      return(list(
        chisq = NA_real_,
        df = NA_real_,
        p = NA_real_
      ))
    }
    
    list(
      chisq = as.numeric(row[[stat_col[1]]]),
      df = as.numeric(row[[df_col[1]]]),
      p = as.numeric(row[[p_col[1]]])
    )
  }
  
  get_contrast_results <- function(fit, reference_index) {
    
    emm <- suppressMessages(
      emmeans::emmeans(
        fit,
        ~ phenotype,
        weights = "equal"
      )
    )
    
    contrast_fit <- emmeans::contrast(
      emm,
      method = "trt.vs.ctrl",
      ref = reference_index,
      adjust = "BH"
    )
    
    sm <- as.data.frame(
      summary(
        contrast_fit,
        infer = c(TRUE, TRUE),
        type = "response"
      )
    )
    
    if (!"p.value" %in% names(sm)) {
      sm$p.value <- NA_real_
    }
    
    if ("ratio" %in% names(sm)) {
      sm$ratio <- as.numeric(sm$ratio)
    } else if ("estimate" %in% names(sm)) {
      sm$ratio <- exp(as.numeric(sm$estimate))
    } else {
      stop("Could not extract response-scale ratios from emmeans.")
    }
    
    lower_col <- intersect(
      c("asymp.LCL", "lower.CL", "LCL"),
      names(sm)
    )
    
    upper_col <- intersect(
      c("asymp.UCL", "upper.CL", "UCL"),
      names(sm)
    )
    
    if (length(lower_col) > 0L && length(upper_col) > 0L) {
      sm$lower <- as.numeric(sm[[lower_col[1]]])
      sm$upper <- as.numeric(sm[[upper_col[1]]])
    } else if ("SE" %in% names(sm) && "estimate" %in% names(sm)) {
      sm$lower <- exp(
        sm$estimate - stats::qnorm(0.975) * sm$SE
      )
      sm$upper <- exp(
        sm$estimate + stats::qnorm(0.975) * sm$SE
      )
    } else {
      sm$lower <- NA_real_
      sm$upper <- NA_real_
    }
    
    if (reference_index == 1L) {
      comparison_names <- c(
        "HSR vs NT",
        "HFR vs NT",
        "HT vs NT"
      )
    } else if (reference_index == 2L) {
      comparison_names <- c(
        "NT vs HSR",
        "HFR vs HSR",
        "HT vs HSR"
      )
    } else {
      stop("Unsupported reference index.")
    }
    
    if (nrow(sm) != length(comparison_names)) {
      stop("Unexpected number of treatment-versus-control contrasts.")
    }
    
    sm$comparison <- comparison_names
    sm
  }
  
  fit_is_converged <- function(fit) {
    
    if (is.null(fit)) return(FALSE)
    
    conv <- fit$fit$convergence
    
    convergence_ok <- (
      length(conv) == 1L &&
        !is.na(conv) &&
        as.numeric(conv) == 0
    )
    
    hessian_ok <- isTRUE(fit$sdr$pdHess)
    
    convergence_ok && hessian_ok
  }
  
  run_gamma_model <- function(model_data, cache_file, cache_signature) {
    
    if (file.exists(cache_file)) {
      
      cached <- tryCatch(
        readRDS(cache_file),
        error = function(e) NULL
      )
      
      if (!is.null(cached) &&
          identical(cached$signature, cache_signature) &&
          !is.null(cached$fit)) {
        
        message("Loading cached Gamma GLMM: ", basename(cache_file))
        return(list(
          fit = cached$fit,
          optimizer = cached$optimizer,
          cache_used = TRUE
        ))
      }
    }
    
    model_formula <- value ~ day * phenotype + (1 | stay_id)
    
    message("Fitting Gamma GLMM with default nlminb optimizer.")
    
    fit1 <- tryCatch(
      glmmTMB::glmmTMB(
        formula = model_formula,
        family = stats::Gamma(link = "log"),
        data = model_data,
        REML = FALSE,
        control = glmmTMB::glmmTMBControl(
          optCtrl = list(
            iter.max = 10000,
            eval.max = 10000
          )
        )
      ),
      error = function(e) {
        message("nlminb error: ", conditionMessage(e))
        NULL
      }
    )
    
    if (fit_is_converged(fit1)) {
      
      fit <- fit1
      optimizer_used <- "nlminb"
      
    } else {
      
      message("Default optimizer did not converge; retrying with BFGS.")
      
      fit2 <- tryCatch(
        glmmTMB::glmmTMB(
          formula = model_formula,
          family = stats::Gamma(link = "log"),
          data = model_data,
          REML = FALSE,
          control = glmmTMB::glmmTMBControl(
            optimizer = stats::optim,
            optArgs = list(method = "BFGS"),
            optCtrl = list(
              maxit = 20000,
              reltol = 1e-8
            )
          )
        ),
        error = function(e) {
          message("BFGS error: ", conditionMessage(e))
          NULL
        }
      )
      
      if (fit_is_converged(fit2)) {
        fit <- fit2
        optimizer_used <- "BFGS"
      } else {
        failure_file <- sub(
          "\\.rds$",
          "_failed.rds",
          cache_file
        )
        
        saveRDS(
          list(
            signature = cache_signature,
            nlminb_fit = fit1,
            bfgs_fit = fit2
          ),
          failure_file
        )
        
        return(list(
          fit = NULL,
          optimizer = NA_character_,
          cache_used = FALSE,
          failure = paste0(
            "Both nlminb and BFGS failed. ",
            "Failed-fit objects saved to ",
            basename(failure_file)
          )
        ))
      }
    }
    
    saveRDS(
      list(
        signature = cache_signature,
        fit = fit,
        optimizer = optimizer_used
      ),
      cache_file
    )
    
    list(
      fit = fit,
      optimizer = optimizer_used,
      cache_used = FALSE
    )
  }
  
  
  fit_one_gamma_glmm <- function(
    cohort_name,
    window_name,
    variable_name
  ) {
    
    model_data <- lab_long %>%
      dplyr::filter(
        cohort == cohort_name,
        window == window_name,
        variable == variable_name
      ) %>%
      droplevels()
    
    model_data$day <- factor(
      as.character(model_data$day),
      levels = DAY_LEVELS
    )
    
    model_data$phenotype <- factor(
      as.character(model_data$phenotype),
      levels = FACTOR_LEVELS
    )
    
    model_data$stay_id <- factor(model_data$stay_id)
    
    if (nrow(model_data) == 0L) {
      return(list(
        status = "failed",
        cohort = cohort_name,
        window = window_name,
        variable = variable_name,
        failure = "No available observations."
      ))
    }
    
    if (any(!is.finite(model_data$value))) {
      model_data <- model_data %>%
        dplyr::filter(is.finite(value))
    }
    
    if (any(model_data$value < 0, na.rm = TRUE)) {
      return(list(
        status = "failed",
        cohort = cohort_name,
        window = window_name,
        variable = variable_name,
        failure = "Negative values detected; Gamma model requires positive values."
      ))
    }
    
    n_patients_before <- dplyr::n_distinct(model_data$stay_id)
    n_observations_before <- nrow(model_data)
    n_zero_observations <- sum(model_data$value == 0, na.rm = TRUE)
    n_patients_with_zero <- dplyr::n_distinct(
      model_data$stay_id[model_data$value == 0]
    )
    
    model_data <- model_data %>%
      dplyr::mutate(value = dplyr::na_if(value, 0)) %>%
      dplyr::filter(is.finite(value))
    
    n_patients_included <- dplyr::n_distinct(model_data$stay_id)
    n_observations_included <- nrow(model_data)
    
    base_result <- list(
      cohort = cohort_name,
      window = window_name,
      variable = variable_name,
      n_patients_before = n_patients_before,
      n_patients_with_zero = n_patients_with_zero,
      n_zero_observations = n_zero_observations,
      n_observations_before = n_observations_before,
      n_patients = n_patients_included,
      n_observations = n_observations_included
    )
    
    if (nrow(model_data) == 0L) {
      return(c(
        base_result,
        list(
          status = "failed",
          failure = "No positive observations remained after treating zeros as missing."
        )
      ))
    }
    
    if (any(model_data$value <= 0)) {
      return(c(
        base_result,
        list(
          status = "failed",
          failure = "Non-positive values remain after zero values were treated as missing."
        )
      ))
    }
    
    missing_days <- setdiff(
      DAY_LEVELS,
      unique(as.character(model_data$day))
    )
    
    missing_subtypes <- setdiff(
      FACTOR_LEVELS,
      unique(as.character(model_data$phenotype))
    )
    
    if (length(missing_days) > 0L ||
        length(missing_subtypes) > 0L) {
      return(c(
        base_result,
        list(
          status = "failed",
          failure = paste0(
            "Insufficient data after zero values were treated as missing. Missing days: ",
            paste(missing_days, collapse = ", "),
            "; missing subphenotypes: ",
            paste(missing_subtypes, collapse = ", ")
          )
        )
      ))
    }
    
    cell_counts <- table(
      model_data$day,
      model_data$phenotype
    )
    
    if (any(cell_counts == 0L)) {
      return(c(
        base_result,
        list(
          status = "failed",
          failure = "At least one day-by-subphenotype cell is empty after zero values were treated as missing."
        )
      ))
    }
    
    contrasts(model_data$day) <- stats::contr.sum(length(DAY_LEVELS))
    contrasts(model_data$phenotype) <- stats::contr.sum(length(FACTOR_LEVELS))
    
    cat(
      "\nFitting: ", cohort_name,
      " | ", window_name,
      " | ", variable_name,
      " | patients before exclusion = ", n_patients_before,
      " | patients with >=1 zero = ", n_patients_with_zero,
      " | patients analyzed = ", n_patients_included,
      " | zero observations treated as missing = ", n_zero_observations,
      " | observations analyzed = ", n_observations_included,
      "\n",
      sep = ""
    )
    
    cache_key <- paste(
      safe_name(cohort_name),
      window_name,
      variable_name,
      sep = "_"
    )
    
    cache_file <- file.path(
      CACHE_DIR,
      paste0(cache_key, ".rds")
    )
    
    cache_signature <- paste(
      CACHE_VERSION,
      cohort_name,
      window_name,
      variable_name,
      nrow(model_data),
      n_patients_included,
      n_observations_included,
      sprintf("%.12g", sum(model_data$value)),
      sprintf("%.12g", sum(model_data$value^2)),
      paste(as.integer(table(model_data$day)), collapse = ","),
      paste(as.integer(table(model_data$phenotype)), collapse = ","),
      sep = "|"
    )
    
    fit_info <- run_gamma_model(
      model_data = model_data,
      cache_file = cache_file,
      cache_signature = cache_signature
    )
    
    if (is.null(fit_info$fit)) {
      return(c(
        base_result,
        list(
          status = "failed",
          failure = fit_info$failure
        )
      ))
    }
    
    fit <- fit_info$fit
    
    cat(
      "  Optimizer: ", fit_info$optimizer,
      if (isTRUE(fit_info$cache_used)) " (cached)" else "",
      "\n",
      sep = ""
    )
    
    type3 <- tryCatch(
      car::Anova(fit, type = 3),
      error = function(e) e
    )
    
    if (inherits(type3, "error")) {
      return(c(
        base_result,
        list(
          status = "failed",
          failure = paste(
            "Type III test failed:",
            conditionMessage(type3)
          )
        )
      ))
    }
    
    phenotype_test <- get_type3_test(type3, "phenotype")
    interaction_test <- get_type3_test(type3, "day:phenotype")
    
    if (!is.finite(phenotype_test$p) ||
        !is.finite(interaction_test$p)) {
      return(c(
        base_result,
        list(
          status = "failed",
          failure = "Could not extract Type III Subphenotype or interaction test."
        )
      ))
    }
    
    nt_contrasts <- tryCatch(
      get_contrast_results(
        fit = fit,
        reference_index = 1L
      ),
      error = function(e) NULL
    )
    
    hsr_contrasts <- NULL
    
    if (variable_name == "lymph") {
      hsr_contrasts <- tryCatch(
        get_contrast_results(
          fit = fit,
          reference_index = 2L
        ),
        error = function(e) NULL
      )
      
    }
    
    cat(
      "  Time × Subphenotype: ",
      fmt_chisq(
        interaction_test$chisq,
        interaction_test$df,
        interaction_test$p
      ),
      "\n  Subphenotype: ",
      fmt_chisq(
        phenotype_test$chisq,
        phenotype_test$df,
        phenotype_test$p
      ),
      "\n",
      sep = ""
    )
    
    c(
      base_result,
      list(
        status = "success",
        optimizer = fit_info$optimizer,
        cache_used = fit_info$cache_used,
        phenotype_test = phenotype_test,
        interaction_test = interaction_test,
        nt_contrasts = nt_contrasts,
        hsr_contrasts = hsr_contrasts
      )
    )
  }
  
  
  COHORTS <- c(
    "Primary cohort",
    "Temporal validation cohort"
  )
  
  WINDOWS <- c("24h", "72h")
  
  model_results <- list()
  
  for (cohort_name in COHORTS) {
    for (window_name in WINDOWS) {
      for (variable_name in LAB_VARS) {
        
        key <- paste(
          cohort_name,
          window_name,
          variable_name,
          sep = " | "
        )
        
        model_results[[key]] <- tryCatch(
          fit_one_gamma_glmm(
            cohort_name = cohort_name,
            window_name = window_name,
            variable_name = variable_name
          ),
          error = function(e) {
            message(
              "\nModel-level error for ",
              key,
              ": ",
              conditionMessage(e)
            )
            
            list(
              status = "failed",
              cohort = cohort_name,
              window = window_name,
              variable = variable_name,
              failure = conditionMessage(e)
            )
          }
        )
      }
    }
  }
  
  get_model_result <- function(
    cohort_name,
    window_name,
    variable_name
  ) {
    
    key <- paste(
      cohort_name,
      window_name,
      variable_name,
      sep = " | "
    )
    
    result <- model_results[[key]]
    
    if (is.null(result)) {
      stop("Missing model result: ", key)
    }
    
    result
  }
  
  
  format_pairwise_cell <- function(contrast_data, index) {
    
    if (is.null(contrast_data) ||
        nrow(contrast_data) < index) {
      return("—")
    }
    
    row <- contrast_data[index, , drop = FALSE]
    
    values <- c(
      row$ratio,
      row$lower,
      row$upper,
      row$p.value
    )
    
    if (!all(is.finite(as.numeric(values)))) {
      return("—")
    }
    
    paste0(
      sprintf("%.2f", as.numeric(row$ratio)),
      " (",
      sprintf("%.2f", as.numeric(row$lower)),
      "–",
      sprintf("%.2f", as.numeric(row$upper)),
      if (as.numeric(row$p.value) < 0.001) ");\nq " else ");\nq = ",
      fmt_p(as.numeric(row$p.value))
    )
  }
  
  get_overall_p <- function(result, effect = c("interaction", "subphenotype")) {
    
    effect <- match.arg(effect)
    
    if (!identical(result$status, "success")) {
      return("—")
    }
    
    if (effect == "interaction") {
      return(fmt_p(result$interaction_test$p))
    }
    
    fmt_p(result$phenotype_test$p)
  }
  
  build_cohort_table <- function(cohort_name) {
    
    rows <- list()
    
    for (variable_name in LAB_VARS) {
      
      for (window_name in WINDOWS) {
        
        result <- get_model_result(
          cohort_name,
          window_name,
          variable_name
        )
        
        if (identical(result$status, "success")) {
          
          p_interaction <- get_overall_p(
            result,
            effect = "interaction"
          )
          
          p_subtype <- get_overall_p(
            result,
            effect = "subphenotype"
          )
          
          hsr_nt <- format_pairwise_cell(result$nt_contrasts, 1L)
          hfr_nt <- format_pairwise_cell(result$nt_contrasts, 2L)
          ht_nt  <- format_pairwise_cell(result$nt_contrasts, 3L)
          
          if (variable_name == "lymph") {
            nt_hsr  <- format_pairwise_cell(result$hsr_contrasts, 1L)
            hfr_hsr <- format_pairwise_cell(result$hsr_contrasts, 2L)
            ht_hsr  <- format_pairwise_cell(result$hsr_contrasts, 3L)
          } else {
            nt_hsr  <- ""
            hfr_hsr <- ""
            ht_hsr  <- ""
          }
          
        } else {
          
          p_interaction <- "—"
          p_subtype <- "—"
          hsr_nt <- "—"
          hfr_nt <- "—"
          ht_nt <- "—"
          
          if (variable_name == "lymph") {
            nt_hsr  <- "—"
            hfr_hsr <- "—"
            ht_hsr  <- "—"
          } else {
            nt_hsr  <- ""
            hfr_hsr <- ""
            ht_hsr  <- ""
          }
        }
        
        rows[[length(rows) + 1L]] <- tibble::tibble(
          Variable = unname(LAB_LABELS[variable_name]),
          Window = ifelse(window_name == "24h", "24 h", "72 h"),
          `p for interaction` = p_interaction,
          `p for overall subphenotype` = p_subtype,
          HSR = hsr_nt,
          HFR = hfr_nt,
          HT = ht_nt,
          `NT†` = nt_hsr,
          `HFR†` = hfr_hsr,
          `HT†` = ht_hsr
        )
      }
    }
    
    dplyr::bind_rows(rows)
  }
  
  
  export_word_table <- function(
    data,
    title,
    output_file,
    notes
  ) {
    
    ft <- flextable::flextable(data)
    
    ft <- flextable::add_header_row(
      ft,
      values = c(
        "Laboratory measurement",
        "Overall tests",
        "NT as reference",
        "HSR as reference (lymphocytes only)"
      ),
      colwidths = c(2, 2, 3, 3),
      top = TRUE
    )
    
    ft <- flextable::font(ft, fontname = "Arial", part = "all")
    ft <- flextable::fontsize(ft, size = 7.2, part = "body")
    ft <- flextable::fontsize(ft, size = 7.5, part = "header")
    ft <- flextable::bold(ft, bold = TRUE, part = "header")
    ft <- flextable::bold(ft, bold = FALSE, part = "body")
    
    header_bold <- officer::fp_text(
      font.family = "Arial",
      font.size = 7.5,
      bold = TRUE
    )
    
    header_p_italic <- officer::fp_text(
      font.family = "Arial",
      font.size = 7.5,
      bold = TRUE,
      italic = TRUE
    )
    
    ft <- flextable::compose(
      ft,
      i = 2,
      j = "p for interaction",
      part = "header",
      value = flextable::as_paragraph(
        flextable::as_chunk("p", props = header_p_italic),
        flextable::as_chunk(" for interaction", props = header_bold)
      )
    )
    
    ft <- flextable::compose(
      ft,
      i = 2,
      j = "p for overall subphenotype",
      part = "header",
      value = flextable::as_paragraph(
        flextable::as_chunk("p", props = header_p_italic),
        flextable::as_chunk(" for overall subphenotype", props = header_bold)
      )
    )
    
    ft <- flextable::merge_v(ft, j = "Variable")
    ft <- flextable::valign(
      ft,
      j = "Variable",
      valign = "center",
      part = "body"
    )
    
    ft <- flextable::align(ft, align = "center", part = "header")
    ft <- flextable::align(ft, j = "Variable", align = "left", part = "body")
    ft <- flextable::align(ft, j = "Window", align = "center", part = "body")
    ft <- flextable::align(ft, j = 3:10, align = "center", part = "body")
    ft <- flextable::valign(ft, valign = "center", part = "body")
    ft <- flextable::valign(ft, valign = "center", part = "header")
    
    ft <- flextable::padding(
      ft,
      padding.top = 4,
      padding.bottom = 4,
      padding.left = 2,
      padding.right = 2,
      part = "all"
    )
    
    ft <- flextable::width(ft, j = "Variable", width = 1.45)
    ft <- flextable::width(ft, j = "Window", width = 0.55)
    ft <- flextable::width(ft, j = "p for interaction", width = 0.75)
    ft <- flextable::width(ft, j = "p for overall subphenotype", width = 0.75)
    
    for (column_name in c("HSR", "HFR", "HT", "NT†", "HFR†", "HT†")) {
      ft <- flextable::width(ft, j = column_name, width = 1.18)
    }
    
    ft <- flextable::border_remove(ft)
    
    line <- officer::fp_border(
      color = "#000000",
      width = 0.8
    )
    
    ft <- flextable::hline_top(
      ft,
      border = line,
      part = "header"
    )
    
    ft <- flextable::hline_bottom(
      ft,
      border = line,
      part = "header"
    )
    
    ft <- flextable::hline(
      ft,
      i = nrow(data),
      border = line,
      part = "body"
    )
    
    ft <- flextable::set_table_properties(
      ft,
      layout = "fixed",
      width = 1,
      align = "center",
      opts_word = list(
        split = FALSE,
        repeat_headers = TRUE
      )
    )
    
    doc <- officer::read_docx()
    
    doc <- officer::body_set_default_section(
      doc,
      value = officer::prop_section(
        page_size = officer::page_size(
          width = 11.69,
          height = 8.27,
          orient = "landscape"
        ),
        page_margins = officer::page_mar(
          top = 0.45,
          bottom = 0.45,
          left = 0.45,
          right = 0.45,
          header = 0.2,
          footer = 0.2
        )
      )
    )
    
    title_style <- officer::fp_text(
      font.family = "Arial",
      font.size = 10.5,
      bold = TRUE
    )
    
    note_style <- officer::fp_text(
      font.family = "Arial",
      font.size = 7.2
    )
    
    note_italic_style <- officer::fp_text(
      font.family = "Arial",
      font.size = 7.2,
      italic = TRUE
    )
    
    note_paragraph_style <- officer::fp_par(
      text.align = "left",
      padding.bottom = 0
    )
    
    doc <- officer::body_add_fpar(
      doc,
      officer::fpar(
        officer::ftext(title, title_style),
        fp_p = officer::fp_par(
          text.align = "left",
          padding.bottom = 4
        )
      )
    )
    
    doc <- flextable::body_add_flextable(doc, value = ft)
    
    doc <- officer::body_add_fpar(
      doc,
      officer::fpar(
        officer::ftext(
          "Values are estimated marginal mean ratios (95% CIs), followed by BH-adjusted ",
          note_style
        ),
        officer::ftext("q", note_italic_style),
        officer::ftext(" values.", note_style),
        fp_p = note_paragraph_style
      )
    )
    
    doc <- officer::body_add_fpar(
      doc,
      officer::fpar(
        officer::ftext(
          "The first two statistical columns report the interaction and overall subphenotype ",
          note_style
        ),
        officer::ftext("p", note_italic_style),
        officer::ftext(
          " values, respectively, based on Type III Wald chi-square tests with sum-to-zero contrasts.",
          note_style
        ),
        fp_p = note_paragraph_style
      )
    )
    
    for (note in notes) {
      doc <- officer::body_add_fpar(
        doc,
        officer::fpar(
          officer::ftext(note, note_style),
          fp_p = note_paragraph_style
        )
      )
    }
    
    print(doc, target = output_file)
  }
  
  
  COMMON_NOTES <- c(
    paste0(
      "HSR, HFR, and HT columns show comparisons with NT as the reference group. ",
      "For lymphocytes only, dagger-marked columns show additional comparisons ",
      "with HSR as the reference group: NT†, HFR†, and HT†."
    ),
    paste0(
      "All outcomes were analyzed using Gamma generalized linear mixed-effects ",
      "models with log links. Fixed effects included time (D0–D6), subphenotype, ",
      "and their interaction, with a random intercept for each ICU stay. ",
      "Because Gamma models require positive values, zero values were treated as missing ",
      "for the affected laboratory measure on that day only. Other valid measurements were retained."
    ),
    paste0(
      "aPTT, activated partial thromboplastin time; BH, Benjamini–Hochberg; ",
      "CI, confidence interval; HSR, Hyperthermic slow resolvers; ",
      "HFR, Hyperthermic fast resolvers; NT, Normothermic; HT, Hypothermic; ",
      "INR, international normalized ratio; NLR, neutrophil-to-lymphocyte ratio; ",
      "PT, prothrombin time."
    )
  )
  
  table_s12 <- build_cohort_table("Primary cohort")
  
  export_word_table(
    data = table_s12,
    title = TABLE_S12_TITLE,
    output_file = TABLE_S12_FILE,
    notes = COMMON_NOTES
  )
  
  table_s13 <- build_cohort_table("Temporal validation cohort")
  
  export_word_table(
    data = table_s13,
    title = TABLE_S13_TITLE,
    output_file = TABLE_S13_FILE,
    notes = COMMON_NOTES
  )
  
  
  status_summary <- dplyr::bind_rows(
    lapply(model_results, function(x) {
      tibble::tibble(
        cohort = if (is.null(x$cohort)) NA_character_ else x$cohort,
        window = if (is.null(x$window)) NA_character_ else x$window,
        variable = if (is.null(x$variable)) NA_character_ else x$variable,
        status = if (is.null(x$status)) "failed" else x$status,
        patients_before = if (is.null(x$n_patients_before)) NA_integer_ else x$n_patients_before,
        patients_with_zero = if (is.null(x$n_patients_with_zero)) NA_integer_ else x$n_patients_with_zero,
        zero_observations = if (is.null(x$n_zero_observations)) NA_integer_ else x$n_zero_observations,
        patients_analyzed = if (is.null(x$n_patients)) NA_integer_ else x$n_patients,
        observations_analyzed = if (is.null(x$n_observations)) NA_integer_ else x$n_observations,
        failure = if (is.null(x$failure)) NA_character_ else x$failure
      )
    })
  )
  
  cat("\nModel completion summary:\n")
  print(status_summary, n = Inf)
  
  cat(
    "\n",
    strrep("=", 72),
    "\nLONGITUDINAL GAMMA GLMM ANALYSES COMPLETED\n",
    strrep("=", 72),
    "\nSeed: ", SEED,
    "\nDistribution: Gamma",
    "\nLink: log",
    "\nFixed effects: day * phenotype",
    "\nRandom effect: (1 | stay_id)",
    "\nPrimary reference: NT",
    "\nAdditional lymphocyte reference: HSR",
    "\nZero values: treated as missing for the corresponding day; other valid ",
    "observations from the same patient are retained.",
    "\n\nOutput files:\n",
    TABLE_S12_FILE,
    "\n",
    TABLE_S13_FILE,
    "\n\nModel cache:\n",
    CACHE_DIR,
    "\n",
    sep = ""
  )
  
  if (any(status_summary$status != "success")) {
    cat(
      "\nWARNING: One or more models were not estimable. ",
      "Their table cells are explicitly marked; do not interpret them as results.\n",
      sep = ""
    )
  }
  
  cat("\nOnly Table S12 and Table S13 Word files are generated as report outputs.\n")
})


run_module("Figure 4", {
  MAIN_FILE <- "mimiciv.csv"
  DEV_FILE  <- "mimiciv2.csv"
  
  FIG_FILE <- paste0(
    "Fig. 4 30-day all-cause mortality across temperature-trajectory subphenotype ",
    "transition pathways from 24 h to 72 h.pdf"
  )
  
  MIMIC_MEAN <- 37.00390749
  MIMIC_SD   <- 0.59453999
  
  SUBTYPES <- c("HSR", "HFR", "NT", "HT")
  COHORTS  <- c("Primary cohort", "Temporal validation cohort")
  
  TIME_COLS <- paste0("time", 1:72)
  TEMP_COLS <- paste0("temp", 1:72)
  
  MIN_PROPORTION <- 0.01
  
  FONT <- "Helvetica"
  FIG_WIDTH  <- 6.85
  FIG_HEIGHT <- 3.90
  
  COL_GRAY <- "#6B7785"
  COL_RED  <- "#B13A3A"
  COL_TEXT <- "#18232F"
  
  HEAT_COLORS <- c(
    "#FAF3F2",
    "#E6B4B2",
    COL_RED,
    "#8F292D",
    "#681820"
  )
  
  
  missing_like <- function(x) {
    z <- trimws(as.character(x))
    is.na(z) | toupper(z) %in% c(
      "", "NA", "N/A", "NULL", "NAN", "NONE", "MISSING", "."
    )
  }
  
  to_num <- function(x) {
    z <- trimws(as.character(x))
    z[missing_like(z)] <- NA_character_
    suppressWarnings(as.numeric(z))
  }
  
  to_bin <- function(x) {
    z <- tolower(trimws(as.character(x)))
    out <- rep(NA_integer_, length(z))
    out[z %in% c("1", "1.0", "true", "t", "yes", "y",
                 "dead", "death", "deceased", "expired")] <- 1L
    out[z %in% c("0", "0.0", "false", "f", "no", "n",
                 "alive", "survived", "survival")] <- 0L
    out
  }
  
  parse_dt <- function(x) {
    z <- trimws(as.character(x))
    z[missing_like(z)] <- NA_character_
    z <- sub("T", " ", z, fixed = TRUE)
    z <- sub("[[:space:]]+UTC$", "+0000", z, ignore.case = TRUE)
    z <- sub("Z$", "+0000", z)
    z <- sub("([+-][0-9]{2}):([0-9]{2})$", "\\1\\2", z, perl = TRUE)
    
    result <- as.POSIXct(rep(NA_real_, length(z)),
                         origin = "1970-01-01", tz = "UTC")
    formats <- c(
      "%Y-%m-%d %H:%M:%OS%z", "%Y/%m/%d %H:%M:%OS%z",
      "%Y-%m-%d %H:%M%z", "%Y/%m/%d %H:%M%z",
      "%Y-%m-%d %H:%M:%OS", "%Y/%m/%d %H:%M:%OS",
      "%Y-%m-%d %H:%M", "%Y/%m/%d %H:%M",
      "%Y-%m-%d", "%Y/%m/%d",
      "%m/%d/%Y %H:%M:%OS", "%m/%d/%Y %H:%M",
      "%d/%m/%Y %H:%M:%OS", "%d/%m/%Y %H:%M"
    )
    
    for (fmt in formats) {
      i <- which(!is.na(z) & is.na(result))
      if (!length(i)) break
      parsed <- suppressWarnings(as.POSIXct(z[i], format = fmt, tz = "UTC"))
      result[i[!is.na(parsed)]] <- parsed[!is.na(parsed)]
    }
    result
  }
  
  
  raw <- read_csv(
    MAIN_FILE,
    col_types = cols(.default = col_character()),
    na = character(),
    show_col_types = FALSE,
    progress = FALSE
  )
  
  dev <- read_csv(
    DEV_FILE,
    col_types = cols(.default = col_character()),
    na = character(),
    show_col_types = FALSE,
    progress = FALSE
  )
  
  names(raw) <- trimws(names(raw))
  names(dev) <- trimws(names(dev))
  
  required <- c("stay_id", "si_time", "death_time", "death_30d",
                TIME_COLS, TEMP_COLS)
  
  missing_fields <- setdiff(required, names(raw))
  
  if (length(missing_fields)) {
    stop(
      "Missing fields: ",
      paste(missing_fields, collapse = ", ")
    )
  }
  
  if (!"stay_id" %in% names(dev)) {
    stop("mimiciv2.csv has no stay_id field")
  }
  
  raw$stay_id <- trimws(as.character(raw$stay_id))
  
  if (any(missing_like(raw$stay_id)) ||
      anyDuplicated(raw$stay_id)) {
    stop("Missing or duplicated stay_id in mimiciv.csv")
  }
  
  dev_ids <- unique(trimws(as.character(dev$stay_id)))
  dev_ids <- dev_ids[!missing_like(dev_ids)]
  
  
  temp_columns <- c(TIME_COLS, TEMP_COLS)
  
  tlong <- raw %>%
    select(stay_id, all_of(temp_columns)) %>%
    mutate(across(all_of(temp_columns), to_num)) %>%
    pivot_longer(
      cols = all_of(temp_columns),
      names_to = c(".value", "idx"),
      names_pattern = "^(time|temp)([0-9]+)$"
    ) %>%
    mutate(idx = as.integer(idx)) %>%
    filter(
      is.finite(time),
      is.finite(temp),
      time >= 0,
      time < 72,
      temp >= 32,
      temp <= 44
    ) %>%
    arrange(stay_id, time, idx) %>%
    mutate(
      z = (temp - MIMIC_MEAN) / MIMIC_SD,
      e_HT = (z - (-0.89548 - 0.00298 * time + 0.00010 * time^2))^2,
      e_NT = (z - (-0.00667 + 0.00050 * time - 0.00001 * time^2))^2,
      e_HFR = (z - (1.35157 - 0.06946 * time + 0.00065 * time^2))^2,
      e_HSR = (z - (1.22203 - 0.00590 * time - 0.00007 * time^2))^2
    )
  
  classify_at <- function(hours) {
    tlong %>%
      filter(time < hours) %>%
      group_by(stay_id) %>%
      summarise(
        across(c(e_HT, e_NT, e_HFR, e_HSR), sum),
        .groups = "drop"
      ) %>%
      mutate(
        best = pmin(e_HT, e_NT, e_HFR, e_HSR),
        phenotype = case_when(
          best == e_HT  ~ "HT",
          best == e_NT  ~ "NT",
          best == e_HFR ~ "HFR",
          best == e_HSR ~ "HSR",
          TRUE ~ NA_character_
        )
      ) %>%
      select(stay_id, phenotype)
  }
  
  eligible_temp <- tlong %>%
    group_by(stay_id) %>%
    summarise(
      n24 = sum(time < 24),
      n24_72 = sum(time >= 24),
      entry_days = max(time) / 24,
      .groups = "drop"
    )
  
  cls24 <- classify_at(24) %>% rename(class24 = phenotype)
  cls72 <- classify_at(72) %>% rename(class72 = phenotype)
  
  raw$si_time_dt <- parse_dt(raw$si_time)
  raw$death_time_dt <- parse_dt(raw$death_time)
  raw$death_30d_flag <- to_bin(raw$death_30d)
  
  if (anyNA(raw$si_time_dt)) {
    stop("si_time contains missing or unparseable values.")
  }
  if (any(!missing_like(raw$death_time) & is.na(raw$death_time_dt))) {
    stop("death_time contains unparseable values.")
  }
  if (anyNA(raw$death_30d_flag)) {
    stop("death_30d contains missing or unrecognized values.")
  }
  
  raw <- raw %>%
    mutate(
      death_si_h = as.numeric(difftime(death_time_dt, si_time_dt,
                                       units = "hours")),
      cohort = if_else(stay_id %in% dev_ids,
                       COHORTS[1], COHORTS[2])
    )
  
  if (any(raw$death_si_h < 0, na.rm = TRUE)) {
    stop("death_time contains values earlier than si_time.")
  }
  if (any(raw$death_30d_flag == 1L &
          (is.na(raw$death_si_h) | raw$death_si_h <= 0 |
           raw$death_si_h > 30 * 24))) {
    stop("death_30d conflicts with death_time or si_time.")
  }
  if (any(raw$death_30d_flag == 0L & !is.na(raw$death_si_h) &
          raw$death_si_h <= 30 * 24)) {
    stop("Inconsistent 30-day death flag.")
  }
  
  cohort_totals <- raw %>% count(cohort, name = "cohort_n")
  
  patients <- raw %>%
    transmute(
      stay_id,
      cohort,
      event = death_30d_flag,
      exit_days = if_else(event == 1L, death_si_h / 24, 30)
    ) %>%
    left_join(eligible_temp, by = "stay_id") %>%
    left_join(cls24, by = "stay_id") %>%
    left_join(cls72, by = "stay_id")
  
  stopifnot(
    nrow(patients) == nrow(raw),
    !anyDuplicated(patients$stay_id),
    all(COHORTS %in% patients$cohort)
  )
  
  bad_temp <- patients %>%
    filter(
      is.na(n24) | is.na(n24_72) | n24 < 3 | n24_72 < 3 |
        is.na(class24) | is.na(class72)
    )
  
  if (nrow(bad_temp)) {
    print(
      bad_temp %>%
        select(stay_id, cohort, n24, n24_72, class24, class72),
      n = Inf
    )
    stop("Patients do not meet the original temperature classification requirements. No patients were removed; check source data.")
  }
  
  valid_interval <- with(
    patients,
    is.finite(entry_days) & is.finite(exit_days) &
      exit_days > entry_days & !is.na(event)
  )
  
  bad_interval <- patients[!valid_interval, , drop = FALSE]
  
  if (nrow(bad_interval)) {
    cat("\nExcluded invalid Cox risk intervals (same rule as Table 2):\n")
    print(
      bad_interval %>%
        mutate(gap_hours = (exit_days - entry_days) * 24) %>%
        select(stay_id, cohort, event, entry_days, exit_days, gap_hours),
      n = Inf
    )
    print(
      bad_interval %>%
        count(cohort, name = "excluded_invalid_interval")
    )
  }
  
  dat <- patients[valid_interval, , drop = FALSE]
  
  if (!all(COHORTS %in% dat$cohort)) {
    stop("At least one cohort is absent after valid-interval restriction.")
  }
  
  riskset_summary <- dat %>%
    group_by(cohort) %>%
    summarise(
      cohort_n = n(),
      deaths = sum(event),
      mortality = round(100 * mean(event), 2),
      .groups = "drop"
    )
  
  cat("\nOriginal cohort denominators (used for the 1% pathway threshold):\n")
  print(cohort_totals)
  
  cat("\nValid Cox risk-set population used for Figure 4:\n")
  print(riskset_summary)
  
  cat("\nTotal original patients:", nrow(raw), "\n")
  cat("Excluded invalid risk intervals:", nrow(bad_interval), "\n")
  cat("Final Figure 4 analysis patients:", nrow(dat), "\n")
  
  heat_data <- dat %>%
    group_by(cohort, class24, class72) %>%
    summarise(
      patients = n(),
      deaths = sum(event),
      .groups = "drop"
    ) %>%
    complete(
      cohort = COHORTS,
      class24 = SUBTYPES,
      class72 = SUBTYPES,
      fill = list(
        patients = 0L,
        deaths = 0
      )
    ) %>%
    left_join(
      cohort_totals,
      by = "cohort"
    ) %>%
    mutate(
      proportion = patients / cohort_n,
      
      mortality = if_else(
        patients > 0,
        100 * deaths / patients,
        NA_real_
      ),
      
      displayed = proportion >= MIN_PROPORTION,
      
      plot_mortality = if_else(
        displayed,
        mortality,
        NA_real_
      ),
      
      label_rate = if_else(
        displayed,
        sprintf("%.1f%%", mortality),
        "\u2014"
      ),
      
      label_count = if_else(
        displayed,
        sprintf("(%s/%s)", formatC(deaths, format = "d", big.mark = ","), formatC(patients, format = "d", big.mark = ",")),
        ""
      ),
      
      class24 = factor(class24, levels = SUBTYPES),
      class72 = factor(class72, levels = SUBTYPES),
      cohort = factor(cohort, levels = COHORTS)
    )
  
  stopifnot(
    nrow(heat_data) == 32,
    sum(heat_data$patients) == nrow(dat),
    sum(heat_data$deaths) == sum(dat$event)
  )
  
  if (!any(heat_data$displayed)) {
    stop("No transition pathways meet the display threshold")
  }
  
  stopifnot(sum(cohort_totals$cohort_n) == nrow(raw))
  
  FILL_MAX <- min(
    100,
    max(
      10,
      ceiling(
        max(heat_data$plot_mortality, na.rm = TRUE) / 10
      ) * 10
    )
  )
  
  FILL_BREAKS <- pretty(c(0, FILL_MAX), n = 4)
  
  FILL_BREAKS <- FILL_BREAKS[
    FILL_BREAKS >= 0 & FILL_BREAKS <= FILL_MAX
  ]
  
  FILL_BREAKS <- sort(unique(c(
    0, FILL_BREAKS, FILL_MAX
  )))
  
  fill_palette <- scales::col_numeric(
    palette = HEAT_COLORS,
    domain = c(0, FILL_MAX),
    na.color = COL_GRAY
  )
  
  contrast_color <- function(colors) {
    rgb <- grDevices::col2rgb(colors) / 255
    
    rgb_linear <- ifelse(
      rgb <= 0.04045,
      rgb / 12.92,
      ((rgb + 0.055) / 1.055)^2.4
    )
    
    luminance <- as.numeric(
      c(0.2126, 0.7152, 0.0722) %*% rgb_linear
    )
    
    ifelse(luminance > 0.179, COL_TEXT, "#FFFFFF")
  }
  
  heat_data <- heat_data %>%
    mutate(
      tile_color = fill_palette(plot_mortality),
      text_color = contrast_color(tile_color),
      text_color = if_else(
        displayed,
        text_color,
        "#FFFFFF"
      )
    )
  
  cat("\nTransition-specific mortality:\n")
  
  print(
    heat_data %>%
      arrange(cohort, class24, class72) %>%
      transmute(
        cohort,
        class24,
        class72,
        patients,
        deaths,
        proportion_pct = round(100 * proportion, 2),
        mortality_pct = round(mortality, 2),
        displayed
      ),
    n = Inf
  )
  
  cat("\nDisplayed and masked pathways in the valid Cox risk set:\n")
  
  print(
    heat_data %>%
      group_by(cohort) %>%
      summarise(
        displayed_pathways = sum(displayed),
        masked_pathways = sum(!displayed),
        displayed_patients = sum(patients[displayed]),
        masked_patients = sum(patients[!displayed]),
        total_patients = sum(patients),
        .groups = "drop"
      )
  )
  
  
  make_heatmap <- function(cohort_name, panel_tag) {
    
    dd <- heat_data %>%
      filter(cohort == cohort_name)
    
    shown <- dd %>%
      filter(displayed)
    
    masked <- dd %>%
      filter(!displayed)
    
    ggplot(dd, aes(x = class72, y = class24)) +
      
      geom_tile(
        aes(fill = plot_mortality),
        width = 0.94,
        height = 0.94,
        colour = NA
      ) +
      
      geom_text(
        data = shown,
        aes(
          label = label_rate,
          colour = text_color
        ),
        family = FONT,
        fontface = "bold",
        size = 3.65,
        nudge_y = 0.13
      ) +
      
      geom_text(
        data = shown,
        aes(
          label = label_count,
          colour = text_color
        ),
        family = FONT,
        fontface = "plain",
        size = 2.65,
        nudge_y = -0.18
      ) +
      
      geom_text(
        data = masked,
        aes(label = label_rate),
        family = FONT,
        fontface = "bold",
        size = 4.2,
        colour = "#FFFFFF"
      ) +
      
      scale_colour_identity(guide = "none") +
      
      scale_fill_gradientn(
        colours = HEAT_COLORS,
        limits = c(0, FILL_MAX),
        breaks = FILL_BREAKS,
        labels = function(x) sprintf("%.0f%%", x),
        na.value = COL_GRAY,
        name = NULL
      ) +
      
      scale_x_discrete(
        limits = SUBTYPES,
        position = "top",
        expand = expansion(add = 0.58),
        drop = FALSE
      ) +
      
      scale_y_discrete(
        limits = rev(SUBTYPES),
        expand = expansion(add = 0.58),
        drop = FALSE
      ) +
      
      coord_fixed(
        ratio = 1,
        clip = "off"
      ) +
      
      labs(
        title = panel_tag,
        x = "72-h classification",
        y = "24-h classification"
      ) +
      
      guides(
        fill = guide_colourbar(
          direction = "horizontal",
          label.position = "bottom",
          barwidth = grid::unit(6.0, "cm"),
          barheight = grid::unit(0.27, "cm"),
          ticks = TRUE,
          ticks.colour = "#343D47",
          frame.colour = "#343D47",
          frame.linewidth = 0.35
        )
      ) +
      
      theme_minimal(
        base_size = 9.5,
        base_family = FONT
      ) +
      
      theme(
        plot.title.position = "plot",
        
        plot.title = element_text(
          family = FONT,
          face = "bold",
          size = 10.5,
          colour = COL_TEXT,
          hjust = 0,
          margin = margin(b = 5)
        ),
        
        axis.title.x.top = element_text(
          family = FONT,
          size = 10,
          face = "bold",
          colour = COL_TEXT,
          margin = margin(b = 9)
        ),
        
        axis.title.y = element_text(
          family = FONT,
          size = 10,
          face = "bold",
          colour = COL_TEXT,
          margin = margin(r = 5)
        ),
        
        axis.text.x.top = element_text(
          size = 9.5,
          face = "bold",
          colour = "#222222",
          margin = margin(b = 2)
        ),
        
        axis.text.y = element_text(
          size = 9.5,
          face = "bold",
          colour = "#222222",
          margin = margin(r = 2)
        ),
        
        axis.ticks = element_blank(),
        axis.line = element_blank(),
        panel.grid = element_blank(),
        
        legend.position = "bottom",
        legend.direction = "horizontal",
        legend.justification = "center",
        legend.box.just = "center",
        legend.title = element_blank(),
        
        legend.text = element_text(
          family = FONT,
          size = 8.5,
          colour = "#29313A"
        ),
        
        legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(t = 3),
        
        plot.background = element_rect(
          fill = "white",
          colour = NA
        ),
        
        plot.margin = margin(
          t = 5,
          r = 5,
          b = 1,
          l = 5
        )
      )
  }
  
  pA <- make_heatmap(
    COHORTS[1],
    panel_tag = "A"
  )
  
  pB <- make_heatmap(
    COHORTS[2],
    panel_tag = "B"
  )
  
  fig <- wrap_plots(
    pA, pB,
    nrow = 1,
    widths = c(1, 1)
  ) +
    plot_layout(guides = "collect") &
    theme(
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.justification = "center",
      legend.box.just = "center",
      legend.title = element_blank(),
      text = element_text(family = FONT),
      plot.background = element_rect(
        fill = "white",
        colour = NA
      )
    )
  
  
  ggsave(
    filename = FIG_FILE,
    plot = fig,
    width = FIG_WIDTH,
    height = FIG_HEIGHT,
    units = "in",
    device = grDevices::cairo_pdf,
    family = FONT,
    bg = "white",
    limitsize = FALSE
  )
  
  print(fig)
  
  cat("\nSaved PDF:\n", FIG_FILE, "\n", sep = "")
})


run_module("Table 2", {
  main_file <- "mimiciv.csv"
  primary_id_file <- "mimiciv2.csv"
  title <- paste0("Table 2. Associations of temperature-trajectory subphenotype transitions from 24 h to 72 h ",
                  "with 30-day all-cause mortality")
  output_file <- paste0(title, ".docx")
  threshold <- 0.01
  mimic_mean <- 37.00390749
  mimic_sd <- 0.59453999
  time_cols <- paste0("time", 1:72)
  temp_cols <- paste0("temp", 1:72)
  class_levels <- c("HSR", "HFR", "NT", "HT")
  cohorts <- c("Primary cohort", "Temporal validation cohort")
  
  missing_like <- function(x) {
    z <- toupper(trimws(as.character(x)))
    is.na(z) | z %in% c("", "NA", "N/A", "NULL", "NAN", "NONE", "MISSING", ".")
  }
  
  to_num <- function(x) {
    z <- trimws(as.character(x))
    z[missing_like(z)] <- NA_character_
    suppressWarnings(as.numeric(z))
  }
  
  to_binary <- function(x) {
    z <- tolower(trimws(as.character(x)))
    out <- rep(NA_integer_, length(z))
    out[z %in% c("1", "1.0", "true", "t", "yes", "y", "dead", "death", "deceased", "expired")] <- 1L
    out[z %in% c("0", "0.0", "false", "f", "no", "n", "alive", "survived", "survival")] <- 0L
    out
  }
  
  parse_dt <- function(x) {
    z <- trimws(as.character(x))
    z[missing_like(z)] <- NA_character_
    z <- sub("T", " ", z, fixed = TRUE)
    z <- sub("[[:space:]]+UTC$", "+0000", z, ignore.case = TRUE)
    z <- sub("Z$", "+0000", z)
    z <- sub("([+-][0-9]{2}):([0-9]{2})$", "\\1\\2", z, perl = TRUE)
    
    result <- as.POSIXct(rep(NA_real_, length(z)), origin = "1970-01-01", tz = "UTC")
    formats <- c(
      "%Y-%m-%d %H:%M:%OS%z", "%Y/%m/%d %H:%M:%OS%z",
      "%Y-%m-%d %H:%M%z", "%Y/%m/%d %H:%M%z",
      "%Y-%m-%d %H:%M:%OS", "%Y/%m/%d %H:%M:%OS",
      "%Y-%m-%d %H:%M", "%Y/%m/%d %H:%M",
      "%Y-%m-%d", "%Y/%m/%d",
      "%m/%d/%Y %H:%M:%OS", "%m/%d/%Y %H:%M",
      "%d/%m/%Y %H:%M:%OS", "%d/%m/%Y %H:%M"
    )
    
    for (fmt in formats) {
      i <- which(!is.na(z) & is.na(result))
      if (!length(i)) break
      parsed <- suppressWarnings(as.POSIXct(z[i], format = fmt, tz = "UTC"))
      result[i[!is.na(parsed)]] <- parsed[!is.na(parsed)]
    }
    result
  }
  
  raw <- read_csv(
    main_file,
    col_types = cols(.default = col_character()),
    na = character(),
    show_col_types = FALSE,
    progress = FALSE
  )
  names(raw) <- trimws(names(raw))
  
  needed <- c("stay_id", "si_time", "death_time", "death_30d", time_cols, temp_cols)
  absent <- setdiff(needed, names(raw))
  if (length(absent)) stop("Missing columns in mimiciv.csv: ", paste(absent, collapse = ", "))
  
  raw$stay_id <- trimws(as.character(raw$stay_id))
  if (any(missing_like(raw$stay_id)) || anyDuplicated(raw$stay_id)) {
    stop("mimiciv.csv must contain one non-missing row per stay_id.")
  }
  
  primary_ids_data <- read_csv(
    primary_id_file,
    col_types = cols(.default = col_character()),
    na = character(),
    show_col_types = FALSE,
    progress = FALSE
  )
  names(primary_ids_data) <- trimws(names(primary_ids_data))
  if (!"stay_id" %in% names(primary_ids_data)) stop("mimiciv2.csv must contain a stay_id column.")
  
  primary_ids <- unique(trimws(as.character(primary_ids_data$stay_id)))
  primary_ids <- primary_ids[!missing_like(primary_ids)]
  primary_ids <- intersect(primary_ids, raw$stay_id)
  if (!length(primary_ids)) stop("No primary-cohort stay_id values matched mimiciv.csv.")
  
  raw <- raw %>%
    mutate(cohort = if_else(stay_id %in% primary_ids, "Primary cohort", "Temporal validation cohort"))
  
  raw$si_time_dt <- parse_dt(raw$si_time)
  raw$death_time_dt <- parse_dt(raw$death_time)
  raw$death_30d_flag <- to_binary(raw$death_30d)
  
  if (anyNA(raw$si_time_dt)) stop("si_time contains missing or unparseable values.")
  if (any(!missing_like(raw$death_time) & is.na(raw$death_time_dt))) {
    stop("death_time contains unparseable values.")
  }
  if (anyNA(raw$death_30d_flag)) stop("death_30d contains missing or unrecognized values.")
  
  raw <- raw %>%
    mutate(death_si_h = as.numeric(difftime(death_time_dt, si_time_dt, units = "hours")))
  
  if (any(raw$death_si_h < 0, na.rm = TRUE)) {
    stop("death_time contains values earlier than si_time.")
  }
  
  tlong <- raw %>%
    select(stay_id, all_of(time_cols), all_of(temp_cols)) %>%
    mutate(across(all_of(c(time_cols, temp_cols)), to_num)) %>%
    pivot_longer(
      cols = all_of(c(time_cols, temp_cols)),
      names_to = c(".value", "idx"),
      names_pattern = "^(time|temp)([0-9]+)$"
    ) %>%
    mutate(idx = as.integer(idx)) %>%
    filter(is.finite(time), is.finite(temp), time >= 0, time < 72, temp >= 32, temp <= 44) %>%
    arrange(stay_id, time, idx) %>%
    mutate(
      z = (temp - mimic_mean) / mimic_sd,
      tr_HT = -0.89548 - 0.00298 * time + 0.00010 * time^2,
      tr_NT = -0.00667 + 0.00050 * time - 0.00001 * time^2,
      tr_HFR = 1.35157 - 0.06946 * time + 0.00065 * time^2,
      tr_HSR = 1.22203 - 0.00590 * time - 0.00007 * time^2,
      e_HT = (z - tr_HT)^2,
      e_NT = (z - tr_NT)^2,
      e_HFR = (z - tr_HFR)^2,
      e_HSR = (z - tr_HSR)^2
    )
  
  classify_window <- function(data, upper) {
    data %>%
      filter(time < upper) %>%
      group_by(stay_id) %>%
      summarise(
        e_HT = sum(e_HT),
        e_NT = sum(e_NT),
        e_HFR = sum(e_HFR),
        e_HSR = sum(e_HSR),
        .groups = "drop"
      ) %>%
      mutate(
        best = pmin(e_HT, e_NT, e_HFR, e_HSR),
        phenotype = case_when(
          best == e_HT ~ "HT",
          best == e_NT ~ "NT",
          best == e_HFR ~ "HFR",
          best == e_HSR ~ "HSR",
          TRUE ~ NA_character_
        )
      ) %>%
      select(stay_id, phenotype)
  }
  
  if (any(raw$death_30d_flag == 1L &
          (is.na(raw$death_si_h) | raw$death_si_h <= 0 | raw$death_si_h > 30 * 24))) {
    stop("death_30d conflicts with death_time or si_time.")
  }
  if (any(raw$death_30d_flag == 0L & !is.na(raw$death_si_h) &
          raw$death_si_h <= 30 * 24)) stop("Inconsistent 30-day death flag.")
  
  eligible_temp <- tlong %>%
    group_by(stay_id) %>%
    summarise(n24 = sum(time < 24), n24_72 = sum(time >= 24),
              entry_days = max(time) / 24, .groups = "drop")
  c24 <- classify_window(tlong, 24) %>% rename(class24 = phenotype)
  c72 <- classify_window(tlong, 72) %>% rename(class72 = phenotype)
  cohort_totals <- raw %>% count(cohort, name = "cohort_n")
  
  patients <- raw %>%
    transmute(stay_id, cohort, event = death_30d_flag,
              exit_days = if_else(event == 1L, death_si_h / 24, 30)) %>%
    left_join(eligible_temp, by = "stay_id") %>%
    left_join(c24, by = "stay_id") %>%
    left_join(c72, by = "stay_id")
  stopifnot(nrow(patients) == nrow(raw), !anyDuplicated(patients$stay_id),
            all(cohorts %in% patients$cohort))
  
  bad_temp <- patients %>%
    filter(is.na(n24) | is.na(n24_72) | n24 < 3 | n24_72 < 3 |
             is.na(class24) | is.na(class72))
  if (nrow(bad_temp)) {
    print(bad_temp %>% select(stay_id, cohort, n24, n24_72, class24, class72), n = Inf)
    stop("Input cohort contains patients not meeting the original temperature classification requirements. No patients were removed; check source data.")
  }
  valid_interval <- with(patients, is.finite(entry_days) & is.finite(exit_days) &
                           exit_days > entry_days & !is.na(event))
  bad_interval <- patients[!valid_interval, , drop = FALSE]
  if (nrow(bad_interval)) {
    cat("\nExcluded invalid Cox risk intervals (original timestamps unchanged):\n")
    print(bad_interval %>% select(stay_id, cohort, event, entry_days, exit_days), n = Inf)
    print(bad_interval %>% count(cohort, name = "excluded_invalid_interval"))
  }
  patients <- patients[valid_interval, , drop = FALSE]
  
  all_counts <- patients %>%
    group_by(cohort, class24, class72) %>%
    summarise(n = n(), deaths = sum(event), .groups = "drop") %>%
    left_join(cohort_totals, by = "cohort") %>%
    mutate(proportion = n / cohort_n)
  counts <- all_counts %>% filter(proportion >= threshold)
  if (!nrow(counts)) stop("No pathways meet the 1% inclusion threshold.")
  path_keys <- c("cohort", "class24", "class72")
  excluded_paths <- all_counts %>% filter(proportion < threshold)
  cat("\nPathways excluded before Cox modeling (<1% of the full cohort):\n")
  print(excluded_paths, n = Inf, width = Inf)
  patients <- patients %>% semi_join(counts, by = path_keys)
  stopifnot(nrow(patients) == sum(counts$n), !anyDuplicated(patients$stay_id))
  stopifnot(sum(cohort_totals$cohort_n) == nrow(bad_interval) +
              sum(excluded_paths$n) + nrow(patients))
  cat("\nFinal Cox analysis cohort after pathway exclusion:\n")
  print(patients %>% group_by(cohort) %>% summarise(
    patients = n(), deaths = sum(event),
    deaths_before_or_at_72h = sum(event == 1L & exit_days <= 3), .groups = "drop"))
  
  fit_group <- function(cohort_name, initial) {
    d <- patients %>% filter(cohort == cohort_name, class24 == initial)
    out <- counts %>% filter(cohort == cohort_name, class24 == initial) %>%
      mutate(hr = NA_real_, low = NA_real_, high = NA_real_, p = NA_real_)
    if (!nrow(out)) return(out)
    ref <- which(out$class72 == initial)
    label <- paste(cohort_name, initial, sep = " / ")
    if (length(ref) != 1L) {
      warning(label, ": unchanged reference group absent; HRs not estimable.")
      return(out)
    }
    out$hr[ref] <- 1
    if (out$deaths[ref] == 0L) {
      warning(label, ": zero deaths in reference group; HRs not estimable.")
      return(out)
    }
    zero <- out$class72[out$deaths == 0L]
    if (length(zero)) {
      warning(label, ": zero-event paths retained in risk sets; their HRs marked not estimable: ", paste(zero, collapse = ", "))
    }
    d_fit <- d
    d_fit$destination <- factor(d_fit$class72,
                                levels = c(initial, setdiff(class_levels, initial)))
    d_fit$destination <- droplevels(d_fit$destination)
    if (nlevels(d_fit$destination) < 2L) return(out)
    
    fit_warnings <- character()
    fit <- tryCatch(
      withCallingHandlers(
        survival::coxph(Surv(entry_days, exit_days, event) ~ destination,
                        data = d_fit, ties = "efron", x = TRUE, na.action = na.fail,
                        control = survival::coxph.control(iter.max = 40)),
        warning = function(w) {
          fit_warnings <<- c(fit_warnings, conditionMessage(w))
          invokeRestart("muffleWarning")
        }),
      error = function(e) {
        warning(label, ": Cox model failed: ", conditionMessage(e))
        NULL
      })
    if (is.null(fit)) return(out)
    stopifnot(fit$n == nrow(d_fit))
    beta <- stats::coef(fit)
    se <- sqrt(diag(stats::vcov(fit)))
    bad_terms <- integer()
    for (w in fit_warnings) {
      warning(label, ": ", w)
      if (grepl("Loglik converged before variable", w, fixed = TRUE) &&
          grepl("coefficient may be infinite", w, fixed = TRUE)) {
        idx <- sub(".*Loglik converged before variable[[:space:]]+([0-9,[:space:]]+);.*", "\\1", w)
        idx <- suppressWarnings(as.integer(trimws(strsplit(idx, ",", fixed = TRUE)[[1]])))
        if (!length(idx) || anyNA(idx) || any(!idx %in% seq_along(beta))) return(out)
        bad_terms <- union(bad_terms, idx)
      } else {
        return(out)
      }
    }
    for (i in seq_len(nrow(out))) {
      dest <- out$class72[i]
      if (dest == initial || dest %in% zero) next
      j <- match(paste0("destination", dest), names(beta))
      if (is.na(j) || j %in% bad_terms || !is.finite(beta[j]) ||
          !is.finite(se[j]) || se[j] <= 0) next
      b <- unname(beta[j]); s <- unname(se[j])
      ci <- exp(c(b - qnorm(.975) * s, b + qnorm(.975) * s))
      hr <- exp(b)
      if (any(!is.finite(c(hr, ci))) || any(c(hr, ci) <= 0)) next
      out$hr[i] <- hr
      out$low[i] <- ci[1]
      out$high[i] <- ci[2]
      out$p[i] <- 2 * pnorm(abs(b / s), lower.tail = FALSE)
    }
    if (!length(bad_terms)) {
      ph <- tryCatch(survival::cox.zph(fit), error = function(e) NULL)
      if (!is.null(ph)) {
        cat("\nPH test:", label, "\n")
        print(ph$table)
      }
    }
    out
  }
  
  results <- bind_rows(lapply(cohorts, function(cohort_name) {
    bind_rows(lapply(class_levels, function(initial) fit_group(cohort_name, initial)))
  })) %>%
    group_by(cohort) %>%
    mutate(q = p.adjust(p, method = "BH", n = sum(!is.na(p)))) %>%
    ungroup()
  
  cat("\nRetained pathways only; BH adjustment within each cohort:\n")
  print(results, n = Inf, width = Inf)
  
  shown <- results
  stopifnot(all(shown$proportion >= threshold))
  
  fmt_p <- function(x) ifelse(is.na(x), "—", ifelse(x < .001, "<0.001", sprintf("%.3f", x)))
  fmt_n <- function(x) formatC(x, format = "d", big.mark = "")
  formatted <- shown %>%
    mutate(mort = paste0(fmt_n(deaths), "/", fmt_n(n), " (", sprintf("%.1f", 100*deaths/n), ")"),
           hr_ci = case_when(
             class24 == class72 & is.finite(hr) ~ "1.00 (reference)",
             is.finite(hr) & is.finite(low) & is.finite(high) ~ sprintf("%.2f (%.2f–%.2f)", hr, low, high),
             TRUE ~ "NE"),
           p_text = fmt_p(p), q_text = fmt_p(q),
           key = factor(if_else(cohort == cohorts[1], "primary", "temporal"),
                        levels = c("primary", "temporal"))) %>%
    select(class24, class72, key, mort, hr_ci, p_text, q_text) %>%
    pivot_wider(names_from = key, values_from = c(mort, hr_ci, p_text, q_text),
                names_glue = "{key}_{.value}", values_fill = "—", names_expand = TRUE) %>%
    mutate(initial_order = match(class24, class_levels),
           stable_order = class24 != class72, final_order = match(class72, class_levels)) %>%
    arrange(initial_order, stable_order, final_order) %>%
    select(class24, class72, primary_mort, primary_hr_ci, primary_p_text, primary_q_text,
           temporal_mort, temporal_hr_ci, temporal_p_text, temporal_q_text)
  
  ft <- flextable(formatted)
  ft <- set_header_labels(ft, class24 = "24-h\nclassification", class72 = "72-h\nclassification",
                          primary_mort = "Deaths/N (%)", primary_hr_ci = "HR (95% CI)", primary_p_text = "p", primary_q_text = "q",
                          temporal_mort = "Deaths/N (%)", temporal_hr_ci = "HR (95% CI)", temporal_p_text = "p", temporal_q_text = "q")
  ft <- add_header_row(ft, values = c("", "", cohorts), colwidths = c(1, 1, 4, 4))
  ft <- merge_v(ft, j = "class24", part = "body")
  for (j in 1:2) ft <- merge_at(ft, i = 1:2, j = j, part = "header")
  ft <- compose(ft, i = 1, j = "class24", part = "header", value = as_paragraph("24-h\nclassification"))
  ft <- compose(ft, i = 1, j = "class72", part = "header", value = as_paragraph("72-h\nclassification"))
  ft <- font(ft, fontname = "Arial", part = "all")
  ft <- fontsize(ft, size = 9, part = "body")
  ft <- fontsize(ft, size = 9.5, part = "header")
  ft <- bold(ft, part = "header")
  ft <- bold(ft, j = "class24", part = "body")
  ft <- italic(ft, i = 2, j = c(5, 6, 9, 10), part = "header")
  ft <- align(ft, align = "center", part = "all")
  ft <- valign(ft, valign = "center", part = "all")
  ft <- padding(ft, padding.top = 3, padding.bottom = 3, padding.left = 0, padding.right = 0, part = "all")
  ft <- line_spacing(ft, space = 1, part = "all")
  ft <- border_remove(ft)
  rule <- fp_border(color = "black", width = 0.75)
  light <- fp_border(color = "#B0B0B0", width = 0.4)
  ft <- hline_top(ft, border = rule, part = "header")
  ft <- hline(ft, i = 1, j = 3:10, border = fp_border(color = "black", width = 0.5), part = "header")
  ft <- hline_bottom(ft, border = rule, part = "header")
  ends <- which(!duplicated(formatted$class24, fromLast = TRUE))
  if (length(ends) > 1L) ft <- hline(ft, i = head(ends, -1), border = light, part = "body")
  ft <- hline_bottom(ft, border = rule, part = "body")
  ft <- fix_border_issues(ft)
  ft <- width(ft, j = 1:10, width = c(1.02, 1.02, 1.42, 1.54, .58, .58, 1.42, 1.54, .58, .58))
  ft <- set_table_properties(ft, layout = "fixed", align = "center",
                             opts_word = list(split = FALSE, repeat_headers = TRUE))
  
  notes <- c(
    "Values are deaths/total patients (%) and unadjusted hazard ratios (HRs) with 95% CIs from Cox proportional hazards models. Within each 24-h subphenotype, unchanged classification at 72 h served as the reference.",
    "Time was measured from suspected infection, with delayed entry at the last valid temperature measurement within the 72-h window and follow-up through day 30.",
    "Only pathways accounting for ≥1% of the corresponding full cohort were included in the analyses. Two-sided Wald p values and Benjamini–Hochberg-adjusted q values are reported, with adjustment across all estimable nonreference comparisons within each cohort. Confidence intervals were not adjusted for multiple comparisons.",
    "CI, confidence interval; HR, hazard ratio; HSR, Hyperthermic slow resolvers; HFR, Hyperthermic fast resolvers; NT, Normothermic; HT, Hypothermic."
  )
  if (any(results$class24 != results$class72 & results$deaths == 0L)) {
    notes <- c(notes[1:3], "Zero-event nonreference pathways were retained in the risk sets; their hazard ratios were not estimable.", notes[4])
  }
  if (any(shown$class24 != shown$class72 & is.na(shown$hr))) {
    notes <- c(notes, "NE, not estimable.")
  }
  note_style <- fp_text(font.family = "Arial", font.size = 8)
  italic_style <- fp_text(font.family = "Arial", font.size = 8, italic = TRUE)
  add_note <- function(doc, note) {
    matches <- gregexpr("\\b[pq]\\b", note, perl = TRUE)[[1]]
    if (matches[1] == -1L) {
      runs <- list(ftext(note, note_style))
    } else {
      runs <- list(); pos <- 1L
      for (i in matches) {
        if (i > pos) runs <- c(runs, list(ftext(substr(note, pos, i - 1L), note_style)))
        runs <- c(runs, list(ftext(substr(note, i, i), italic_style)))
        pos <- i + 1L
      }
      if (pos <= nchar(note)) runs <- c(runs, list(ftext(substr(note, pos, nchar(note)), note_style)))
    }
    para <- do.call(fpar, c(runs, list(fp_p = fp_par(text.align = "left",
                                                     padding.top = 0, padding.bottom = 0, line_spacing = 1))))
    body_add_fpar(doc, para)
  }
  
  doc <- read_docx()
  doc <- body_set_default_section(doc, prop_section(
    page_size = page_size(width = 11.69, height = 8.27, orient = "landscape"),
    page_margins = page_mar(top = .45, bottom = .45, left = .55, right = .55)))
  doc <- body_add_fpar(doc, fpar(ftext(title, fp_text(font.family = "Arial", font.size = 10.5, bold = TRUE)),
                                 fp_p = fp_par(text.align = "left", padding.bottom = 4, line_spacing = 1)))
  doc <- body_add_flextable(doc, ft)
  for (note in notes) doc <- add_note(doc, note)
  print(doc, target = output_file)
  cat("\nSaved Word table:\n", output_file, "\n", sep = "")
})


run_module("Figures S8–S9", {
  MAIN <- 'mimiciv.csv'
  PRIMARY_IDS <- 'mimiciv2.csv'
  SEED <- 20260101L
  MU <- 37.00390749
  SD <- 0.59453999
  RATIO <- 2L
  FONT <- 'sans'
  EXPORT_TABLES <- FALSE
  GROUPS <- c('HSR','HFR','NT','HT')
  
  OUT_S8 <- 'Figure S8. Covariate balance before and after propensity score matching for intravenous immunoglobulin therapy in the primary cohort.pdf'
  OUT_S9 <- 'Figure S9. Associations of intravenous immunoglobulin therapy with 30-day all-cause mortality across temperature-trajectory sepsis subphenotypes in the primary cohort.pdf'
  
  COL_BEFORE <- '#6B7785'
  COL_AFTER  <- '#B13A3A'
  COL_TEXT   <- '#1E1E1E'
  COL_RULE   <- '#222222'
  COL_LIGHT  <- '#7A7A7A'
  COL_VLINE  <- '#666666'
  COL_POINT  <- '#303030'
  COL_CI     <- '#787878'
  COL_REF    <- '#C9C9C9'
  
  LABELS <- c(
    sex='Male sex', age='Age', htn='Hypertension',
    chf='Congestive heart failure', cpd='Chronic pulmonary disease',
    dm='Diabetes mellitus', ckd='Chronic kidney disease',
    liver_dz='Chronic liver disease', immune_dys='Potential immune dysfunction',
    mv_pre='Prior mechanical ventilation', vaso_pre='Prior vasopressor use',
    crrt_pre='Prior CRRT',
    culture_gn='Gram-negative pathogen', culture_gp='Gram-positive pathogen',
    culture_fungal='Fungal pathogen', culture_other='Other pathogen',
    culture_negative='Negative culture', met_cancer='Metastatic cancer',
    sofa_baseline='Baseline SOFA score'
  )
  COVARS <- names(LABELS)
  CONT <- c('age','sofa_baseline')
  BIN <- setdiff(COVARS, CONT)
  
  missing_like <- function(x) {
    z <- toupper(trimws(as.character(x)))
    is.na(z) | z %in% c('', 'NA','N/A','NULL','NAN','NONE','MISSING','.')
  }
  num <- function(x) {
    z <- trimws(as.character(x))
    z[missing_like(z)] <- NA_character_
    z <- suppressWarnings(as.numeric(z))
    z[!is.finite(z)] <- NA_real_
    z
  }
  bin <- function(x, name) {
    z <- tolower(trimws(as.character(x)))
    z[missing_like(z)] <- NA_character_
    a <- rep(NA_real_, length(z))
    a[z %in% c('0','0.0','false','f','no','n','negative','female')] <- 0
    a[z %in% c('1','1.0','true','t','yes','y','positive','male','m')] <- 1
    if (any(!is.na(z) & is.na(a))) {
      stop('Unexpected binary coding in ', name, ': ',
           paste(unique(z[!is.na(z) & is.na(a)]), collapse=', '))
    }
    a
  }
  parse_dates <- function(x) {
    z <- trimws(as.character(x))
    z[missing_like(z)] <- NA_character_
    z <- sub('T', ' ', z, fixed = TRUE)
    out <- as.POSIXct(rep(NA_character_, length(z)), tz='UTC')
    for (f in c('%Y-%m-%d %H:%M:%OS','%Y-%m-%d %H:%M','%Y-%m-%d')) {
      i <- which(!is.na(z) & is.na(out))
      if (length(i)) out[i] <- as.POSIXct(z[i], format=f, tz='UTC')
    }
    out
  }
  fmt_p <- function(p) {
    if (!is.finite(p)) return('NE')
    if (p < .001) '<0.001' else sprintf('%.3f', p)
  }
  fmt_hr <- function(hr, lo, hi) {
    if (!all(is.finite(c(hr, lo, hi))) || any(c(hr, lo, hi) <= 0)) return('NE')
    sprintf('%.2f (%.2f\u2013%.2f)', hr, lo, hi)
  }
  
  if (!all(file.exists(c(MAIN, PRIMARY_IDS)))) {
    stop('Place mimiciv.csv and mimiciv2.csv in the R working directory.')
  }
  
  hdr <- names(readr::read_csv(MAIN, n_max = 0, show_col_types = FALSE))
  idx <- sort(intersect(
    as.integer(sub('^time','', grep('^time[0-9]+$', hdr, value = TRUE))),
    as.integer(sub('^temp','', grep('^temp[0-9]+$', hdr, value = TRUE)))
  ))
  if (!length(idx)) stop('No paired timeN/tempN columns.')
  
  tcols <- paste0('time', idx)
  vcols <- paste0('temp', idx)
  required <- c('stay_id','si_time','death_time','death_30d','ivig_flag','ivig_time_h', COVARS, tcols, vcols)
  if (length(setdiff(required, hdr))) stop('Missing columns: ', paste(setdiff(required, hdr), collapse=', '))
  
  raw <- readr::read_csv(MAIN,
                         col_select = all_of(required),
                         col_types = cols(.default = col_character()),
                         na = character(), show_col_types = FALSE, progress = FALSE)
  ids <- readr::read_csv(PRIMARY_IDS,
                         col_select = all_of('stay_id'),
                         col_types = cols(.default = col_character()),
                         show_col_types = FALSE)
  raw$stay_id <- trimws(raw$stay_id)
  ids <- unique(trimws(ids$stay_id))
  ids <- ids[!missing_like(ids)]
  if (any(missing_like(raw$stay_id)) || anyDuplicated(raw$stay_id)) {
    stop('Main data must have one valid row per stay_id.')
  }
  raw <- raw[raw$stay_id %in% ids, , drop = FALSE]
  if (!nrow(raw)) stop('No primary cohort patients.')
  
  for (v in c(CONT, 'ivig_time_h')) raw[[v]] <- num(raw[[v]])
  for (v in c(BIN, 'ivig_flag', 'death_30d')) raw[[v]] <- bin(raw[[v]], v)
  
  si <- parse_dates(raw$si_time)
  death <- parse_dates(raw$death_time)
  death_days <- as.numeric(difftime(death, si, units='days'))
  bad_death <- which(raw$death_30d == 1 & (!is.finite(death_days) | death_days <= 0 | death_days > 30))
  if (length(bad_death)) {
    stop('Invalid 30-day death times, n=', length(bad_death),
         '; examples: ', paste(head(raw$stay_id[bad_death]), collapse=', '))
  }
  raw$followup_days <- ifelse(raw$death_30d == 1, death_days, 30)
  raw$event30 <- raw$death_30d
  
  as_num_matrix <- function(d, columns) {
    a <- as.matrix(d[, columns, drop = FALSE])
    matrix(num(a), nrow = nrow(d), ncol = length(columns))
  }
  
  tt <- as_num_matrix(raw, tcols)
  te <- as_num_matrix(raw, vcols)
  valid72 <- is.finite(tt) & is.finite(te) & tt >= 0 & tt < 72 & te >= 32 & te <= 44
  params <- list(
    HT  = c(-.89548,-.00298,.00010),
    NT  = c(-.00667,.00050,-.00001),
    HFR = c(1.35157,-.06946,.00065),
    HSR = c(1.22203,-.00590,-.00007)
  )
  classify <- function(t, ztemp, valid) {
    z <- (ztemp - MU) / SD
    errors <- vapply(params, function(b) {
      e <- (z - (b[1] + b[2] * t + b[3] * t^2))^2
      e[!valid] <- 0
      rowSums(e)
    }, numeric(nrow(t)))
    errors <- matrix(errors, nrow = nrow(t), ncol = length(params))
    ans <- names(params)[max.col(-errors, ties.method = 'first')]
    ans[rowSums(valid) == 0] <- NA_character_
    ans
  }
  raw$class24 <- classify(tt, te, valid72 & tt < 24)
  raw$class72 <- classify(tt, te, valid72)
  raw$path <- ifelse(raw$class24 == 'HT' & raw$class72 == 'HT', 'HT\u2192HT',
                     ifelse(raw$class24 == 'HT' & raw$class72 == 'NT', 'HT\u2192NT',
                            ifelse(raw$class24 == 'NT' & raw$class72 == 'HT', 'NT\u2192HT', NA_character_)))
  
  valid <- !is.na(raw$ivig_flag) & !is.na(raw$event30) & !is.na(si) &
    is.finite(raw$followup_days) & raw$followup_days > 0 & !is.na(raw$class72) &
    (raw$ivig_flag == 0 | (is.finite(raw$ivig_time_h) & raw$ivig_time_h > 0))
  keep <- which(valid)
  if (!length(keep)) stop('No eligible records.')
  d <- raw[keep, setdiff(names(raw), c(tcols, vcols)), drop = FALSE]
  stopifnot('followup_days' %in% names(d),
            length(d$followup_days) == nrow(d),
            all(is.finite(d$followup_days) & d$followup_days > 0 & d$followup_days <= 30))
  
  miss <- vapply(d[COVARS], function(x) sum(is.na(x)), integer(1))
  print(data.frame(variable = COVARS, missing = miss, percent = round(100 * miss / nrow(d), 2)), row.names = FALSE)
  if (any(miss == nrow(d))) {
    stop('Entirely missing covariate(s): ', paste(names(miss)[miss == nrow(d)], collapse=', '))
  }
  psvars <- COVARS[vapply(d[COVARS], function(x) length(unique(x[!is.na(x)])) > 1, logical(1))]
  constant <- setdiff(COVARS, psvars)
  if (length(constant)) {
    message('Constant covariates not used for PS: ', paste(constant, collapse=', '))
    for (v in constant) d[[v]][is.na(d[[v]])] <- unique(d[[v]][!is.na(d[[v]])])[1]
  }
  if (!length(psvars)) stop('No variable covariates.')
  
  impdata <- as.data.frame(d[, c('ivig_flag', psvars), drop = FALSE])
  if (anyNA(impdata)) {
    method <- rep('', ncol(impdata)); names(method) <- names(impdata)
    method[psvars[vapply(impdata[psvars], anyNA, logical(1))]] <- 'pmm'
    pred <- mice::make.predictorMatrix(impdata)
    pred['ivig_flag', ] <- 0
    set.seed(SEED)
    imp <- mice::mice(impdata, m = 1, maxit = 20, method = method,
                      predictorMatrix = pred, seed = SEED, printFlag = FALSE)
    completed <- mice::complete(imp, 1)
    if (anyNA(completed)) stop('PMM left missing covariates; inspect the imputation log.')
    d[, psvars] <- completed[, psvars, drop = FALSE]
  }
  
  set.seed(SEED)
  d <- as.data.frame(d)
  psfit <- MatchIt::matchit(reformulate(psvars, response = 'ivig_flag'),
                            data = d, method = 'optimal', distance = 'glm',
                            link = 'logit', estimand = 'ATT', ratio = RATIO)
  m <- MatchIt::match.data(psfit)
  if (!nrow(m)) stop('No matched patients.')
  m$match_weight <- as.numeric(m$weights)
  m$match_id <- as.character(m$subclass)
  if (anyNA(m$match_id) || any(!is.finite(m$match_weight)) || any(m$match_weight <= 0)) {
    stop('Invalid matching output.')
  }
  sets <- table(m$match_id, factor(m$ivig_flag, levels = c(0,1)))
  if (any(sets[,2] != 1) || any(sets[,1] < 1)) {
    stop('Precise-time assignment requires one treated patient per matched set.')
  }
  
  bs <- summary(psfit, standardize = TRUE)
  balance <- data.frame(variable = COVARS, before = NA_real_, after = NA_real_)
  for (i in seq_len(nrow(balance))) {
    v <- balance$variable[i]
    if (v %in% rownames(bs$sum.all)) balance$before[i] <- abs(bs$sum.all[v, 'Std. Mean Diff.'])
    if (v %in% rownames(bs$sum.matched)) balance$after[i] <- abs(bs$sum.matched[v, 'Std. Mean Diff.'])
    if (v %in% constant) balance$before[i] <- balance$after[i] <- 0
  }
  balance$label <- unname(LABELS[balance$variable])
  
  plot_balance <- bind_rows(
    transmute(balance, label, stage = 'Before PSM', smd = before),
    transmute(balance, label, stage = 'After PSM',  smd = after)
  )
  plot_balance$label <- factor(plot_balance$label, levels = rev(unname(LABELS)))
  plot_balance$stage <- factor(plot_balance$stage, levels = c('Before PSM', 'After PSM'))
  
  max_smd <- max(c(0.10, plot_balance$smd[is.finite(plot_balance$smd)]))
  regular_ticks <- pretty(c(0, max_smd), n = 4)
  xmax_s8 <- max(max_smd, regular_ticks)
  regular_ticks <- regular_ticks[regular_ticks > 0.10 + 0.06 * xmax_s8 &
                                   regular_ticks <= xmax_s8]
  xbreaks_s8 <- sort(unique(c(0, 0.10, regular_ticks)))
  smd_labels <- function(x) {
    labs <- sprintf('%.2f', x)
    parse(text = ifelse(abs(x - 0.10) < 1e-8,
                        paste0("bold('" , labs, "')"),
                        paste0("'", labs, "'")))
  }
  
  p8 <- ggplot(plot_balance, aes(x = smd, y = label, colour = stage, group = stage)) +
    geom_vline(xintercept = 0.10, linetype = 'dashed', linewidth = 0.72,
               colour = COL_VLINE) +
    geom_path(linewidth = 0.82, na.rm = TRUE) +
    geom_point(size = 2.7, na.rm = TRUE) +
    scale_colour_manual(values = c('Before PSM' = COL_BEFORE, 'After PSM' = COL_AFTER), name = NULL) +
    scale_x_continuous(limits = c(0, xmax_s8), breaks = xbreaks_s8,
                       labels = smd_labels,
                       expand = expansion(mult = c(0.01, 0.045))) +
    labs(x = 'Absolute standardized mean difference', y = NULL) +
    theme_classic(base_family = FONT, base_size = 14) +
    theme(
      axis.text.y = element_text(colour = COL_TEXT, size = 12.8),
      axis.text.x = element_text(colour = COL_TEXT, size = 12.0, margin = margin(t = 5)),
      axis.ticks.length = grid::unit(3.5, 'pt'),
      axis.title.x = element_text(size = 13.5, margin = margin(t = 9)),
      legend.position = 'right',
      legend.text = element_text(size = 12.2),
      legend.margin = margin(0, 0, 0, 0),
      plot.margin = margin(10, 14, 10, 12)
    )
  
  index <- setNames(m$ivig_time_h[m$ivig_flag == 1], m$match_id[m$ivig_flag == 1])
  m$index_h <- unname(index[m$match_id])
  if (any(!is.finite(m$index_h))) stop('Missing matched IVIG reference time.')
  row_id <- match(m$stay_id, raw$stay_id)
  if (anyNA(row_id)) stop('Matched ID not found in temperature data.')
  
  precise_cutoff <- pmin(m$index_h - 1, 24 * m$followup_days)
  stopifnot(length(precise_cutoff) == nrow(m), all(is.finite(precise_cutoff)))
  mt <- tt[row_id, , drop = FALSE]
  mv <- te[row_id, , drop = FALSE]
  precise_valid <- valid72[row_id, , drop = FALSE] & sweep(mt, 1, precise_cutoff, FUN = '<=')
  m$classPrecise <- classify(mt, mv, precise_valid)
  
  cox_one <- function(s) {
    nc <- sum(s$ivig_flag == 0)
    ni <- sum(s$ivig_flag == 1)
    dc <- sum(s$event30[s$ivig_flag == 0])
    di <- sum(s$event30[s$ivig_flag == 1])
    out <- data.frame(n_control = nc, n_ivig = ni, deaths_control = dc, deaths_ivig = di,
                      HR = NA_real_, low = NA_real_, high = NA_real_, p = NA_real_)
    if (min(nc, ni) < 2 || min(dc, di) < 1) return(out)
    failed <- FALSE
    fit <- tryCatch(withCallingHandlers(
      survival::coxph(Surv(followup_days, event30) ~ ivig_flag,
                      data = s, weights = match_weight,
                      cluster = match_id, robust = TRUE, ties = 'efron',
                      control = coxph.control(iter.max = 50)),
      warning = function(w) {
        if (grepl('infinite|converg|ran out', conditionMessage(w), ignore.case = TRUE)) failed <<- TRUE
        invokeRestart('muffleWarning')
      }),
      error = function(e) NULL)
    if (is.null(fit) || failed || !'ivig_flag' %in% names(coef(fit))) return(out)
    b <- unname(coef(fit)['ivig_flag'])
    se <- sqrt(vcov(fit)['ivig_flag', 'ivig_flag'])
    if (!is.finite(b) || !is.finite(se) || se <= 0) return(out)
    v <- exp(c(b, b - 1.96 * se, b + 1.96 * se))
    if (!all(is.finite(v)) || any(v <= 0)) return(out)
    out$HR <- v[1]; out$low <- v[2]; out$high <- v[3]; out$p <- 2 * pnorm(-abs(b / se))
    out
  }
  
  subgroup_smd <- function(s) {
    a <- s$ivig_flag == 1
    b <- s$ivig_flag == 0
    if (!any(a) || !any(b)) return(rep(NA_real_, length(COVARS)))
    vapply(COVARS, function(v) {
      x <- s[[v]]
      diff <- weighted.mean(x[a], s$match_weight[a]) - weighted.mean(x[b], s$match_weight[b])
      den <- if (v %in% BIN) {
        p <- mean(d[[v]][d$ivig_flag == 1])
        sqrt(p * (1 - p))
      } else {
        sd(d[[v]][d$ivig_flag == 1])
      }
      if (!is.finite(den) || den <= 0) {
        if (abs(diff) < 1e-12) return(0) else return(Inf)
      }
      abs(diff) / den
    }, numeric(1))
  }
  
  get_subgroup <- function(mask, label, model) {
    s <- m[which(mask), , drop = FALSE]
    smd <- subgroup_smd(s)
    mx <- if (all(is.na(smd))) NA_real_ else max(smd, na.rm = TRUE)
    data.frame(model = model, subgroup = label, cox_one(s), max_subgroup_smd = mx)
  }
  
  total <- cox_one(m)
  if (!is.finite(total$HR)) stop('Overall Cox HR not estimable; inspect the mortality distribution and Cox warnings.')
  
  run_model <- function(var, model, paths = FALSE) {
    out <- list(data.frame(model = model, subgroup = 'Total', total, max_subgroup_smd = NA_real_))
    for (g in GROUPS) out[[length(out) + 1L]] <- get_subgroup(m[[var]] == g, g, model)
    if (paths) {
      for (g in c('HT\u2192HT', 'HT\u2192NT', 'NT\u2192HT')) {
        out[[length(out) + 1L]] <- get_subgroup(m$path == g, g, model)
      }
    }
    bind_rows(out)
  }
  
  results <- bind_rows(
    run_model('class72', '72h', TRUE),
    run_model('class24', '24h'),
    run_model('classPrecise', 'Precise-time')
  )
  results$hr_text <- mapply(fmt_hr, results$HR, results$low, results$high, USE.NAMES = FALSE)
  results$p_text  <- vapply(results$p, fmt_p, character(1))
  
  interaction_p <- function(var) {
    s <- m[!is.na(m[[var]]), , drop = FALSE]
    s$group <- droplevels(factor(s[[var]]))
    tb <- table(s$group, s$ivig_flag)
    if (nrow(tb) < 2 || ncol(tb) < 2 || any(tb == 0)) return(NA_real_)
    fit <- tryCatch(
      survival::coxph(Surv(followup_days, event30) ~ ivig_flag * group,
                      data = s, weights = match_weight,
                      cluster = match_id, robust = TRUE, ties = 'efron'),
      error = function(e) NULL)
    if (is.null(fit)) return(NA_real_)
    b <- coef(fit)
    j <- grep('ivig_flag:group|group.*:ivig_flag', names(b))
    if (!length(j) || any(!is.finite(b[j]))) return(NA_real_)
    vv <- vcov(fit)[j, j, drop = FALSE]
    if (any(!is.finite(vv)) || qr(vv)$rank < length(j)) return(NA_real_)
    pchisq(as.numeric(t(b[j]) %*% solve(vv, b[j])), df = length(j), lower.tail = FALSE)
  }
  
  p_int_72   <- interaction_p('class72')
  p_int_24   <- interaction_p('class24')
  p_int_prec <- interaction_p('classPrecise')
  p_int_path <- interaction_p('path')
  
  valid_hr <- with(results, is.finite(HR) & is.finite(low) & is.finite(high) & low > 0 & high > 0 & HR > 0)
  xx <- c(1, results$low[valid_hr], results$high[valid_hr], results$HR[valid_hr])
  rad <- max(2, ceiling(max(abs(log2(xx)))))
  log_lim <- rad + 0.08
  
  X_GROUP <- 0
  X_FOREST_L <- 26
  X_FOREST_R <- 52
  X_HR <- 55
  X_P <- 77
  X_INT_BRACKET <- 84.5
  X_INT <- 92.4
  fx <- function(x) X_FOREST_L + (X_FOREST_R - X_FOREST_L) *
    (log2(x) + log_lim) / (2 * log_lim)
  tick_power <- min(6, max(1, rad - 1))
  tick <- 2 ^ c(-tick_power, 0, tick_power)
  tick_lab <- sprintf('%.2f', tick)
  
  make_forest <- function(model, tag, title, p1 = NA_real_, p2 = NA_real_) {
    a <- results[results$model == model, , drop = FALSE]
    n <- nrow(a)
    a$y <- rev(seq_len(n))
    a$valid <- with(a, is.finite(HR) & is.finite(low) & is.finite(high) &
                      low > 0 & high > 0 & HR > 0)
    a$label <- sprintf('%s (%s:%s)', a$subgroup, formatC(a$n_control, format = 'd', big.mark = ','), formatC(a$n_ivig, format = 'd', big.mark = ','))
    v <- a[a$valid, , drop = FALSE]
    
    block_y <- a$y[a$subgroup %in% GROUPS]
    blocks <- data.frame(ymin = min(block_y) - 0.12,
                         ymax = max(block_y) + 0.12,
                         yc = mean(range(block_y)),
                         label = fmt_p(p1))
    if (model == '72h') {
      path_y <- a$y[a$subgroup %in% c('HT\u2192HT', 'HT\u2192NT', 'NT\u2192HT')]
      blocks <- rbind(blocks, data.frame(ymin = min(path_y) - 0.12,
                                         ymax = max(path_y) + 0.12,
                                         yc = mean(range(path_y)),
                                         label = fmt_p(p2)))
    }
    
    y_top <- n + 1.40
    y_head <- n + 0.50
    y_header <- (y_top + y_head) / 2
    y_bottom <- 0.50
    y_title <- n + 1.93
    txt <- 4.05
    head <- 4.00
    tick_size <- 3.55
    
    p <- ggplot(a) +
      annotate('segment', x = 0, xend = 100, y = y_top, yend = y_top,
               linewidth = 0.65, colour = COL_RULE) +
      annotate('segment', x = 0, xend = 100, y = y_head, yend = y_head,
               linewidth = 0.42, colour = COL_LIGHT) +
      annotate('segment', x = 0, xend = 100, y = y_bottom, yend = y_bottom,
               linewidth = 0.65, colour = COL_RULE) +
      annotate('segment', x = fx(1), xend = fx(1), y = y_bottom, yend = y_head,
               linewidth = 0.50, colour = COL_REF) +
      annotate('text', x = X_GROUP, y = y_header, label = 'Subphenotype (control:IVIG)',
               hjust = 0, fontface = 'bold', size = head, family = FONT, colour = COL_TEXT) +
      annotate('text', x = X_HR, y = y_header, label = 'HR (95% CI)',
               hjust = 0, fontface = 'bold', size = head, family = FONT, colour = COL_TEXT) +
      annotate('text', x = X_P, y = y_header, label = 'bolditalic(p)~bold(value)',
               parse = TRUE, size = head, family = FONT, colour = COL_TEXT) +
      annotate('text', x = X_INT, y = y_header,
               label = 'bolditalic(p)~bold("for interaction")',
               parse = TRUE, size = head, family = FONT, colour = COL_TEXT) +
      geom_text(aes(x = X_GROUP, y = y, label = label), hjust = 0,
                size = txt, family = FONT, colour = COL_TEXT) +
      geom_text(aes(x = X_HR, y = y, label = hr_text), hjust = 0,
                size = txt, family = FONT, colour = COL_TEXT) +
      geom_text(aes(x = X_P, y = y, label = p_text),
                size = txt, family = FONT, colour = COL_TEXT) +
      geom_segment(data = v, aes(x = fx(low), xend = fx(high), y = y, yend = y),
                   linewidth = 0.76, colour = COL_CI) +
      geom_point(data = v, aes(x = fx(HR), y = y), shape = 21,
                 size = 2.90, stroke = 0.80, colour = COL_POINT, fill = 'white') +
      geom_segment(data = blocks, inherit.aes = FALSE,
                   aes(x = X_INT_BRACKET, xend = X_INT_BRACKET, y = ymin, yend = ymax),
                   linewidth = 0.43, colour = COL_LIGHT) +
      geom_segment(data = blocks, inherit.aes = FALSE,
                   aes(x = X_INT_BRACKET, xend = X_INT_BRACKET + 0.9, y = ymin, yend = ymin),
                   linewidth = 0.43, colour = COL_LIGHT) +
      geom_segment(data = blocks, inherit.aes = FALSE,
                   aes(x = X_INT_BRACKET, xend = X_INT_BRACKET + 0.9, y = ymax, yend = ymax),
                   linewidth = 0.43, colour = COL_LIGHT) +
      geom_text(data = blocks, inherit.aes = FALSE, aes(x = X_INT, y = yc, label = label),
                size = txt, family = FONT, colour = COL_TEXT) +
      annotate('segment', x = fx(tick), xend = fx(tick),
               y = y_bottom, yend = y_bottom - 0.14,
               linewidth = 0.42, colour = COL_LIGHT) +
      annotate('text', x = fx(tick), y = y_bottom - 0.39, label = tick_lab,
               size = tick_size, family = FONT, colour = COL_TEXT) +
      annotate('text', x = (X_FOREST_L + X_FOREST_R) / 2, y = y_bottom - 0.78,
               label = 'Hazard ratio', size = txt, family = FONT, colour = COL_TEXT) +
      annotate('text', x = 0, y = y_title, label = tag, hjust = 0,
               fontface = 'bold', size = 5.25, family = FONT, colour = COL_TEXT) +
      annotate('text', x = 50, y = y_title, label = title,
               fontface = 'bold', size = 4.50, family = FONT, colour = COL_TEXT)
    
    if (model == '72h') {
      sep <- mean(c(min(block_y), max(path_y)))
      p <- p + annotate('segment', x = 0, xend = 100, y = sep, yend = sep,
                        colour = '#DADADA', linewidth = 0.35)
    }
    p + coord_cartesian(xlim = c(0, 100), ylim = c(-0.49, n + 2.24),
                        expand = FALSE, clip = 'off') +
      theme_void(base_family = FONT) +
      theme(plot.margin = margin(3, 12, 3, 12),
            plot.background = element_rect(fill = 'white', colour = NA))
  }
  
  pA <- make_forest('72h', 'A', '72-h classification PSM', p1 = p_int_72, p2 = p_int_path)
  pB <- make_forest('24h', 'B', '24-h classification PSM', p1 = p_int_24)
  pC <- make_forest('Precise-time', 'C', 'Precise-time classification PSM', p1 = p_int_prec)
  p9 <- patchwork::wrap_plots(pA, pB, pC, ncol = 1, heights = c(9.73, 7.73, 7.73))
  
  if (!capabilities('cairo')) stop('Cairo PDF support is required for Unicode arrows and journal-quality text.')
  
  ggsave(OUT_S8, p8, device = grDevices::cairo_pdf, width = 10.0, height = 8.0, units = 'in', family = FONT, bg = 'white')
  ggsave(OUT_S9, p9, device = grDevices::cairo_pdf, width = 10.2, height = 10.8, units = 'in', family = FONT, bg = 'white')
  
  if (EXPORT_TABLES) {
    readr::write_csv(balance, 'Table S8. Covariate balance before and after propensity score matching for intravenous immunoglobulin therapy in the primary cohort.csv', na = '')
    readr::write_csv(results, 'Table S9. Associations of intravenous immunoglobulin therapy with 30-day all-cause mortality across temperature-trajectory sepsis subphenotypes in the primary cohort.csv', na = '')
  }
  
  cat('\nSaved PDF files:\n', OUT_S8, '\n', OUT_S9, '\n', sep = '')
})


cat("\n========== FINAL MODULE SUMMARY ==========\n")
status_summary <- data.frame(
  Module = names(MODULE_STATUS),
  Status = unname(MODULE_STATUS),
  check.names = FALSE,
  stringsAsFactors = FALSE
)
print(status_summary, row.names = FALSE)
cat("\nCompleted modules: ", sum(MODULE_STATUS == "Completed"), "/", length(MODULE_STATUS), "\n", sep = "")
if (any(grepl("^FAILED:", MODULE_STATUS))) {
  warning("One or more modules failed. Review the error messages above and rerun the affected module after correction.")
} else {
  cat("All analysis modules completed.\n")
}
