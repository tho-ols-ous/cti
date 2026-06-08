Code for CTI project
================
Thomas Olsen
2026-06-08

- [Libraries and packages](#libraries-and-packages)
- [Figure 1 - Flowchart](#figure-1---flowchart)
  - [Exclusion based on duration or incomplete
    data](#exclusion-based-on-duration-or-incomplete-data)
  - [Cleaning steps](#cleaning-steps)
  - [Build data-driven flowchart](#build-data-driven-flowchart)
- [Table 1 - Baseline Table](#table-1---baseline-table)
  - [Translate variables and clean up for baseline
    presentation](#translate-variables-and-clean-up-for-baseline-presentation)
  - [Make the table](#make-the-table)
- [Significance tests to be added
  later](#significance-tests-to-be-added-later)
- [Figure 2 - CTI and ethanol
  concentration](#figure-2---cti-and-ethanol-concentration)
- [Table 2](#table-2)
- [Main analysis section](#main-analysis-section)
  - [Check different models
    w/assumptions](#check-different-models-wassumptions)
  - [Table 2](#table-2-1)
  - [Figure 3 - Forest plot](#figure-3---forest-plot)
  - [Overall analyses](#overall-analyses)
  - [Figure 4 - Contribution of
    covariates](#figure-4---contribution-of-covariates)
  - [Supplemental table](#supplemental-table)
  - [Supplemental figure](#supplemental-figure)
  - [Supplemental table](#supplemental-table-1)
- [Analyses added to text only](#analyses-added-to-text-only)
  - [Time from apprehension to blood
    sampling](#time-from-apprehension-to-blood-sampling)
  - [Time from blood sampling to CTI](#time-from-blood-sampling-to-cti)
  - [Alcohol consentration by
    impairment](#alcohol-consentration-by-impairment)
- [Extra: All initial data cleaning](#extra-all-initial-data-cleaning)
  - [Exclusion based on duration or incomplete
    data](#exclusion-based-on-duration-or-incomplete-data-1)
  - [Cleaning steps](#cleaning-steps-1)
  - [Inclusion criteria and cleaning of time
    variables](#inclusion-criteria-and-cleaning-of-time-variables)

# Libraries and packages

``` r
library(tidyverse)
library(haven)
library(flowchart)
library(naniar)
library(lubridate)
library(hms)
library(viridis)
library(tidyr)
library(broom)
knitr::opts_chunk$set(eval = FALSE)
# Use raw dataset for flowchart
df_flowchart <- read_spss("...Ulykke.etanol.sav")

# Use clean dataset for everything else
df<-fread("...cti-data-clean-260925.csv")
```

# Figure 1 - Flowchart

## Exclusion based on duration or incomplete data

``` r
df_flowchart<-df_flowchart %>%  
  
  # Filter on timerule
  filter(Timerule == 1)
```

## Cleaning steps

``` r
# Delete redundant variables
df_new<-df_flowchart %>% 
 select(-Føring_av_båt, -Voldsbruk, -Overgrep, -Brudd_narkotaklovgivningen, -Matrix, -Rusmidlerkontrol, Annen_ulykke, Annet, -Material, -SvarSts) %>% 
  
# Replace NULL with NA
  
  replace_with_na_all(condition = ~.x %in% common_na_strings)
```

## Build data-driven flowchart

``` r
# --- Time cleaner ---
clean_time_str <- function(x) {
  x <- as.character(x)
  x <- stringr::str_trim(x)
  x <- stringr::str_remove_all(x, "\\s+")
  x <- dplyr::na_if(x, "")
  x <- ifelse(!is.na(x) & x == ":", NA, x)

  digits_only <- stringr::str_replace_all(x, "\\D", "")
  cond <- !is.na(digits_only) & nchar(digits_only) >= 4
  x[cond] <- stringr::str_sub(digits_only[cond], -4, -1)

  x <- stringr::str_replace(x, "^(\\d{2})(\\d{2})$", "\\1:\\2")
  x <- stringr::str_replace(x, "^(\\d)(\\d{2})$",  "0\\1:\\2")
  x <- stringr::str_replace(x, "^(\\d{1,2}):$",    "\\1:00")
  x <- stringr::str_replace(x, "^(\\d{1,2}):(\\d)$", function(m) paste0(m, "0"))

  x <- ifelse(!is.na(x) & x == "24:00", "00:00", x)
  x
}

valid_time_re <- "^(?:[01]?\\d|2[0-3]):[0-5]\\d$"

df_aug <- df_new %>%
  filter(!is.na(Konklusjon)) %>%
  mutate(
    Hendelsesklokke_clean = clean_time_str(Hendelsesklokke),
    Prøvenklokke_clean    = clean_time_str(Prøvenklokke),

    valid_hendelse = !is.na(Hendelsesklokke_clean) & str_detect(Hendelsesklokke_clean, valid_time_re),
    valid_proeve   = !is.na(Prøvenklokke_clean)    & str_detect(Prøvenklokke_clean,    valid_time_re),

    hendelse_sec = if_else(valid_hendelse,
      lubridate::period_to_seconds(lubridate::hm(Hendelsesklokke_clean)),
      NA_real_),
    proeve_sec   = if_else(valid_proeve,
      lubridate::period_to_seconds(lubridate::hm(Prøvenklokke_clean)),
      NA_real_),

    Hendelsesklokke_hms = hms::as_hms(hendelse_sec),
    Prøvenklokke_hms    = hms::as_hms(proeve_sec),

    diff_min_raw      = as.numeric(Prøvenklokke_hms - Hendelsesklokke_hms, units = "mins"),
    diff_min_rollover = if_else(!is.na(diff_min_raw) & diff_min_raw < 0, diff_min_raw + 24 * 60, diff_min_raw)
  ) %>%
  select(-hendelse_sec, -proeve_sec)

# --- Parameters / helpers (unchanged except wrap width/show_zero) ---
allowed_concl <- c("Ikke påvirket","Lett påvirket","Moderat påvirket","Tydelig påvirket")
fmt <- function(x) format(x, big.mark = ",", trim = TRUE)
wrap_width <- 65
show_zero  <- FALSE

# --- Split point: AFTER Drivers ---
drivers     <- df_aug %>% filter(`Føring_av_motorvogn` == "Y")
n_nonacc_pre <- drivers %>% filter(Trafikkulykke == "N") %>% nrow()
n_acc_pre    <- drivers %>% filter(Trafikkulykke == "Y") %>% nrow()

# --- Branch-wise post-split QC & counts ---
branch_counts <- function(data_branch, branch_label) {
  start_n <- nrow(data_branch)
  step0   <- data_branch

  # 0) Exclude unknown or missing sex
  ex_missing_sex <- step0 %>% filter(is.na(kjønn) | kjønn == "Ukjent") %>% nrow()
  step0 <- step0 %>% filter(!is.na(kjønn) & kjønn != "Ukjent")

  # 1) Invalid / other conclusion
  invalid_concl_df <- step0 %>%
    filter(is.na(Konklusjon) | !(Konklusjon %in% allowed_concl))
  ex_invalid_concl <- nrow(invalid_concl_df)

  concl_dist <- invalid_concl_df %>%
    mutate(
      concl_collapsed = case_when(
        Konklusjon %in% c("Umulig å bedømme", "Ikke mulig å bedømme") ~ "CTI: Impossible to determine",
        TRUE ~ as.character(Konklusjon)
      )
    ) %>%
    count(concl_collapsed, sort = TRUE, name = "n") %>%
    mutate(
      prop = if (sum(n) > 0) n / sum(n) else 0,
      line_txt = paste0(" • ", concl_collapsed, ": ", fmt(n))
    )

  step1 <- step0 %>% filter(!is.na(Konklusjon) & Konklusjon %in% allowed_concl)

  ex_invalid_time <- step1 %>%
    filter(!is.na(Hendelsesklokke), !is.na(Prøvenklokke), !(valid_hendelse & valid_proeve)) %>%
    nrow()
  step2 <- step1 %>%
    filter(!( !is.na(Hendelsesklokke) & !is.na(Prøvenklokke) & !(valid_hendelse & valid_proeve) ))

  ex_miss_app <- step2 %>% filter(is.na(Hendelsesklokke)) %>% nrow()
  step3 <- step2 %>% filter(!is.na(Hendelsesklokke))

  ex_miss_samp <- step3 %>% filter(is.na(Prøvenklokke)) %>% nrow()
  step4 <- step3 %>% filter(!is.na(Prøvenklokke))

  ex_delay <- step4 %>% filter(!dplyr::between(diff_min_rollover, 15, 180)) %>% nrow()
  step5    <- step4 %>% filter(dplyr::between(diff_min_rollover, 15, 180))

  dedup <- step5 %>%
    group_by(LPNR) %>%
    slice_min(order_by = Prøvenklokke_hms, n = 1, with_ties = FALSE) %>%
    ungroup()
  ex_dups <- nrow(step5) - nrow(dedup)

  ex_missing_age <- dedup %>% filter(is.na(Alder)) %>% nrow()
  step6 <- dedup  %>% filter(!is.na(Alder))

  ex_invalid_age <- step6 %>% filter(Alder <= 0) %>% nrow()
  final_df <- step6 %>% filter(Alder > 0)

  final_n <- nrow(final_df)

  # Build exclusion text — keep only bulleted CTI/other invalid-conclusion lines
  invalid_lines_wrapped <- if (ex_invalid_concl > 0) {
    stringr::str_wrap(concl_dist$line_txt, width = wrap_width)
  } else character()

  other_tbl <- tibble::tibble(
    reason = c(
      "Missing or unknown sex",
      "Invalid time variables",
      "Missing apprehension time",
      "Missing sampling time",
      "Sampling delay outside 15–180 min",
      "Secondary samples",
      "Missing age",
      "Invalid age (≤ 0)"
    ),
    n = c(
      ex_missing_sex,
      ex_invalid_time,
      ex_miss_app,
      ex_miss_samp,
      ex_delay,
      ex_dups,
      ex_missing_age,
      ex_invalid_age
    )
  ) %>%
  mutate(line_txt = paste0("• ", reason, ": ", fmt(n)))

  if (!show_zero) {
    other_tbl <- other_tbl %>% filter(n > 0)
  }

  other_lines_wrapped <- stringr::str_wrap(other_tbl$line_txt, width = wrap_width)

  list(
    final_n = final_n,
    excl_txt = paste0(
      "Excluded (", branch_label, ")\nTotal: ", fmt(start_n - final_n), "\n",
      paste(c(invalid_lines_wrapped, other_lines_wrapped), collapse = "\n")
    )
  )
}

# Compute branch counts after the Driver split
counts_nonacc <- branch_counts(drivers %>% filter(Trafikkulykke == "N"), "Non-accidents")
counts_acc    <- branch_counts(drivers %>% filter(Trafikkulykke == "Y"), "Accidents")

# --- Flowchart ---
fc <- df_aug %>%
  as_fc(label = "All records", text_fs = 10, text_pattern = "{label}\n {N}") %>%
  fc_filter(
    `Føring_av_motorvogn` == "Y",
    label = "Drivers only",
    show_exc = TRUE, direction_exc = "right",
    label_exc = "Passengers",
    text_pattern = "{label}\n {n}", text_pattern_exc = "{label}\n {n}",
    just = "center", text_fs = 10, text_padding = 0.8
  ) %>%
  # Split AFTER Drivers — Accidents (LEFT) vs Non-accidents (RIGHT)
  fc_split(
    N = c(n_acc_pre, n_nonacc_pre),
    label = c("Accidents", "Non-accidents"),
    text_pattern = " {label}\n {n}",
    just = "center", text_fs = 10, text_padding = 0.8
  ) %>%
  # FINAL — Accidents (LEFT)
  fc_filter(
    N = counts_acc$final_n,
    label = "Final sample\nAccidents",
    show_exc = TRUE, direction_exc = "left",
    label_exc = "Excluded (post-split)\nAccidents",
    text_pattern = "{label}\n {n}",
    text_pattern_exc = "{label}\n {n}",
    just = "center", text_fs = 10, text_padding = 0.8,
    sel_group = "group 1",
    width_exc = 0.2
  ) %>%
  # FINAL — Non-accidents (RIGHT)
  fc_filter(
    N = counts_nonacc$final_n,
    label = "Final sample\nNon-accidents",
    show_exc = TRUE, direction_exc = "right",
    label_exc = "Excluded (post-split)\nNon-accidents",
    text_pattern = "{label}\n {n}",
    text_pattern_exc = "{label}\n {n}",
    just = "center", text_fs = 10, text_padding = 0.8,
    sel_group = "group 2",
    width_exc = 0.2
  ) %>%
  # Overwrite side-box text with detailed reason lists
  fc_modify(~ .x %>%
    dplyr::mutate(
      text = dplyr::case_when(
        label == "Excluded (post-split)\nNon-accidents" ~ counts_nonacc$excl_txt,
        label == "Excluded (post-split)\nAccidents"     ~ counts_acc$excl_txt,
        TRUE ~ text
      )
    )
  )

# Pull entire branches toward centre
shrink_factor <- 0.4
fc <- fc %>%
  fc_modify(~ .x %>%
    dplyr::mutate(
      group = dplyr::recode(
        group,
        "group 1" = "Accidents",
        "group 2" = "Non-accidents",
        .default = group
      )
    )
  ) %>%
  fc_modify(~ .x %>%
    dplyr::mutate(
      x = dplyr::case_when(
        group %in% c("Non-accidents", "Accidents") ~ 0.5 + (x - 0.5) * shrink_factor,
        TRUE ~ x
      )
    )
  )

# Move exclusion boxes further outward horizontally
exc_shift <- 0.1
fc <- fc %>%
  fc_modify(~ .x %>%
    dplyr::mutate(
      x = dplyr::case_when(
        grepl("Excluded", label) & group == "Accidents"     ~ x - exc_shift, # left branch
        grepl("Excluded", label) & group == "Non-accidents" ~ x + exc_shift, # right branch
        TRUE ~ x
      )
    )
  )

# Draw & export 
p <- fc %>% fc_draw(
  title = "",
  big.mark = ",",
  box_corners = "round",
  arrow_lwd = 1.1,
  canvas_bg = "white"
)
p

 p %>% fc_export("....figure-1-flowchart.png",
                 width = 3600, height = 1800, res = 300)
```

# Table 1 - Baseline Table

## Translate variables and clean up for baseline presentation

``` r
df_clean<-df %>% 
  select(id = LPNR, sex_males = kjønn, "Age, y" = Alder, "Ethanol concentration, g/kg" = SnittUtenSF, CTI_conclusion = "Konklusjon", Accident = Trafikkulykke) %>% 
  
  #Fix factor levels for CTI conclusion
  
  mutate(CTI_conclusion = as.factor(CTI_conclusion),
         "CTI conclusion, n (%)" = fct_recode(CTI_conclusion,
                                       "Not impaired" = "Ikke påvirket",
                                       "Mildly impaired" = "Lett påvirket",
                                       "Moderately impaired" = "Moderat påvirket",
                                       "Considerably impaired" = "Tydelig påvirket"),
         "Sex, % males" = as.factor(sex_males),
         "Accident" = as.factor(Accident),
         "Impaired, n (%)" = case_when(CTI_conclusion != "Ikke påvirket"~"Impaired",
                                       TRUE ~ "Not impaired")) %>% 
  
  select(-CTI_conclusion, -sex_males)
```

## Make the table

``` r
# Group sizes
total_n <- nrow(df_clean)
nonacc_n <- nrow(filter(df_clean, Accident == "N"))
acc_n <- nrow(filter(df_clean, Accident == "Y"))

# Initialize baseline table with evaluated column names
baseline_table <- tibble(
  Variable = character(),
  !!glue("Total sample (n = {total_n})") := character(),
  !!glue("Non-accident (n = {nonacc_n})") := character(),
  !!glue("Accident (n = {acc_n})") := character()
)

# Helper for continuous variables
summarize_cont <- function(data, var) {
  data %>%
    summarize(
      median = signif(median(.data[[var]], na.rm = TRUE), 3),
      q1 = signif(quantile(.data[[var]], 0.25, na.rm = TRUE), 3),
      q3 = signif(quantile(.data[[var]], 0.75, na.rm = TRUE), 3)
    ) %>%
    mutate(summary = sprintf("%s (%s, %s)", median, q1, q3)) %>%
    pull(summary)
}

# Helper for categorical levels (no label in output)
summarize_cat_level <- function(data, var, level) {
  total <- nrow(data)
  count <- sum(data[[var]] == level, na.rm = TRUE)
  pct <- 100 * count / total
  sprintf("%d (%.3g%%)", count, pct)
}

# --- Continuous Variables ---

baseline_table <- baseline_table %>%
  add_row(
    Variable = "Age, y",
    !!glue("Total sample (n = {total_n})") := summarize_cont(df_clean, "Age, y"),
    !!glue("Non-accident (n = {nonacc_n})") := summarize_cont(filter(df_clean, Accident == "N"), "Age, y"),
    !!glue("Accident (n = {acc_n})") := summarize_cont(filter(df_clean, Accident == "Y"), "Age, y")
  ) %>%
  add_row(
    Variable = "Ethanol concentration, g/kg",
    !!glue("Total sample (n = {total_n})") := summarize_cont(df_clean, "Ethanol concentration, g/kg"),
    !!glue("Non-accident (n = {nonacc_n})") := summarize_cont(filter(df_clean, Accident == "N"), "Ethanol concentration, g/kg"),
    !!glue("Accident (n = {acc_n})") := summarize_cont(filter(df_clean, Accident == "Y"), "Ethanol concentration, g/kg")
  )

# --- CTI conclusion (categorical) ---

cti_levels <- df_clean %>%
  pull(`CTI conclusion, n (%)`) %>%
  factor() %>%
  levels()

impaired <- df_clean %>%
  pull(`Impaired, n (%)`) %>%
  factor() %>%
  levels()

for (lvl in cti_levels) {
  baseline_table <- baseline_table %>%
    add_row(
      Variable = paste0("CTI conclusion, n (%) - ", lvl),
      !!glue("Total sample (n = {total_n})") := summarize_cat_level(df_clean, "CTI conclusion, n (%)", lvl),
      !!glue("Non-accident (n = {nonacc_n})") := summarize_cat_level(filter(df_clean, Accident == "N"), "CTI conclusion, n (%)", lvl),
      !!glue("Accident (n = {acc_n})") := summarize_cat_level(filter(df_clean, Accident == "Y"), "CTI conclusion, n (%)", lvl)
    )
}

for (lvl in impaired) {
  baseline_table <- baseline_table %>%
    add_row(
      Variable = paste0("Impaired, n (%) - ", lvl),
      !!glue("Total sample (n = {total_n})") := summarize_cat_level(df_clean, "Impaired, n (%)", lvl),
      !!glue("Non-accident (n = {nonacc_n})") := summarize_cat_level(filter(df_clean, Accident == "N"), "Impaired, n (%)", lvl),
      !!glue("Accident (n = {acc_n})") := summarize_cat_level(filter(df_clean, Accident == "Y"), "Impaired, n (%)", lvl)
    )
}

# --- Sex (% male only) ---

summarize_pct_mann <- function(data) {
  total <- nrow(data)
  count <- sum(data$`Sex, % males` == "Mann", na.rm = TRUE)
  pct <- 100 * count / total
  sprintf("%d (%.1f%%)", count, pct)
}

baseline_table <- baseline_table %>%
  add_row(
    Variable = "Sex, % males",
    !!glue("Total sample (n = {total_n})") := summarize_pct_mann(df_clean),
    !!glue("Non-accident (n = {nonacc_n})") := summarize_pct_mann(filter(df_clean, Accident == "N")),
    !!glue("Accident (n = {acc_n})") := summarize_pct_mann(filter(df_clean, Accident == "Y"))
  )

# View the result
print(baseline_table, n = Inf)


#writexl::write_xlsx(baseline_table, "...baseline-table.xlsx")
```

# Significance tests to be added later

Non-parametric tests for continuous variables due to skewness.

``` r
# Prepare dataset
df_clean <- df_clean %>%
  mutate(
    Sex_binary = if_else(`Sex, % males` == "Mann", "Mann", "Other"),
    CTI_factor = factor(`CTI conclusion, n (%)`)
  )

# --- Continuous variables ---
continuous_vars <- c("Age, y", "Ethanol concentration, g/kg")

p_continuous <- map_dbl(continuous_vars, ~
  wilcox.test(df_clean[[.x]] ~ df_clean$Accident)$p.value
)

# --- Categorical variables (overall) ---
# CTI overall
cti_table <- table(df_clean$Accident, df_clean$CTI_factor)
p_cti_overall <- chisq.test(cti_table)$p.value

# Sex overall
sex_table <- table(df_clean$Accident, df_clean$Sex_binary)
p_sex_overall <- chisq.test(sex_table)$p.value

# --- CTI levels individually ---
cti_levels <- levels(df_clean$CTI_factor)

p_cti_levels <- map_dbl(cti_levels, function(lvl) {
  df_tmp <- df_clean %>%
    mutate(cti_binary = if_else(CTI_factor == lvl, "Yes", "No"))
  
  tbl <- table(df_tmp$Accident, df_tmp$cti_binary)
  
  test <- chisq.test(tbl)
  test$p.value
})

# --- Impairment ---
imp_table <- table(df_clean$Accident, df_clean$`Impaired, n (%)`)
p_imp_overall <- chisq.test(imp_table)$p.value


# --- Combine results ---
p_values <- tibble(
  Variable = c(continuous_vars,
               "CTI conclusion, n (%)",
               paste0("CTI conclusion, n (%) - ", cti_levels),
               "Sex, % males",
               "Impaired, n (%)"),
  `p-value` = c(p_continuous,
                p_cti_overall,
                p_cti_levels,
                p_sex_overall,
                p_imp_overall)
)

# View results
p_values %>% 
  mutate("p-value" = if_else(`p-value` < 0.001, "< 0.001", paste(round(`p-value`, 4))))
```

# Figure 2 - CTI and ethanol concentration

``` r
# Calculate p-values by CTI conculsion
p_data <- df %>%
  group_by(Konklusjon) %>%
  summarise(
    p = wilcox.test(SnittUtenSF ~ Trafikkulykke)$p.value,
    y_pos = max(SnittUtenSF, na.rm = TRUE)*0.9
  ) %>%
  mutate(stars = case_when(
    p < 0.001 ~ "***",
    p < 0.01 ~ "**",
    p < 0.05 ~ "*",
    TRUE ~ ""
  ))

# Base plot
plot <- df %>%
  ggplot(aes(Konklusjon, SnittUtenSF, fill = Trafikkulykke)) +
  geom_boxplot(
    width = 0.5,
    color = "black",
    size = 1,
    outlier.size = 4,
    outlier.shape = 21,
    outlier.alpha = 0.5,
    staplewidth = 0.25,
    alpha = 0.5,
    position = position_dodge2(width = dodge_w, preserve = "single"),
    outliers = FALSE
  ) +
  theme_classic() +
  scale_x_discrete(
    labels = c("Not\nimpaired", "Mildly\nimpaired", "Moderately\nimpaired", "Considerably\nimpaired"),
    name = ""
  ) +
  viridis::scale_fill_viridis(
    discrete = TRUE, option = "D", name = "",
    labels = c("Non-accident", "Accident")
  ) +
  scale_y_continuous(name = "Ethanol concentration (g/kg)") +
  theme(
    axis.text = element_text(size = 12, color = "black"),
    axis.title = element_text(size = 12, color = "black"),
    legend.position = "bottom",
    legend.justification = "center",
  legend.margin = margin(t = -10),  # trekker legenden nærmere x-aksen
  legend.box.margin = margin(t = -10),
  plot.margin = margin(t = 18, r = 5.5, b = 5.5, l = 5.5)

  )

# Add stars
for (i in seq_len(nrow(p_data))) {
  plot <- plot +
    annotate(
      "text",
      x = p_data$Konklusjon[i],
      y = p_data$y_pos[i],
      label = p_data$stars[i],
      size = 6
    )
}

# Show
print(plot)

#ggsave("...figure-2.png", width=6, height=4, dpi=600)
```

# Table 2

Estimates corresponding to Figure 2

``` r
# Summary table by conclusion and accident
summary_table <- df %>%
  group_by(Konklusjon, Trafikkulykke) %>%
  summarise(
    median = median(SnittUtenSF, na.rm = TRUE),
    q1 = quantile(SnittUtenSF, 0.25, na.rm = TRUE),
    q3 = quantile(SnittUtenSF, 0.75, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(IQR = q3 - q1,
         summary = sprintf("%.2f (%.2f–%.2f)", median, q1, q3)) %>%
  select(Konklusjon, Trafikkulykke, summary) %>%
  pivot_wider(names_from = Trafikkulykke, values_from = summary)

# P-values from Wilcoxon
p_values <- df %>%
  group_by(Konklusjon) %>%
  summarise(
    p = wilcox.test(SnittUtenSF ~ Trafikkulykke)$p.value,
    .groups = "drop"
  )

# Combine
final_table <- summary_table %>%
  left_join(p_values, by = "Konklusjon")

# Get n
df %>% 
  group_by(Konklusjon, Trafikkulykke) %>% 
  count()

# Make new impairment variable
df_imp <- df %>%
  mutate(Impairment = if_else(Konklusjon == "Ikke påvirket", "Not impaired", "Impaired"))

# Summary
imp_summary <- df_imp %>%
  group_by(Impairment, Trafikkulykke) %>%
  summarise(
    median = median(SnittUtenSF, na.rm = TRUE),
    q1 = quantile(SnittUtenSF, 0.25, na.rm = TRUE),
    q3 = quantile(SnittUtenSF, 0.75, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(IQR = q3 - q1,
         summary = sprintf("%.2f (%.2f–%.2f)", median, q1, q3)) %>%
  select(Impairment, Trafikkulykke, summary) %>%
  pivot_wider(names_from = Trafikkulykke, values_from = summary)

# P-values
imp_p <- df_imp %>%
  group_by(Impairment) %>%
  summarise(
    p = wilcox.test(SnittUtenSF ~ Trafikkulykke)$p.value,
    .groups = "drop"
  )

# Combine
imp_final <- imp_summary %>%
  left_join(imp_p, by = "Impairment")

final_table
imp_final
```

# Main analysis section

## Check different models w/assumptions

``` r
library(pROC)
library(robustbase)
library(rms)
# --------------------------------------------------
# 1. CLEAN OUTCOME VARIABLE
# --------------------------------------------------

# Convert outcome to factor with exactly 2 levels
df$Trafikkulykke_f <- factor(df$Trafikkulykke)

# Check levels
print(table(df$Trafikkulykke_f))

if (nlevels(df$Trafikkulykke_f) != 2) {
  stop("Outcome must have exactly 2 levels")
}

# Convert to numeric 0/1 (second level = event)
y <- as.numeric(df$Trafikkulykke_f) - 1

# Verify
print(table(y))   # MUST show both 0 and 1

# --------------------------------------------------
# 2. MODELS
# --------------------------------------------------

orig <- glm(Trafikkulykke_f ~ as.factor(Konklusjon) + kjønn + Alder + SnittUtenSF + night,
            family = binomial, data = df)

spline <- glm(Trafikkulykke_f ~ as.factor(Konklusjon) + kjønn +
                rms::rcs(Alder, 4) + rms::rcs(SnittUtenSF, 4) + night,
              family = binomial, data = df)

rob <- robustbase::glmrob(Trafikkulykke_f ~ as.factor(Konklusjon) + kjønn +
                            Alder + SnittUtenSF + night,
                          family = binomial, data = df)

# --------------------------------------------------
# 3. PREDICTED PROBABILITIES
# --------------------------------------------------

p_orig   <- predict(orig, type = "response")
p_spline <- predict(spline, type = "response")
p_robust <- predict(rob, type = "response")

# --------------------------------------------------
# 4. HANDLE NA
# --------------------------------------------------

valid_orig   <- complete.cases(y, p_orig)
valid_spline <- complete.cases(y, p_spline)
valid_robust <- complete.cases(y, p_robust)

# --------------------------------------------------
# 5. ROC + AUC
# --------------------------------------------------

roc_orig   <- roc(y[valid_orig],   p_orig[valid_orig], quiet = TRUE)
roc_spline <- roc(y[valid_spline], p_spline[valid_spline], quiet = TRUE)
roc_robust <- roc(y[valid_robust], p_robust[valid_robust], quiet = TRUE)

auc_orig   <- pROC::auc(roc_orig)
auc_spline <- pROC::auc(roc_spline)
auc_robust <- pROC::auc(roc_robust)

# --------------------------------------------------
# 6. PRINT RESULTS
# --------------------------------------------------

auc_results <- tibble(
  Model = c("Original GLM", "Spline GLM", "Robust GLM"),
  AUC   = c(auc_orig, auc_spline, auc_robust)
)

print(auc_results)


# 6. HOSMER–LEMESHOW TEST
# --------------------------------------------------

hl_orig <- hoslem.test(y[valid_orig], p_orig[valid_orig], g = 10)
hl_spline <- hoslem.test(y[valid_spline], p_spline[valid_spline], g = 10)
hl_robust <- hoslem.test(y[valid_robust], p_robust[valid_robust], g = 10)

# Print results
hl_orig
hl_spline
hl_robust

# Optional: collect into tibble
hl_results <- tibble(
  Model = c("Original GLM", "Spline GLM", "Robust GLM"),
  HL_statistic = c(hl_orig$statistic, hl_spline$statistic, hl_robust$statistic),
  p_value = c(hl_orig$p.value, hl_spline$p.value, hl_robust$p.value)
)

print(hl_results)

# --------------------------------------------------
# 7. CALIBRATION
# --------------------------------------------------
par(mfrow = c(1,3))

val.prob(p_orig[valid_orig], y[valid_orig])
title("Original GLM")

val.prob(p_spline[valid_spline], y[valid_spline])
title("Spline GLM")

val.prob(p_robust[valid_robust], y[valid_robust])
title("Robust GLM")
```

Spline model gives best parameters, but robust model easier to interpret
and offers improvement over the original model. Proceed with that.

## Table 2

``` r
# Function to tidy glmrob outputs
tidy_glmrob <- function(model) {
  coefs <- coef(model)
  ses <- summary(model)$coefficients[, "Std. Error"]
  ORs <- exp(coefs)
  lower <- exp(coefs - 1.96 * ses)
  upper <- exp(coefs + 1.96 * ses)
  pvals <- summary(model)$coefficients[, "Pr(>|z|)"]
  
  tibble(
    term = names(coefs),
    estimate = coefs,
    std.error = ses,
    p.value = pvals,
    OR = ORs,
    conf.low = lower,
    conf.high = upper
  )
}

# Main pipeline
estimates <- df %>% 
  nest(data = everything()) %>% 
  mutate(models = map(data, ~ {
    
    # Fit robust models
    fit_model1 <- glmrob(Trafikkulykke_num ~ as.factor(Konklusjon) + Alder + kjønn, 
                         family = binomial, data = .x)
    fit_model2 <- glmrob(Trafikkulykke_num ~ as.factor(Konklusjon) + Alder + kjønn + night + SnittUtenSF, 
                         family = binomial, data = .x)
    
    # Tidy manually
    tidy1 <- tidy_glmrob(fit_model1)
    tidy2 <- tidy_glmrob(fit_model2)
    
    # Combine and label models
    bind_rows(tidy1, tidy2) %>%
      mutate(model = case_when(
        row_number() <= nrow(tidy1) ~ "Model 1",
        TRUE ~ "Model 2"
      ))
    
  })) %>% 
  unnest(models) %>% 
  dplyr::select(model, term, estimate, std.error, p.value, OR, conf.low, conf.high) %>% 
  filter(term %in% c("as.factor(Konklusjon)Lett påvirket", 
                     "as.factor(Konklusjon)Moderat påvirket", 
                     "as.factor(Konklusjon)Tydelig påvirket")) %>% 
  mutate(term = fct_recode(as.factor(term),
                            "Mildly impaired" = "as.factor(Konklusjon)Lett påvirket",
                            "Moderately impaired" = "as.factor(Konklusjon)Moderat påvirket",
                            "Considerably impaired" = "as.factor(Konklusjon)Tydelig påvirket"),
         p.value = if_else(p.value < 0.001, "< 0.001", paste(round(p.value, 3))))


res_table <- estimates %>% 
  mutate(across(is.numeric, ~round(., 2)),
         est_ci = paste0(OR, " (", conf.low, ", ", conf.high, ")")) %>%
  dplyr::select(Model = model, "CTI conclusion" = term, "OR (95 % CI)" = est_ci, "Ptrend" = p.value) %>% 
  pivot_wider(names_from="CTI conclusion", values_from="OR (95 % CI)") %>% 
    select(Model, contains("impaired"), "Ptrend")
 
#writexl::write_xlsx(res_table, "...table-2.xlsx")
```

## Figure 3 - Forest plot

``` r
estimates %>% 
  filter(model == "Model 2") %>% 
  add_row(model = "Model 2", term="Not impaired (ref)", OR=1) %>% 
  mutate(term = fct_relevel(term, "Not impaired (ref)", "Mildly impaired", "Moderately impaired", "Considerably impaired")) %>% 
  ggplot(aes(x = OR, y=fct_rev(term), xmin=conf.low, xmax=conf.high)) +
       geom_rect(
    aes(
      xmin = -Inf,
      xmax = Inf,
      ymin = as.numeric(term) - 0.5,
      ymax = as.numeric(term) + 0.5,
      fill = as.numeric(term) %% 2 == 0
    ),
    alpha = 0.1,
    inherit.aes = FALSE
  ) +
  scale_fill_manual(
    values = c("gray40", "white"),
    guide = "none"
  ) +
  ggnewscale::new_scale_fill() +
  geom_vline(xintercept=1, lty=2, size=0.5, color="black", linewidth=1) +
  geom_pointrange(position = position_dodge(width = -1), shape=21, size = 1.3, fill="firebrick", linewidth=1.2) +
  theme_classic()+
  theme(legend.position="none",
        panel.grid=element_blank(),
        axis.text = element_text(size=12, color="black", face="bold"),
        axis.title = element_text(size=12, color="black", face="bold")) +
  scale_x_continuous(name="Odds ratio (95 % CI) of accident", limits = c(0.5, 2)) +
  scale_y_discrete(name="")

# ggsave("...figure-3.png", height=4, width=6.5, dpi=600)
```

## Overall analyses

To be added to results section of text

``` r
df %>% 
  mutate(impairment = case_when(Konklusjon != "Ikke påvirket"~"Impaired",
                                       TRUE ~ "Not impaired"),
         impairment=fct_relevel(as.factor(impairment), "Not impaired", "Impaired")) %>%
  nest(data = everything()) %>% 
  mutate(models = map(data, ~ {
    
    # Fit robust models
    fit_model1 <- glmrob(Trafikkulykke_num ~ as.factor(impairment) + Alder + kjønn, 
                         family = binomial, data = .x)
    fit_model2 <- glmrob(Trafikkulykke_num ~ as.factor(impairment) + Alder + kjønn + night + SnittUtenSF, 
                         family = binomial, data = .x)
    
    # Tidy manually
    tidy1 <- tidy_glmrob(fit_model1)
    tidy2 <- tidy_glmrob(fit_model2)
    
    # Combine and label models
    bind_rows(tidy1, tidy2) %>%
      mutate(model = case_when(
        row_number() <= nrow(tidy1) ~ "Model 1",
        TRUE ~ "Model 2"
      ))
    
  })) %>% 
  unnest(models) 
```

## Figure 4 - Contribution of covariates

``` r
estimates<-df %>% 
  mutate(Impairment = if_else(Konklusjon == "Ikke påvirket", "0", "1"),
         Impairment=as.factor(Impairment),
         Trafikkulykke = as.factor(Trafikkulykke),
         Alder_5 = Alder/5) %>% 
  nest(data = everything()) %>% 
  mutate(models = map(data, ~ {
    
    # Fit robust models
    fit_model1 <- glmrob(Trafikkulykke ~ as.factor(Impairment) + Alder_5 + kjønn, 
                         family = binomial, data = .x)
    fit_model2 <- glmrob(Trafikkulykke ~ as.factor(Impairment) + Alder_5 + kjønn + night + SnittUtenSF, 
                         family = binomial, data = .x)
    
    # Tidy manually
    tidy1 <- tidy_glmrob(fit_model1)
    tidy2 <- tidy_glmrob(fit_model2)
    
    # Combine and label models
    bind_rows(tidy1, tidy2) %>%
      mutate(model = case_when(
        row_number() <= nrow(tidy1) ~ "Model 1",
        TRUE ~ "Model 2"
      ))
    
  })) %>% 
  unnest(models) %>% 
  filter(term != "(Intercept)") %>% 
  mutate(term = as.factor(term),
         term = fct_recode(term, "Impaired vs. not impaired" = "as.factor(Impairment)1",
                           "Age, per 5-y increment" = "Alder_5",
                           "Male vs. female" = "kjønnMann",
                           "Night vs. day-time driving" = "night",
                           "Blood ethanol, g/kg" = "SnittUtenSF"))

estimates %>% 
  filter(model == "Model 2") %>% 
 ggplot(aes(x = OR, y=reorder(term, OR), xmin=conf.low, xmax=conf.high)) +
       geom_rect(
    aes(
      xmin = -Inf,
      xmax = Inf,
      ymin = as.numeric(term) - 0.5,
      ymax = as.numeric(term) + 0.5,
      fill = as.numeric(term) %% 2 == 0
    ),
    alpha = 0.1,
    inherit.aes = FALSE
  ) +
  scale_fill_manual(
    values = c("gray40", "white"),
    guide = "none"
  ) +
  ggnewscale::new_scale_fill() +
  geom_vline(xintercept=1, lty=2, size=0.5, color="black", linewidth=1) +
  geom_pointrange(position = position_dodge(width = -1), shape=21, size = 1.3, fill="firebrick", linewidth=1.2) +
  theme_classic()+
  theme(legend.position="none",
        panel.grid=element_blank(),
        axis.text = element_text(size=12, color="black", face="bold"),
        axis.title = element_text(size=12, color="black", face="bold")) +
  scale_x_continuous(name="Odds ratio (95 % CI) of accident", limits = c(0.7, 1.8), breaks=seq(0.7, 1.8, 0.1)) +
  scale_y_discrete(name="")

ggsave("...figure-4.png", height=4, width=6.5, dpi=600)  
```

## Supplemental table

With estimates from figure 4

``` r
tab<-estimates %>% 
  filter(model == "Model 2") %>% 
  mutate("OR (95 % CI)" = paste0(round(OR, 2), " (", round(conf.low, 2), ", ", round(conf.high, 2), ")"),
         p = "< 0.001") %>% 
  select(term, "OR (95 % CI)", p)

writexl::write_xlsx(tab, "...suppl-table.xlsx")
```

## Supplemental figure

Non-linear odds of accident predicted by blood alcohol concentration

``` r
# Fix variable
df<-df %>% 
  mutate(impairment = case_when(Konklusjon != "Ikke påvirket"~"Impaired",
                                       TRUE ~ "Not impaired"),
         impairment=fct_relevel(as.factor(impairment), "Not impaired", "Impaired"))


# Fit model with rcs
custom_knots <- c(0.2, 0.5, 1, 1.5, 2, 2.5)
model <- glmrob(
  Trafikkulykke_num ~ as.factor(impairment) + Alder + kjønn + night +
    rcs(SnittUtenSF, knots = custom_knots),
  family = binomial,
  data = df
)

# Prediction grid
pred_data <- data.frame(
  SnittUtenSF = seq(min(df$SnittUtenSF), max(df$SnittUtenSF), length.out = 200),
  impairment = "Not impaired",
  Alder = mean(df$Alder, na.rm = TRUE),
  kjønn = "Mann",
  night = 0
)

pred <- predict(model, newdata = pred_data, type = "link", se.fit = TRUE)

# Compute odds ratios relative to SnittUtenSF = 0
pred_data <- pred_data %>%
  mutate(
    logit = pred$fit,
    se = pred$se.fit,
    odds = exp(logit)
  )

# Reference odds at SnittUtenSF = 0
ref_pred <- predict(model, newdata = data.frame(
  SnittUtenSF = 0.04,
  impairment = "Not impaired",
  Alder = mean(df$Alder, na.rm = TRUE),
  kjønn = "Mann",
  night = 0
), type = "link", se.fit = TRUE)

ref_logit <- ref_pred$fit
ref_odds <- exp(ref_logit)

# Compute OR and CI
pred_data <- pred_data %>%
  mutate(
    OR = odds / ref_odds,
    lower = exp((logit - 1.96 * se) - ref_logit),
    upper = exp((logit + 1.96 * se) - ref_logit)
  )


# Plot
p_curve <- ggplot(pred_data, aes(x = SnittUtenSF, y = OR)) +
  geom_line(color = "firebrick", size = 1) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, fill = "firebrick") +
  geom_hline(yintercept = 1, linetype = "dotted") +
  geom_vline(xintercept = custom_knots, linetype = "dashed", color = "black") +
  labs(
    x = "Blood alcohol concentration (g/kg)",
    y = "OR of traffic accident"
  ) +
  theme_classic() +
  scale_x_continuous(limits=c(0.04, 3), breaks=c(0.2, 0.5, 1, 1.5, 2, 2.5, 3))

p_curve
#ggsave("...figure-xx-211125.png", height=6, width=7.5, dpi=600)
```

## Supplemental table

Based on non-linear analysis above

``` r
# Tidy the model
df$Snitt_cat <- cut(df$SnittUtenSF,
                    breaks = c(0.04, 0.2, 0.5, 1, 1.5, 2, 2.5, Inf),
                    labels = c("0.04-0.2", "0.2-0.5", "0.5-1", "1-1.5", "1.5-2", "2-2.5", ">2.5"),
                    right = FALSE)

model_cat <- glmrob(Trafikkulykke_num ~ as.factor(impairment) + Alder + kjønn + night +
                      relevel(Snitt_cat, ref = "0.04-0.2"),
                    family = binomial,
                    data = df)
summary(model_cat)


tid_cat <- broom::tidy(model_cat)  # term, estimate, std.error, p.value

# Compute OR and 95% CI
results_tibble <- tid_cat %>%
  mutate(
    Term = case_when(
      term == "(Intercept)" ~ "Intercept",
      term == "Alder" ~ "Age (years)",
      term == "kjønnMann" ~ "Male vs Female",
      term == "night" ~ "Night vs Day",
      str_detect(term, "^as.factor\\(impairment\\)") ~ str_replace(term, "^as.factor\\(impairment\\)", "Impairment: "),
      str_detect(term, "^Snitt_cat") ~ str_replace(term, "^Snitt_cat", "Alcohol intake: "),
      TRUE ~ term
    ),
    OR = exp(estimate),
    CI_lower = exp(estimate - 1.96 * std.error),
    CI_upper = exp(estimate + 1.96 * std.error),
    p_value = p.value
  ) %>%
  select(Term, OR, CI_lower, CI_upper, p_value) %>%
  mutate(
    OR_CI = sprintf("%.2f (%.2f, %.2f)", OR, CI_lower, CI_upper),
    p_value_fmt = ifelse(p_value < 0.001, "<0.001", sprintf("%.3f", p_value))
  ) %>%
  select(Term, OR_CI, p_value_fmt)

# View tibble
results_tibble
```

# Analyses added to text only

## Time from apprehension to blood sampling

``` r
df %>% 
  mutate(diff_h_rollover = diff_min_rollover/60) %>% 
  summarise(round(median(diff_h_rollover), 2),
           round(quantile(diff_h_rollover, c(0.25, 0.75)), 2))
```

## Time from blood sampling to CTI

``` r
df %>% 
  mutate(
  Hendelsesklokke = hms::as_hms(lubridate::period_to_seconds(lubridate::hm(Hendelsesklokke_clean))),
  Prøvenklokke    = hms::as_hms(lubridate::period_to_seconds(lubridate::hm(Prøvenklokke_clean))),
 Klokkeslett_clean    = hms::as_hms(lubridate::period_to_seconds(lubridate::hms(Klokkeslett_clean)))
) %>%
  mutate(
  # Raw signed difference (mins): Klokkeslett - prøveklokke
  diff_min_raw_cti = as.numeric(Klokkeslett_clean - Prøvenklokke, units = "mins"),
  
  # Rollover-corrected difference (mins) assuming klokkeslett can occur after midnight
  diff_min_cti_rollover = if_else(diff_min_raw_cti < 0, diff_min_raw_cti+ 24 * 60, diff_min_raw_cti),
  
  # Optional: same as an hms duration (HH:MM:SS) using the rollover-corrected minutes
  diff_hms_rollover = hms::hms(seconds = diff_min_rollover * 60),
  
  diff_min_cti_rollover = if_else(diff_min_raw_cti < 0, diff_min_raw_cti + 24 * 60, diff_min_raw_cti) 
  ) %>% 
  
  summarise(median(diff_min_raw_cti, na.rm=T),
            quantile(diff_min_raw_cti, c(0.25, 0.75), na.rm=T))
```

## Alcohol consentration by impairment

``` r
# Overall
df %>% 
  mutate(Konklusjon = as.factor(Konklusjon),
         Konklusjon = fct_relevel(Konklusjon, "Ikke påvirket",
                                  "Lett påvirket",
                                  "Moderat påvirket",
                                  "Tydelig påvirket")) %>% 
  lm(SnittUtenSF ~ as.numeric(Konklusjon), data=.) %>% 
  # summary
  broom::tidy()

# Accident group
df %>% 
  filter(Trafikkulykke == "Y") %>% 
  mutate(Konklusjon = as.factor(Konklusjon),
         Konklusjon = fct_relevel(Konklusjon, "Ikke påvirket",
                                  "Lett påvirket",
                                  "Moderat påvirket",
                                  "Tydelig påvirket")) %>% 
  lm(SnittUtenSF ~ as.numeric(Konklusjon), data=.) %>% 
  # summary
  broom::tidy()

# Non-acident group
df %>% 
  filter(Trafikkulykke == "N") %>% 
  mutate(Konklusjon = as.factor(Konklusjon),
         Konklusjon = fct_relevel(Konklusjon, "Ikke påvirket",
                                  "Lett påvirket",
                                  "Moderat påvirket",
                                  "Tydelig påvirket")) %>% 
  lm(SnittUtenSF ~ as.numeric(Konklusjon), data=.) %>% 
  # summary
  broom::tidy()
```

# Extra: All initial data cleaning

## Exclusion based on duration or incomplete data

``` r
df <- read_spss("...Ulykke.etanol.sav")

df<-df %>%  
  
  # Filter on timerule
  filter(Timerule == 1)
```

## Cleaning steps

``` r
# Delete redundant variables
df_new<-df %>% 
 select(-Føring_av_båt, -Voldsbruk, -Overgrep, -Brudd_narkotaklovgivningen, -Matrix, -Rusmidlerkontrol, Annen_ulykke, Annet, -Material, -SvarSts) %>% 
  
# Replace NULL with NA
  
  naniar::replace_with_na_all(condition = ~.x %in% common_na_strings)
```

## Inclusion criteria and cleaning of time variables

To get full dataset

``` r
df_new_excl<-df_new %>% 
  
  # With valid conclusion
  
  filter(Konklusjon %in% c("Ikke påvirket", "Lett påvirket", "Moderat påvirket", "Tydelig påvirket")) %>% 
  
  # Select drivers only %>% 
  
  filter(Føring_av_motorvogn == "Y") %>% 
  
  # With medical exam
  
  filter(!is.na(Legeundersøkelse)) %>% 

  # Exclude those without apprehension time
  
  filter(!is.na(Hendelsesklokke)) %>% 
  
  # Exclude those without sampling time
  
  filter(!is.na(Prøvenklokke)) %>% 
  
  # Exclude on missing age variable or implausible age variable
  
  filter(!is.na(Alder)) %>% 
  filter(Alder > 0) %>% 
  
  # Exclude those with missing kjønn
  
  filter(kjønn != "Ukjent")

# There are problems with the time variables. This is fixed below. 

# Time helper function


library(stringr)
library(lubridate)
library(hms)

# Helper: clean time strings according to your rules
clean_time_str <- function(x) {
  x <- as.character(x)
  x <- stringr::str_trim(x)                       # Trim outer whitespace
  x <- stringr::str_remove_all(x, "\\s+")         # Remove internal spaces
  x <- dplyr::na_if(x, "")                        # "" -> NA
  x <- ifelse(!is.na(x) & x == ":", NA, x)        # ":" only -> NA

  # --- New: If the string contains >=4 digits anywhere, take the LAST 4 digits as HHMM
  # e.g., "BKU03:17" -> "0317", "85922:52" -> "2252", "202501011230" -> "1230"
  digits_only <- stringr::str_replace_all(x, "\\D", "")   # strip all non-digits
  cond <- !is.na(digits_only) & nchar(digits_only) >= 4
  x[cond] <- stringr::str_sub(digits_only[cond], -4, -1)

  # If the time lacks a colon but is exactly 4 digits (HHMM): "0100" -> "01:00"
  x <- stringr::str_replace(x, "^(\\d{2})(\\d{2})$", "\\1:\\2")

  # If the time is 3 digits HMM: "930" -> "09:30"
  x <- stringr::str_replace(x, "^(\\d)(\\d{2})$",  "0\\1:\\2")

  # If only the hour is present with a trailing colon: "01:" or "1:" -> "01:00"/"1:00"
  x <- stringr::str_replace(x, "^(\\d{1,2}):$", "\\1:00")

  # --- New: Single-digit minutes like "21:2" -> "21:20" (append a trailing 0)
  # (This appends a '0' to any H: M pattern where minutes are single-digit.)
  x <- stringr::str_replace(x, "^(\\d{1,2}):(\\d)$", function(m) paste0(m, "0"))

  # --- New: Normalize "24:00" to "00:00"
  x <- ifelse(!is.na(x) & x == "24:00", "00:00", x)

  x
}


valid_time_re <- "^(?:[01]?\\d|2[0-3]):[0-5]\\d$"

test <- c(
  ":", "", NA, "01:", "0100", "930", "21:2", "7:5",
  "24:00", "BKU03:17", "85922:52", "12:34", "2500", "2360"
)

# Sanity check
cleaned <- clean_time_str(test)

data.frame(
  raw    = test,
  cleaned = cleaned,
  valid   = stringr::str_detect(cleaned, valid_time_re)
)

# Apply function

df_clean <- df_new_excl %>%
  mutate(
    Hendelsesklokke_clean = clean_time_str(Hendelsesklokke),
    Prøvenklokke_clean    = clean_time_str(Prøvenklokke),
   Klokkeslett_clean = clean_time_str(Klokkeslett)
  ) %>%
  # Exclude rows where hendelseklokke or prøvenklokke column is incomplete/invalid per rules
  filter(
    !is.na(Hendelsesklokke_clean) & str_detect(Hendelsesklokke_clean, valid_time_re),
    !is.na(Prøvenklokke_clean)    & str_detect(Prøvenklokke_clean,    valid_time_re),
  ) %>%
  # Parse to proper time-of-day objects (hms)
 mutate(
  Hendelsesklokke = hms::as_hms(lubridate::period_to_seconds(lubridate::hm(Hendelsesklokke_clean))),
  Prøvenklokke    = hms::as_hms(lubridate::period_to_seconds(lubridate::hm(Prøvenklokke_clean))),
 Klokkeslett_clean    = hms::as_hms(lubridate::period_to_seconds(lubridate::hm(Klokkeslett_clean)))
 ) %>%
 # select(-contains("_clean")) %>% 
  mutate(
  # Raw signed difference (mins): Prøvenklokke - Hendelsesklokke
  diff_min_raw = as.numeric(Prøvenklokke - Hendelsesklokke, units = "mins"),
  
  # Rollover-corrected difference (mins) assuming Prøvenklokke can occur after midnight
  diff_min_rollover = if_else(diff_min_raw < 0, diff_min_raw + 24 * 60, diff_min_raw),
  
  # Optional: same as an hms duration (HH:MM:SS) using the rollover-corrected minutes
  diff_hms_rollover = hms::hms(seconds = diff_min_rollover * 60)
) %>% 
  filter (diff_min_rollover>= 15 & diff_min_rollover<= 180) %>% 
  
  # Filter by earliest sample
  
  group_by(LPNR) %>%
  slice_min(order_by = Prøvenklokke, n = 1, with_ties = FALSE) %>%
  ungroup()

# Write new dataset

write_csv(df_clean, "...cri-data-clean-260925.csv")
```
