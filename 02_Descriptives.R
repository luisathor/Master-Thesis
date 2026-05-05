##############################################
# DESCRIPTIVES SETUP
##############################################

library(dplyr)
library(purrr)
library(ggplot2)
library(tools)

##############################################
# 1. LOAD ALL COUNTRY DATASETS
##############################################

data_dir_all <- "/Users/luisa/Documents/Master Thesis/data/data sets"

rds_files <- list.files(
  path       = data_dir_all,
  pattern    = "^[a-z]{3}\\.rds$",   # aut.rds, arm.rds, ...
  full.names = TRUE
)

stq_by_country_all <- setNames(
  lapply(rds_files, readRDS),
  file_path_sans_ext(basename(rds_files))
)

##############################################
# 2. STUDENTS BY COUNTRY AND BY GENDER
##############################################

## 2.1 Unique students per country and gender
students_country_gender <- map_dfr(
  names(stq_by_country_all),
  ~ {
    dat <- stq_by_country_all[[.x]]
    
    stu <- dat %>%
      select(STUDENTID, GENDER) %>%
      distinct()
    
    total <- nrow(stu)
    
    stu %>%
      group_by(GENDER) %>%
      summarise(
        N_students_gender = n(),
        .groups           = "drop"
      ) %>%
      mutate(
        Country          = .x,
        N_students_total = total,
        Pct_students_gender = 100 * N_students_gender / N_students_total,
        MeasureType      = "students_by_gender"
      ) %>%
      select(
        Country,
        MeasureType,
        GENDER,
        N_students_total,
        N_students_gender,
        Pct_students_gender
      )
  }
)

## 2.2 Country-level total students (no gender)
students_country <- students_country_gender %>%
  distinct(Country, N_students_total) %>%
  mutate(
    MeasureType = "students_total"
  )

##############################################
# 3. NUMBER OF ITEMS AND SCALES PER COUNTRY
##############################################

## 3.1 Number of distinct items per country
items_country <- map_dfr(
  names(stq_by_country_all),
  ~ stq_by_country_all[[.x]] %>%
    distinct(ITEM) %>%
    summarise(
      Country     = .x,
      N_items     = n(),
      MeasureType = "items_total"
    )
)

## 3.2 Number of distinct scales per country
scales_country <- map_dfr(
  names(stq_by_country_all),
  ~ stq_by_country_all[[.x]] %>%
    distinct(SCALE) %>%
    summarise(
      Country     = .x,
      N_scales    = n(),
      MeasureType = "scales_total"
    )
)

##############################################
# 4. ITEMS AND SCALES BY FORMAT AND CONSTRUCT
##############################################

## 4.1 Scales and items by format and country
scales_items_format_country <- map_dfr(
  names(stq_by_country_all),
  ~ stq_by_country_all[[.x]] %>%
    group_by(FORMAT) %>%
    summarise(
      N_scales_format = n_distinct(SCALE),
      N_items_format  = n_distinct(ITEM),
      .groups         = "drop"
    ) %>%
    mutate(
      Country     = .x,
      MeasureType = "by_format"
    ) %>%
    select(
      Country, MeasureType,
      FORMAT,
      N_scales_format, N_items_format
    )
)

## 4.2 Items by construct and country
items_construct_country <- map_dfr(
  names(stq_by_country_all),
  ~ stq_by_country_all[[.x]] %>%
    group_by(CONSTRUCT) %>%
    summarise(
      N_items_construct = n_distinct(ITEM),
      .groups           = "drop"
    ) %>%
    mutate(
      Country     = .x,
      MeasureType = "items_by_construct"
    ) %>%
    select(
      Country, MeasureType,
      CONSTRUCT,
      N_items_construct
    )
)

## 4.3 FORMAT by CONSTRUCT (country-level)
format_construct_country <- map_dfr(
  names(stq_by_country_all),
  ~ stq_by_country_all[[.x]] %>%
    group_by(FORMAT, CONSTRUCT) %>%
    summarise(
      N_items_fmt_constr   = n_distinct(ITEM),
      N_scales_fmt_constr  = n_distinct(SCALE),
      .groups              = "drop"
    ) %>%
    mutate(
      Country     = .x,
      MeasureType = "format_by_construct"
    ) %>%
    select(
      Country, MeasureType,
      FORMAT, CONSTRUCT,
      N_items_fmt_constr,
      N_scales_fmt_constr
    )
)
format_construct_country <- map_dfr(
  names(stq_by_country_all),
  ~ stq_by_country_all[[.x]] %>%
    group_by(FORMAT, CONSTRUCT) %>%
    summarise(
      N_items_fmt_constr   = n_distinct(ITEM),
      N_scales_fmt_constr  = n_distinct(SCALE),
      .groups              = "drop"
    ) %>%
    mutate(
      Country     = .x,
      MeasureType = "format_by_construct"
    ) %>%
    select(
      Country, MeasureType,
      FORMAT, CONSTRUCT,
      N_items_fmt_constr,
      N_scales_fmt_constr
    )
) %>%
  group_by(Country, CONSTRUCT) %>%
  mutate(
    pct_items_fmt_constr  = 100 * N_items_fmt_constr  / sum(N_items_fmt_constr),
    pct_scales_fmt_constr = 100 * N_scales_fmt_constr / sum(N_scales_fmt_constr)
  ) %>%
  ungroup()

construct_format_avg <- format_construct_country %>%
  group_by(CONSTRUCT, FORMAT) %>%
  summarise(
    mean_pct_items  = mean(pct_items_fmt_constr,  na.rm = TRUE),
    sd_pct_items    = sd(pct_items_fmt_constr,    na.rm = TRUE),
    n_countries     = n_distinct(Country),
    .groups         = "drop"
  ) %>%
  arrange(CONSTRUCT, FORMAT)


##############################################
# 5. ABSOLUTE NONRESPONSE (NR)
##############################################
# NONRESPONSE: 1 = nonresponse, 0 = response, NA = structurally missing

## 5.1 NR per country (all observations)
nr_country <- map_dfr(
  names(stq_by_country_all),
  ~ stq_by_country_all[[.x]] %>%
    summarise(
      N_obs            = sum(!is.na(NONRESPONSE)),
      N_nonresponse    = sum(NONRESPONSE == 1, na.rm = TRUE),
      Nonresp_rate     = N_nonresponse / N_obs,
      Nonresp_ratePct  = 100 * Nonresp_rate,
      .groups          = "drop"
    ) %>%
    mutate(
      Country     = .x,
      MeasureType = "nr_country"
    ) %>%
    select(
      Country, MeasureType,
      N_obs, N_nonresponse, Nonresp_rate, Nonresp_ratePct
    )
)
mean(nr_country$Nonresp_rate)


## 5.2 NR by gender and country
nr_country_gender <- map_dfr(
  names(stq_by_country_all),
  ~ stq_by_country_all[[.x]] %>%
    group_by(GENDER) %>%
    summarise(
      N_obs            = sum(!is.na(NONRESPONSE)),
      N_nonresponse    = sum(NONRESPONSE == 1, na.rm = TRUE),
      Nonresp_rate     = N_nonresponse / N_obs,
      Nonresp_ratePct  = 100 * Nonresp_rate,
      .groups          = "drop"
    ) %>%
    mutate(
      Country     = .x,
      MeasureType = "nr_by_gender"
    ) %>%
    select(
      Country, MeasureType,
      GENDER,
      N_obs, N_nonresponse, Nonresp_rate, Nonresp_ratePct
    )
)

tapply(nr_country_gender$Nonresp_ratePct,
       nr_country_gender$GENDER,
       mean, na.rm = TRUE)

## 5.3 NR by item and country
nr_country_item <- map_dfr(
  names(stq_by_country_all),
  ~ stq_by_country_all[[.x]] %>%
    group_by(ITEM) %>%
    summarise(
      N_obs            = sum(!is.na(NONRESPONSE)),
      N_nonresponse    = sum(NONRESPONSE == 1, na.rm = TRUE),
      Nonresp_rate     = N_nonresponse / N_obs,
      Nonresp_ratePct  = 100 * Nonresp_rate,
      .groups          = "drop"
    ) %>%
    mutate(
      Country     = .x,
      MeasureType = "nr_by_item"
    ) %>%
    select(
      Country, MeasureType,
      ITEM,
      N_obs, N_nonresponse, Nonresp_rate, Nonresp_ratePct
    )
)

## 5.4 NR by scale and country
nr_country_scale <- map_dfr(
  names(stq_by_country_all),
  ~ stq_by_country_all[[.x]] %>%
    group_by(SCALE) %>%
    summarise(
      N_obs            = sum(!is.na(NONRESPONSE)),
      N_nonresponse    = sum(NONRESPONSE == 1, na.rm = TRUE),
      Nonresp_rate     = N_nonresponse / N_obs,
      Nonresp_ratePct  = 100 * Nonresp_rate,
      .groups          = "drop"
    ) %>%
    mutate(
      Country     = .x,
      MeasureType = "nr_by_scale"
    ) %>%
    select(
      Country, MeasureType,
      SCALE,
      N_obs, N_nonresponse, Nonresp_rate, Nonresp_ratePct
    )
)

## 5.5 NR by format and country
nr_country_format <- map_dfr(
  names(stq_by_country_all),
  ~ stq_by_country_all[[.x]] %>%
    group_by(FORMAT) %>%
    summarise(
      N_obs            = sum(!is.na(NONRESPONSE)),
      N_nonresponse    = sum(NONRESPONSE == 1, na.rm = TRUE),
      Nonresp_rate     = N_nonresponse / N_obs,
      Nonresp_ratePct  = 100 * Nonresp_rate,
      .groups          = "drop"
    ) %>%
    mutate(
      Country     = .x,
      MeasureType = "nr_by_format"
    ) %>%
    select(
      Country, MeasureType,
      FORMAT,
      N_obs, N_nonresponse, Nonresp_rate, Nonresp_ratePct
    )
)

## 5.6 NR by position (local and global) and country
## Assume variables: GLOBAL_C (global position), LOCAL_C (local position)

# 5.6.1 NR by global position (continuous) and country
nr_country_global_pos <- map_dfr(
  names(stq_by_country_all),
  ~ stq_by_country_all[[.x]] %>%
    group_by(GLOBAL_C) %>%
    summarise(
      MeanNonresp       = mean(NONRESPONSE, na.rm = TRUE),
      .groups           = "drop"
    ) %>%
    mutate(
      Country           = .x,
      MeasureType       = "nr_by_global_pos",
      MeanNonrespPct    = 100 * MeanNonresp
    ) %>%
    select(
      Country, MeasureType,
      GLOBAL_C,
      MeanNonresp, MeanNonrespPct
    )
)

# 5.6.2 NR by local position (continuous) and country
nr_country_local_pos <- map_dfr(
  names(stq_by_country_all),
  ~ stq_by_country_all[[.x]] %>%
    group_by(LOCAL_C) %>%
    summarise(
      MeanNonresp       = mean(NONRESPONSE, na.rm = TRUE),
      .groups           = "drop"
    ) %>%
    mutate(
      Country           = .x,
      MeasureType       = "nr_by_local_pos",
      MeanNonrespPct    = 100 * MeanNonresp
    ) %>%
    select(
      Country, MeasureType,
      LOCAL_C,
      MeanNonresp, MeanNonrespPct
    )
)

## 5.7 NR by construct and country
nr_country_construct <- map_dfr(
  names(stq_by_country_all),
  ~ stq_by_country_all[[.x]] %>%
    group_by(CONSTRUCT) %>%
    summarise(
      N_obs            = sum(!is.na(NONRESPONSE)),
      N_nonresponse    = sum(NONRESPONSE == 1, na.rm = TRUE),
      Nonresp_rate     = N_nonresponse / N_obs,
      Nonresp_ratePct  = 100 * Nonresp_rate,
      .groups          = "drop"
    ) %>%
    mutate(
      Country     = .x,
      MeasureType = "nr_by_construct"
    ) %>%
    select(
      Country, MeasureType,
      CONSTRUCT,
      N_obs, N_nonresponse, Nonresp_rate, Nonresp_ratePct
    )
)

##############################################
# 6. OVERALL (ACROSS-COUNTRY) STATISTICS
##############################################
# Bind all country data, then compute overall stats.

all_data <- bind_rows(
  lapply(names(stq_by_country_all), function(ctry) {
    stq_by_country_all[[ctry]] %>%
      mutate(Country = ctry)
  })
)

## 6.1 Overall item nonresponse per item
overall_nr_item <- all_data %>%
  group_by(ITEM) %>%
  summarise(
    N_obs            = sum(!is.na(NONRESPONSE)),
    N_nonresponse    = sum(NONRESPONSE == 1, na.rm = TRUE),
    Nonresp_rate     = N_nonresponse / N_obs,
    Nonresp_ratePct  = 100 * Nonresp_rate,
    Pos_global       = mean(GLOBAL_C, na.rm = TRUE),
    Pos_local        = mean(LOCAL_C, na.rm = TRUE),
    .groups          = "drop"
  ) %>%
  mutate(
    MeasureType = "overall_nr_by_item"
  )
summary(overall_nr_item$Nonresp_rate)

## 6.2 Overall nonresponse per scale
overall_nr_scale <- all_data %>%
  group_by(SCALE) %>%
  summarise(
    N_obs            = sum(!is.na(NONRESPONSE)),
    N_nonresponse    = sum(NONRESPONSE == 1, na.rm = TRUE),
    Nonresp_rate     = N_nonresponse / N_obs,
    Nonresp_ratePct  = 100 * Nonresp_rate,
    .groups          = "drop"
  ) %>%
  mutate(
    MeasureType = "overall_nr_by_scale"
  )

summary(overall_nr_scale$Nonresp_rate)

## 6.3 Overall nonresponse by format
overall_nr_format <- all_data %>%
  group_by(FORMAT) %>%
  summarise(
    N_obs            = sum(!is.na(NONRESPONSE)),
    N_nonresponse    = sum(NONRESPONSE == 1, na.rm = TRUE),
    Nonresp_rate     = N_nonresponse / N_obs,
    Nonresp_ratePct  = 100 * Nonresp_rate,
    .groups          = "drop"
  ) %>%
  mutate(
    MeasureType = "overall_nr_by_format"
  )

## 6.4 Overall nonresponse by construct
overall_nr_construct <- all_data %>%
  group_by(CONSTRUCT) %>%
  summarise(
    N_obs            = sum(!is.na(NONRESPONSE)),
    N_nonresponse    = sum(NONRESPONSE == 1, na.rm = TRUE),
    Nonresp_rate     = N_nonresponse / N_obs,
    Nonresp_ratePct  = 100 * Nonresp_rate,
    .groups          = "drop"
  ) %>%
  mutate(
    MeasureType = "overall_nr_by_construct"
  )

## 6.5 Overall nonresponse by position (global/local)
overall_nr_global_pos <- all_data %>%
  group_by(GLOBAL_C) %>%
  summarise(
    MeanNonresp    = mean(NONRESPONSE, na.rm = TRUE),
    MeanNonrespPct = 100 * MeanNonresp,
    .groups        = "drop"
  ) %>%
  mutate(
    MeasureType = "overall_nr_by_global_pos"
  )

overall_nr_local_pos <- all_data %>%
  group_by(LOCAL_C) %>%
  summarise(
    MeanNonresp    = mean(NONRESPONSE, na.rm = TRUE),
    MeanNonrespPct = 100 * MeanNonresp,
    .groups        = "drop"
  ) %>%
  mutate(
    MeasureType = "overall_nr_by_local_pos"
  )

## 6.6 Overall counts of items/scales, students
overall_items <- all_data %>%
  distinct(ITEM) %>%
  summarise(
    N_items_total = n(),
    MeasureType   = "overall_items_total"
  )

overall_scales <- all_data %>%
  distinct(SCALE) %>%
  summarise(
    N_scales_total = n(),
    MeasureType    = "overall_scales_total"
  )

overall_students <- all_data %>%
  distinct(Country, STUDENTID) %>%
  summarise(
    N_students_total = n(),
    MeasureType      = "overall_students_total"
  )

#Country Names
country_names <- tibble::tibble(
  Country = c(
    "aad", "adu", "are", "ash", "aus", "aut", "aze", "bhr", "bra", "chl",
    "civ", "cyp", "cze", "eng", "fin", "fra", "geo", "hkg", "hun", "irl",
    "irn", "isr", "ita", "jor", "jpn", "kaz", "kor", "kwt", "ltu", "mar",
    "mlt", "mys", "nor", "nzl", "omn", "prt", "pse", "qat", "rom", "sau",
    "sgp", "swe", "tur", "twn", "usa", "uzb", "zaf"
  ),
  Country_full = c(
    "Abu Dhabi, UAE*",             # aad
    "Dubai, UAE*",                 # adu
    "United Arab Emirates",        # are
    "Sharjah, UAE*",               # ash
    "Australia",                   # aus
    "Austria",                     # aut
    "Azerbaijan",                  # aze
    "Bahrain",                     # bhr
    "Brazil",                      # bra
    "Chile",                       # chl
    "Cote d’Ivoire",               # civ
    "Cyprus",                      # cyp
    "Czech Republic",              # cze
    "England",                     # eng
    "Finland",                     # fin
    "France",                      # fra
    "Georgia",                     # geo
    "Hong Kong SAR",               # hkg
    "Hungary",                     # hun
    "Ireland",                     # irl
    "Iran, Islamic Rep. of",       # irn
    "Israel",                      # isr
    "Italy",                       # ita
    "Jordan",                      # jor
    "Japan",                       # jpn
    "Kazakhstan",                  # kaz
    "Korea, Rep. of",              # kor
    "Kuwait",                      # kwt
    "Lithuania",                   # ltu
    "Morocco",                     # mar
    "Malta",                       # mlt
    "Malaysia",                    # mys
    "Norway",                      # nor
    "New Zealand",                 # nzl
    "Oman",                        # omn
    "Portugal",                    # prt
    "Palestinian Nat’l Auth.",     # pse
    "Qatar",                       # qat
    "Romania",                     # rom
    "Saudi Arabia",                # sau
    "Singapore",                   # sgp
    "Sweden",                      # swe
    "Türkiye",                     # tur
    "Chinese Taipei",              # twn
    "United States",               # usa
    "Uzbekistan",                  # uzb
    "South Africa"                 # zaf
  )
)

##############################################
# FIGURE A1: Country-Wise Average Item Nonresponse Rates
##############################################

avg_item_nr_country <- nr_country_item %>%
  group_by(Country) %>%
  summarise(
    MeanNonresp_rate    = mean(Nonresp_rate, na.rm = TRUE),
    MeanNonresp_ratePct = 100 * MeanNonresp_rate,
    .groups             = "drop"
  ) %>%
  left_join(country_names, by = "Country") %>%
  arrange(MeanNonresp_rate) %>%
  mutate(Country_full = factor(Country_full, levels = Country_full))

fig_A1 <- ggplot(avg_item_nr_country,
                 aes(x = Country_full, y = MeanNonresp_ratePct)) +
  geom_col(fill = "grey40") +
  coord_flip() +
  scale_y_continuous(
    breaks = seq(
      from = 0,
      to   = ceiling(max(avg_item_nr_country$MeanNonresp_ratePct, na.rm = TRUE)),
      by   = 2
    )
  ) +
  labs(
    title = "",
    x     = "Country",
    y     = "Average item nonresponse rate (%)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor   = element_blank()
  )

# Print / save
print(fig_A1)

ggsave("Figure_A1_country_item_NR.png", fig_A1, width = 8, height = 6, dpi = 300)

##############################################
# FIGURE A2:
# Scale-Wise Average Nonresponse Rates Across Countries
##############################################

# 1) Aggregate scale-level NR across countries
scale_nr_across_countries <- nr_country_scale %>%
  group_by(SCALE) %>%
  summarise(
    MeanNonresp_ratePct = 100 * mean(Nonresp_rate, na.rm = TRUE),
    .groups             = "drop"
  ) %>%
  mutate(
    # keep original order of SCALE
    SCALE = factor(SCALE, levels = unique(SCALE))
  )


# 2) Simple bar plot (histogram style)
fig_A2_simple <- ggplot(
  scale_nr_across_countries,
  aes(x = SCALE, y = MeanNonresp_ratePct)
) +
  geom_col(fill = "grey40") +
  scale_y_continuous(
    breaks = seq(
      from = 0,
      to   = ceiling(max(scale_nr_across_countries$MeanNonresp_ratePct,
                         na.rm = TRUE)),
      by   = 2
    )
  ) +
  labs(
    title = "Figure A2. Scale-Wise Average Nonresponse Rates Across Countries",
    x     = "Scale",
    y     = "Average nonresponse rate (%)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1),
    panel.grid.minor = element_blank()
  )

print(fig_A2_simple)


# Print / save
print(fig_A2_simple)
# ggsave("Figure_A2_scale_NR_simple.png",
#        fig_A2_simple, width = 10, height = 5, dpi = 300)



