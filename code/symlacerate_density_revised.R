library(ggplot2)
library(ggpubr)
library(plotrix)
library(tidyverse)
library(dplyr)
library(car)
library(lme4)
library(emmeans)
library(qqplotr)
library(here)
library(patchwork)
library(multcomp)
library(multcompView)
library(broom)
library(rstatix)
library(janitor)
library(tibble)
library(magick)
library(grid)

rm(list = ls())
graphics.off()


getwd()
setwd("/Users/junbc/Documents/GitHub/heating_lacerates_final/")

# Avoid conflicts with functions from other loaded packages
select    <- dplyr::select
filter    <- dplyr::filter
mutate    <- dplyr::mutate
summarise <- dplyr::summarise
summarize <- dplyr::summarize
group_by  <- dplyr::group_by
arrange   <- dplyr::arrange
rename    <- dplyr::rename
count     <- dplyr::count
left_join <- dplyr::left_join


# 1) Symbiotic lacerate symbiont density

symdensity_raw <- read.csv(
  "data/LacerateSymDensity.csv",
  check.names = FALSE
)

bad_names <- is.na(names(symdensity_raw)) | names(symdensity_raw) == ""
if (any(bad_names)) {
  names(symdensity_raw)[bad_names] <- paste0("V", seq_len(sum(bad_names)))
}

symdensity_filtered <- symdensity_raw %>%
  filter(
    Type == "Symbiont Area",
    day != "IGNORE",
    treatment != "IGNORE",
    Label != "Snap-1510.czi",
    Label != "Snap-1479.czi"
  ) %>%
  mutate(
    day = as.numeric(day),
    calculation = as.numeric(calculation)
  )

symdensity_wellmeans <- symdensity_filtered %>%
  group_by(day, treatment, well) %>%
  summarise(
    calculation = mean(calculation, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    day = factor(day, levels = c(0, 1, 5, 7, 9, 11, 13, 14)),
    treatment = factor(treatment, levels = c("Sym-Control", "Sym-HS"))
  )


# 2) Symbiotic lacerate statistics

symdensity_stats <- symdensity_wellmeans %>%
  mutate(
    day = factor(day, levels = c(0, 1, 5, 7, 9, 11, 13, 14)),
    treatment = factor(treatment, levels = c("Sym-Control", "Sym-HS"))
  )

mod_aov <- lm(
  calculation ~ treatment * day,
  data = symdensity_stats
)

anova_symdensity <- Anova(mod_aov, type = "II")
print(anova_symdensity)

anova_symdensity_df <- as.data.frame(anova_symdensity) %>%
  tibble::rownames_to_column("Factor")

write.csv(
  anova_symdensity_df,
  file = file.path(
    "~/Documents/GitHub/heating_lacerates_final/tables",
    "TableS4_anova_symdensity.csv"
  ),
  row.names = FALSE
)

# Post-hoc tests for sym lacerates

# Tukey: Sym-25°C vs. Sym-32°C at each DPL
emm_symdensity <- emmeans(mod_aov, ~ treatment | day)
tukey_symdensity <- summary(pairs(emm_symdensity, adjust = "tukey"))
print(tukey_symdensity)

tukey_symdensity_df <- as.data.frame(tukey_symdensity)


# Dunnett: Sym-25°C against 0 DPL
emm_symdensity_25 <- emmeans(mod_aov, ~ day, at = list(treatment = "Sym-Control"))
dunnett_symdensity_25 <- summary(contrast(emm_symdensity_25, method = "dunnett", ref = 1, adjust = "dunnettx"))
print(dunnett_symdensity_25)

dunnett_symdensity_25_df <- as.data.frame(dunnett_symdensity_25)


# Dunnett: Sym-32°C against 0 DPL
emm_symdensity_32 <- emmeans(mod_aov, ~ day, at = list(treatment = "Sym-HS"))
dunnett_symdensity_32 <- summary(contrast(emm_symdensity_32, method = "dunnett", ref = 1, adjust = "dunnettx"))
print(dunnett_symdensity_32)

dunnett_symdensity_32_df <- as.data.frame(dunnett_symdensity_32)


# Combine post-hoc tests
posthoc_symdensity_df <- bind_rows(
  tukey_symdensity_df %>%
    mutate(Test = "Tukey",
           Comparison = "Sym-25°C vs. Sym-32°C",
           contrast = paste0(day, " dpl")),
  
  dunnett_symdensity_25_df %>%
    mutate(Test = "Dunnett",
           Comparison = "Sym-25°C"),
  
  dunnett_symdensity_32_df %>%
    mutate(Test = "Dunnett",
           Comparison = "Sym-32°C")
) %>%
  select(Test, Comparison, contrast, estimate, SE, df, t.ratio, p.value)


print(posthoc_symdensity_df)


# Export post-hoc table
write.csv(
  posthoc_symdensity_df,
  file = file.path(
    "~/Documents/GitHub/heating_lacerates_final/tables",
    "TableS5_posthoc_symdensity.csv"
  ),
  row.names = FALSE
)


# 4) Final symbiotic lacerate plot

theme_set(
  theme_bw(base_size = 12, base_family = "sans")
)

p_symdensity_final <- ggplot(
  symdensity_stats,
  aes(x = day, y = calculation, color = treatment)
) +
  geom_jitter(
    position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.7),
    size = 2,
    alpha = 0.7
  ) +
  geom_boxplot(
    aes(group = interaction(day, treatment)),
    position = position_dodge(width = 0.7),
    width = 0.5,
    fill = NA,
    linewidth = 1
  ) +
  scale_color_manual(
    values = c("Sym-Control" = "#3B6FB6", "Sym-HS" = "#E64B35"),
    labels = c("Sym-25°C", "Sym-32°C")
  ) +
  labs(
    x = "Days post laceration",
    y = "Symbiont density (%)"
  ) +
  theme(
    panel.grid = element_blank(),
    legend.title = element_blank(),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 11),
    legend.text = element_text(size = 11),
    legend.position = c(0.02, 0.98),
    legend.justification = c(0, 1),
    legend.background = element_blank(),
    legend.key = element_blank()
  )

p_symdensity_final

# 6) Inoculated lacerate symbiont density

inoc_raw <- read.csv(
  "data/Lacerate-Inoc-Sym-Density.csv",
  check.names = FALSE
)

bad_names <- is.na(names(inoc_raw)) | names(inoc_raw) == ""
if (any(bad_names)) {
  names(inoc_raw)[bad_names] <- paste0("V", seq_len(sum(bad_names)))
}

inoc_filtered <- inoc_raw %>%
  filter(Type == "Symbiont Area") %>%
  filter(is.na(notes) | notes == "") %>%
  mutate(
    day = as.numeric(day),
    calculation = as.numeric(calculation),
    treatment = as.character(treatment)
  ) %>%
  filter(
    treatment %in% c("inoc-25C", "inoc-32C"),
    !is.na(day),
    !is.na(calculation)
  )

inoc_wellmeans <- inoc_filtered %>%
  group_by(day, treatment, well) %>%
  summarise(
    calculation = mean(calculation, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    day = factor(day, levels = sort(unique(day))),
    treatment = factor(treatment, levels = c("inoc-25C", "inoc-32C"))
  )


# 7) Inoculated lacerate statistics

mod_inoc <- lm(
  calculation ~ treatment * day,
  data = inoc_wellmeans
)

anova_inoc <- Anova(mod_inoc, type = "II")
print(anova_inoc)

anova_inoc_df <- as.data.frame(anova_inoc) %>%
  tibble::rownames_to_column("Factor")

write.csv(
  anova_inoc_df,
  file = file.path(
    "~/Documents/GitHub/heating_lacerates_final/tables",
    "TableS6_anova_inoc.csv"
  ),
  row.names = FALSE
)

# Post-hoc tests for inoc lacerates

# Tukey: Inoc-25°C vs. Inoc-32°C at each DPL
emm_inoc <- emmeans(mod_inoc, ~ treatment | day)
tukey_inoc <- summary(pairs(emm_inoc, adjust = "tukey"))
print(tukey_inoc)

tukey_inoc_df <- as.data.frame(tukey_inoc)


# Dunnett: Inoc-25°C against 7 DPL
emm_inoc_25 <- emmeans(mod_inoc, ~ day, at = list(treatment = "inoc-25C"))
dunnett_inoc_25 <- summary(contrast(emm_inoc_25, method = "dunnett", ref = 1, adjust = "dunnettx"))
print(dunnett_inoc_25)

dunnett_inoc_25_df <- as.data.frame(dunnett_inoc_25)


# Dunnett: Inoc-32°C against 7 DPL
emm_inoc_32 <- emmeans(mod_inoc, ~ day, at = list(treatment = "inoc-32C"))
dunnett_inoc_32 <- summary(contrast(emm_inoc_32, method = "dunnett", ref = 1, adjust = "dunnettx"))
print(dunnett_inoc_32)

dunnett_inoc_32_df <- as.data.frame(dunnett_inoc_32)


# Combine post-hoc tests
posthoc_inoc_df <- bind_rows(
  tukey_inoc_df %>%
    mutate(Test = "Tukey",
           Comparison = "Inoc-25°C vs. Inoc-32°C",
           contrast = paste0(day, " dpl")),
  
  dunnett_inoc_25_df %>%
    mutate(Test = "Dunnett",
           Comparison = "Inoc-25°C"),
  
  dunnett_inoc_32_df %>%
    mutate(Test = "Dunnett",
           Comparison = "Inoc-32°C")
) %>%
  select(Test, Comparison, contrast, estimate, SE, df, t.ratio, p.value)


print(posthoc_inoc_df)

write.csv(
  posthoc_inoc_df,
  file = file.path(
    "~/Documents/GitHub/heating_lacerates_final/tables",
    "TableS7_posthoc_inoc.csv"
  ),
  row.names = FALSE
)

# 9) Final inoculated lacerate plot

p_inoc_symdensity <- ggplot(
  inoc_wellmeans,
  aes(x = day, y = calculation, color = treatment)
) +
  geom_jitter(
    position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.7),
    size = 2,
    alpha = 0.7
  ) +
  geom_boxplot(
    aes(group = interaction(day, treatment)),
    position = position_dodge(width = 0.7),
    width = 0.5,
    fill = NA,
    linewidth = 1
  ) +
  scale_color_manual(
    values = c("inoc-25C" = "#3B88C3", "inoc-32C" = "#D95F02"),
    labels = c("Inoc-25°C", "Inoc-32°C")
  ) +
  labs(
    x = "Days post laceration",
    y = "Symbiont density (%)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    legend.title = element_blank(),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 11),
    legend.text = element_text(size = 11),
    legend.position = c(0.02, 0.98),
    legend.justification = c(0, 1),
    legend.background = element_blank(),
    legend.key = element_blank()
  )

p_inoc_symdensity



img_meta_c8 <- tribble(
  ~row_lab,      ~col_lab, ~file,
  
  "Sym\n25°C",  "BF", "~/Documents/Github/heating_lacerates_final/images/panel_inoc/S25_dpl14_bf.png",
  "Sym\n25°C",  "FL", "~/Documents/Github/heating_lacerates_final/images/panel_inoc/S25_dpl14_fl.png",
  
  "Sym\n32°C",  "BF", "~/Documents/Github/heating_lacerates_final/images/panel_inoc/S32_dpl14_bf.png",
  "Sym\n32°C",  "FL", "~/Documents/Github/heating_lacerates_final/images/panel_inoc/S32_dpl14_fl.png",
  
  "Inoc\n25°C", "BF", "~/Documents/Github/heating_lacerates_final/images/panel_inoc/I25_dpl14_bf.png",
  "Inoc\n25°C", "FL", "~/Documents/Github/heating_lacerates_final/images/panel_inoc/I25_dpl14_fl.png",
  
  "Inoc\n32°C", "BF", "~/Documents/Github/heating_lacerates_final/images/panel_inoc/I32_dpl14_bf_Snap-995_crop.png",
  "Inoc\n32°C", "FL", "~/Documents/Github/heating_lacerates_final/images/panel_inoc/I32_dpl14_fl_Snap-994_crop.png"
)

img_meta_c8



make_image_panel_c8 <- function(img_meta_c8) {
  
  row_levels <- unique(img_meta_c8$row_lab)
  col_levels <- unique(img_meta_c8$col_lab)
  
  img_meta_c8 <- img_meta_c8 %>%
    mutate(
      row_lab = factor(row_lab, levels = rev(row_levels)),
      col_lab = factor(col_lab, levels = col_levels),
      row_num = as.numeric(row_lab),
      col_num = as.numeric(col_lab)
    )
  
  image_size <- 0.98
  col_gap <- 1.04
  row_gap <- 1.12
  
  img_meta_c8 <- img_meta_c8 %>%
    mutate(
      x_center = col_num * col_gap + 0.22,
      y_center = row_num * row_gap
    )
  
  p <- ggplot() +
    xlim(0.55, 2.88) +
    ylim(0.35, max(img_meta_c8$y_center) + 0.65) +
    theme_void(base_family = "sans")
  
  for (i in seq_len(nrow(img_meta_c8))) {
    if (file.exists(img_meta_c8$file[i])) {
      img <- image_read(img_meta_c8$file[i])
      grob <- rasterGrob(as.raster(img), interpolate = TRUE)
      
      p <- p + annotation_custom(
        grob,
        xmin = img_meta_c8$x_center[i] - image_size / 2,
        xmax = img_meta_c8$x_center[i] + image_size / 2,
        ymin = img_meta_c8$y_center[i] - image_size / 2,
        ymax = img_meta_c8$y_center[i] + image_size / 2
      )
    }
  }
  
  row_df <- img_meta_c8 %>%
    distinct(row_lab, y_center) %>%
    mutate(lab = as.character(row_lab))
  
  p +
    geom_text(
      data = row_df,
      aes(x = 0.80, y = y_center, label = lab),
      hjust = 1,
      size = 3.8,
      fontface = "bold",
      family = "sans"
    ) +
    annotate(
      "text",
      x = 1.24,
      y = 0.35,
      label = "BF",
      size = 3.8,
      fontface = "bold",
      family = "sans"
    ) +
    annotate(
      "text",
      x = 2.28,
      y = 0.35,
      label = "FL",
      size = 3.8,
      fontface = "bold",
      family = "sans"
    )
}

image_panel_c8 <- make_image_panel_c8(img_meta_c8)



matched_legend_theme <- theme(
  legend.position = c(0.03, 0.97),
  legend.justification = c(0, 1),
  legend.background = element_blank(),
  legend.key = element_blank(),
  legend.title = element_blank(),
  legend.text = element_text(size = 11),
  legend.margin = margin(0, 0, 0, 0),
  legend.box.margin = margin(0, 0, 0, 0)
)

p_symdensity_final <- p_symdensity_final +
  coord_cartesian(ylim = c(0, 60)) +
  matched_legend_theme +
  theme(
    plot.margin = margin(t = 5, r = 5, b = 2, l = 5),
    axis.title.x = element_text(margin = margin(t = 1))
  )

p_inoc_symdensity <- p_inoc_symdensity +
  coord_cartesian(ylim = c(0, 60)) +
  matched_legend_theme +
  theme(
    plot.margin = margin(t = 2, r = 5, b = 0, l = 5),
    axis.title.x = element_text(margin = margin(t = 1))
  )


left_panels <- p_symdensity_final / p_inoc_symdensity +
  plot_layout(heights = c(1, 1))

final_fig4 <- wrap_plots(
  left_panels,
  image_panel_c8,
  ncol = 2,
  widths = c(1.60, 1.00)
) +
  plot_annotation(
    tag_levels = "A",
    theme = theme(
      text = element_text(family = "sans"),
      plot.tag = element_text(size = 16, face = "bold"),
      plot.tag.position = c(0.01, 0.99)
    )
  )

final_fig4


ggsave(
  filename = "Fig4.png",
  plot = final_fig4,
  path = "~/Documents/Github/heating_lacerates_final/figs/",
  device = "png",
  #  width = 7.2,
  #  height = 4.2,
  width = 10,
  height = 6.75,
  units = "in",
  dpi = 600,
## compression  "lzw",
  bg = "white"
)

ggsave(
  filename = "Fig4.pdf",
  plot = final_fig4,
  path = "~/Documents/Github/heating_lacerates_final/figs/",
  device = pdf,
  #  width = 7.2,
  #  height = 4.2,
  width = 15,
  height = 6.5,
  units = "in",
  bg = "white"
)


left_panels









# Add significance letters to separate plot objects

add_letters <- function(p, data, letters_df, letter_color) {
  
  letter_positions <- data %>%
    group_by(day, treatment) %>%
    summarise(
      ymax = max(calculation, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      day = as.character(day),
      treatment = as.character(treatment),
      x = match(day, levels(data$day)) +
        ifelse(treatment == levels(data$treatment)[1], -0.175, 0.175)
    )
  
  letters_df <- letters_df %>%
    mutate(day = as.character(day)) %>%
    left_join(letter_positions, by = c("day", "treatment"))
  
  p +
    geom_text(
      data = letters_df,
      aes(x = x, y = ymax + 2, label = letter),
      inherit.aes = FALSE,
      color = letter_color,
      size = 3.5,
      fontface = "bold"
    )
}


# Generate Tukey letters
make_tukey_letters <- function(tukey_df, treatment_25, treatment_32) {
  
  bind_rows(
    tukey_df %>%
      mutate(treatment = treatment_25,
             letter = "a"),
    
    tukey_df %>%
      mutate(treatment = treatment_32,
             letter = ifelse(p.value < 0.05, "b", "a"))
  ) %>%
    select(day, treatment, letter)
}


# Generate Dunnett letters
make_dunnett_letters <- function(dunnett_df, treatment_name, baseline) {
  
  dunnett_df %>%
    mutate(
      day = sub("day([0-9]+) - day[0-9]+", "\\1", contrast),
      treatment = treatment_name,
      letter = ifelse(p.value < 0.05, "b", "a")
    ) %>%
    select(day, treatment, letter) %>%
    bind_rows(
      tibble(day = baseline,
             treatment = treatment_name,
             letter = "a")
    )
}


# 1) Tukey: Temperature comparisons (green)

sym_tukey_letters <- make_tukey_letters(
  tukey_symdensity_df, "Sym-Control", "Sym-HS"
)

inoc_tukey_letters <- make_tukey_letters(
  tukey_inoc_df, "inoc-25C", "inoc-32C"
)

p_sym_tukey <- add_letters(
  p_symdensity_final, symdensity_stats,
  sym_tukey_letters, "#228B22"
)

p_inoc_tukey <- add_letters(
  p_inoc_symdensity, inoc_wellmeans,
  inoc_tukey_letters, "#228B22"
)

left_panels_tukey <- p_sym_tukey / p_inoc_tukey +
  plot_layout(heights = c(1, 1))


# 2) Dunnett: Temporal comparisons at 25°C (blue)

sym_dunnett_25_letters <- make_dunnett_letters(
  dunnett_symdensity_25_df, "Sym-Control", "0"
)

inoc_dunnett_25_letters <- make_dunnett_letters(
  dunnett_inoc_25_df, "inoc-25C", "7"
)

p_sym_dunnett_25 <- add_letters(
  p_symdensity_final, symdensity_stats,
  sym_dunnett_25_letters, "#3B6FB6"
)

p_inoc_dunnett_25 <- add_letters(
  p_inoc_symdensity, inoc_wellmeans,
  inoc_dunnett_25_letters, "#3B6FB6"
)

left_panels_dunnett_25 <- p_sym_dunnett_25 / p_inoc_dunnett_25 +
  plot_layout(heights = c(1, 1))


# 3) Dunnett: Temporal comparisons at 32°C (red)

sym_dunnett_32_letters <- make_dunnett_letters(
  dunnett_symdensity_32_df, "Sym-HS", "0"
)

inoc_dunnett_32_letters <- make_dunnett_letters(
  dunnett_inoc_32_df, "inoc-32C", "7"
)

p_sym_dunnett_32 <- add_letters(
  p_symdensity_final, symdensity_stats,
  sym_dunnett_32_letters, "#E64B35"
)

p_inoc_dunnett_32 <- add_letters(
  p_inoc_symdensity, inoc_wellmeans,
  inoc_dunnett_32_letters, "#E64B35"
)

left_panels_dunnett_32 <- p_sym_dunnett_32 / p_inoc_dunnett_32 +
  plot_layout(heights = c(1, 1))


# View the three separate objects

left_panels_tukey

left_panels_dunnett_25

left_panels_dunnett_32