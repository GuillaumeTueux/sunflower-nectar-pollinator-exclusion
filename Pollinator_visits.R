# Visitor activity from camera-trap detections.
# Cleaning of detections, day/night windows for the continuous-access treatment,
# per-plant visitor activity, comparison of continuous access with the single-window
# treatments, Figure 2 and the camera columns of Table S2.
# Also writes plant_means.csv, used by Its_microbiome_analysis.R.
#
# Input files, in data/visits/:
#   results_predpolli_V092025.csv  semicolon-separated, one row per photo, with columns
#                                  plant_id, capture_date, image_name and the detections
#                                  per class of the PolliCrop model (model 09-25):
#                                  predpolli_3cls_v_09_25_Bee, _Bumblebee, _Moth_Butterfly
#   metadata2024.xlsx, metadata2025.xlsx  one row per plant, with columns PLANT_ID,
#                                  Genotype (CELESTO, IDILLIC) and Modality (All_Visitors,
#                                  Day_Visitors, Night_Visitors)

library(dplyr)
library(tidyr)
library(readxl)
library(lubridate)
library(ggplot2)
library(ggtext)
library(patchwork)

dir.create("output", showWarnings = FALSE)


# --- Import data -----------------------------------------------------------------

detections <- read.csv("data/visits/results_predpolli_V092025.csv", header = TRUE, sep = ";")

metadata <- bind_rows(read_excel("data/visits/metadata2024.xlsx", sheet = 1),
                      read_excel("data/visits/metadata2025.xlsx", sheet = 1))


# --- Cleaning ----------------------------------------------------------------------
# Photos with an artefactual camera date (years 2000 and 2016) are removed, as are six
# plants with camera malfunction (flash failure, wrong date stamp or misalignment).
# When the capture date is missing, it is taken from the image file name.

plants_to_remove <- c("24MO11.0604.14", "25ZM05.10.3.06", "25ZM05.10.3.17",
                      "25ZM05.11.4.02", "25ZM05.11.5.09", "25ZM05.11.6.02")

data <- detections %>%
  mutate(capture_date = as.POSIXct(capture_date, format = "%Y-%m-%d %H:%M:%S", tz = "Europe/Paris")) %>%
  filter(!year(as.Date(capture_date)) %in% c(2000, 2016),
         !plant_id %in% plants_to_remove) %>%
  left_join(select(metadata, PLANT_ID, Genotype, Modality), by = c("plant_id" = "PLANT_ID")) %>%
  rename(PLANT_ID = plant_id,
         Bee = predpolli_3cls_v_09_25_Bee,
         Bumblebee = predpolli_3cls_v_09_25_Bumblebee,
         Moth = predpolli_3cls_v_09_25_Moth_Butterfly) %>%
  mutate(capture_dt = if_else(
    is.na(capture_date),
    as.POSIXct(sub(".*_([0-9]{4}-[0-9]{2}-[0-9]{2}-[0-9]{2}-[0-9]{2}-[0-9]{2}).*", "\\1", image_name),
               format = "%Y-%m-%d-%H-%M-%S", tz = "Europe/Paris"),
    capture_date))


# --- Day and night windows ------------------------------------------------------------
# For continuous-access plants, photos taken before 22:00 on the first day are assigned
# to the day window and later photos to the night window, as for the daytime and
# nighttime treatments.

anchors <- data %>%
  filter(Modality == "All_Visitors") %>%
  group_by(PLANT_ID) %>%
  summarise(cutoff_night = as.POSIXct(paste(as.Date(min(capture_dt)), "22:00:00"),
                                      format = "%Y-%m-%d %H:%M:%S", tz = "Europe/Paris"))

data <- data %>%
  left_join(anchors, by = "PLANT_ID") %>%
  mutate(period = if_else(Modality == "All_Visitors",
                          if_else(capture_dt < cutoff_night, "day", "night"),
                          NA_character_))


# --- Visitor activity per plant -------------------------------------------------------
# Mean number of detections per photo for each plant and insect category. For
# continuous-access plants, bees and bumblebees are averaged over the day window and
# moths over the night window. Means per cultivar and treatment are then listed.

plant_means <- data %>%
  group_by(PLANT_ID, Genotype, Modality) %>%
  summarise(mean_bee = mean(Bee[Modality != "All_Visitors" | period == "day"]),
            mean_bumblebee = mean(Bumblebee[Modality != "All_Visitors" | period == "day"]),
            mean_moth = mean(Moth[Modality != "All_Visitors" | period == "night"]),
            .groups = "drop")
write.csv(plant_means, "output/plant_means.csv", row.names = FALSE)

plant_means %>%
  group_by(Genotype, Modality) %>%
  summarise(n = n(), mean_bee = mean(mean_bee), mean_bumblebee = mean(mean_bumblebee),
            mean_moth = mean(mean_moth), .groups = "drop") %>%
  arrange(Modality, Genotype)


# --- Continuous access vs single-window treatments ---------------------------------------
# Within each cultivar, diurnal activity (bees, bumblebees) of continuous-access plants is
# compared with daytime access, and nocturnal activity (moths) with nighttime access
# (Wilcoxon rank-sum tests, Benjamini-Hochberg correction across the six tests).

compare_with_continuous <- function(guild, treatment, cultivar) {
  d <- filter(plant_means, Genotype == cultivar, Modality %in% c("All_Visitors", treatment))
  test <- wilcox.test(d[[guild]] ~ d$Modality)
  data.frame(Genotype = cultivar, Guild = guild, Comparison = paste("All_Visitors vs", treatment),
             W = unname(test$statistic), p_value = test$p.value)
}

bind_rows(compare_with_continuous("mean_bee", "Day_Visitors", "CELESTO"),
          compare_with_continuous("mean_bee", "Day_Visitors", "IDILLIC"),
          compare_with_continuous("mean_bumblebee", "Day_Visitors", "CELESTO"),
          compare_with_continuous("mean_bumblebee", "Day_Visitors", "IDILLIC"),
          compare_with_continuous("mean_moth", "Night_Visitors", "CELESTO"),
          compare_with_continuous("mean_moth", "Night_Visitors", "IDILLIC")) %>%
  mutate(q_value = p.adjust(p_value, method = "BH"))


# --- Figure 2 ------------------------------------------------------------------------
# Visitor activity per plant, by treatment, one panel per cultivar and one row per insect
# category. The y axis of each category is the same for both cultivars. Points are
# jittered horizontally with a fixed seed.

plant_long <- plant_means %>%
  pivot_longer(c(mean_bee, mean_bumblebee, mean_moth),
               names_to = "Pollinator", values_to = "mean_per_photo")

y_max <- plant_long %>%
  group_by(Pollinator) %>%
  summarise(mean_per_photo = max(mean_per_photo, na.rm = TRUE), .groups = "drop") %>%
  mutate(Modality = "Day_Visitors")

plot_cultivar <- function(cultivar) {
  ggplot(filter(plant_long, Genotype == cultivar), aes(Modality, mean_per_photo, fill = Modality)) +
    geom_boxplot(outlier.shape = NA, width = 0.65) +
    geom_jitter(width = 0.15, height = 0, size = 1.5, colour = "black") +
    geom_blank(data = y_max, aes(Modality, mean_per_photo), inherit.aes = FALSE) +
    expand_limits(y = 0) +
    facet_grid(Pollinator ~ ., scales = "free_y",
               labeller = labeller(Pollinator = c(mean_bee = "<b>Non-<i>Bombus</i> bee</b>",
                                                  mean_bumblebee = "<b>Bumblebee</b>",
                                                  mean_moth = "<b>Moth</b>"))) +
    scale_fill_manual(values = c(Day_Visitors = "#F5C400", Night_Visitors = "#0072B2",
                                 All_Visitors = "#CC79A7")) +
    scale_x_discrete(labels = c(Day_Visitors = "Daytime access", Night_Visitors = "Nighttime access",
                                All_Visitors = "Continuous access")) +
    labs(x = NULL, y = "Detections per photo", title = cultivar) +
    theme_bw() +
    theme(legend.position = "none",
          strip.background = element_rect(fill = "grey90"),
          strip.text.y = element_markdown(size = 22, angle = -90),
          axis.title = element_text(size = 36),
          axis.text.x = element_text(size = 25),
          axis.text.y = element_text(size = 25),
          plot.title = element_text(size = 32, face = "bold", hjust = 0),
          panel.border = element_rect(colour = "black", linewidth = 0.8),
          axis.line = element_line(linewidth = 0.7),
          axis.ticks = element_line(linewidth = 0.7),
          plot.margin = unit(rep(4, 4), "mm"))
}

set.seed(64121)
figure_2 <- plot_cultivar("CELESTO") / plot_cultivar("IDILLIC")
figure_2

ggsave("output/Figure_2.png", figure_2, width = 14, height = 20, units = "in", dpi = 300)


# --- Table S2, camera columns ------------------------------------------------------------
# Per cultivar, treatment and trial: number of plants with camera data, total photos,
# total detections per insect category, and photos in the day and night windows
# (continuous access only).

table_s2 <- data %>%
  mutate(Trial = substr(PLANT_ID, 1, 6)) %>%
  group_by(Genotype, Modality, Trial) %>%
  summarise(n_plants = n_distinct(PLANT_ID),
            total_photos = n(),
            total_bee = sum(Bee),
            total_bumblebee = sum(Bumblebee),
            total_moth = sum(Moth),
            total_photos_day = sum(period == "day", na.rm = TRUE),
            total_photos_night = sum(period == "night", na.rm = TRUE),
            .groups = "drop") %>%
  arrange(Genotype, Modality, Trial)
table_s2
write.csv(table_s2, "output/Table_S2_camera.csv", row.names = FALSE)