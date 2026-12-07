# Culturable microbial load in nectar.
# Growth scores averaged per sample, pairwise Wilcoxon rank-sum tests between access
# treatments within each cultivar, and comparison of cultivars under no access.
# Produces Figure 4C and Table S5.
#
# Input file, in data/culturability/:
#   Data_isolates.csv  semicolon-separated, one row per plate (sample x culture medium),
#                      with columns Genotype (CELESTO, IDILLIC), Trial, Sample_Name,
#                      Modality (No_Visitors, All_Visitors, Day_Visitors, Night_Visitors)
#                      and Counts (growth score, 0 to 4)

library(dplyr)
library(ggplot2)
library(ggtext)
library(multcompView)

dir.create("output", showWarnings = FALSE)


# --- Import data -----------------------------------------------------------------

plates <- read.csv2("data/culturability/Data_isolates.csv", header = TRUE) %>%
  mutate(Modality = factor(Modality,
                           levels = c("No_Visitors", "All_Visitors", "Day_Visitors", "Night_Visitors"),
                           labels = c("No access", "Continuous access", "Daytime access", "Nighttime access")))


# --- Growth score per sample --------------------------------------------------------
# Growth scores are averaged over the four culture media of each sample, then
# summarised per cultivar and treatment.

samples <- plates %>%
  group_by(Genotype, Modality, Sample_Name, Trial) %>%
  summarise(score = mean(Counts, na.rm = TRUE), .groups = "drop")

groups <- samples %>%
  group_by(Genotype, Modality) %>%
  summarise(n = n(), mean_score = mean(score), sd_score = sd(score),
            se_score = sd_score / sqrt(n), max_score = max(score), .groups = "drop")
groups


# --- Pairwise Wilcoxon tests (Table S5) ----------------------------------------------
# Treatments are compared two by two within each cultivar (Wilcoxon rank-sum tests on
# per-sample scores), with Benjamini-Hochberg correction across the six pairs.

pairwise_wilcox <- function(d) {
  pairs <- combn(levels(d$Modality), 2)
  p <- apply(pairs, 2, function(x) {
    wilcox.test(d$score[d$Modality == x[1]], d$score[d$Modality == x[2]], exact = FALSE)$p.value
  })
  data.frame(Comparison_1 = pairs[1, ], Comparison_2 = pairs[2, ], p = p, q = p.adjust(p, "BH"))
}

celesto <- filter(samples, Genotype == "CELESTO")
idillic <- filter(samples, Genotype == "IDILLIC")

tests <- rbind(data.frame(Genotype = "CELESTO", pairwise_wilcox(celesto)),
               data.frame(Genotype = "IDILLIC", pairwise_wilcox(idillic)))

group_info <- groups %>%
  mutate(mean_sd = sprintf("%.2f \u00b1 %.2f", mean_score, sd_score)) %>%
  select(Genotype, Modality, n, mean_sd)

table_s5 <- tests %>%
  left_join(rename(group_info, Comparison_1 = Modality, n1 = n, Mean_1 = mean_sd),
            by = c("Genotype", "Comparison_1")) %>%
  left_join(rename(group_info, Comparison_2 = Modality, n2 = n, Mean_2 = mean_sd),
            by = c("Genotype", "Comparison_2")) %>%
  transmute(Genotype, Comparison_1, n1, Mean_1, Comparison_2, n2, Mean_2,
            `P-value` = round(p, 3), `q-value` = round(q, 3))
table_s5
write.csv(table_s5, "output/Table_S5_culturability.csv", row.names = FALSE)


# --- Cultivars under no access --------------------------------------------------------
# Growth scores of Celesto and Idillic compared under no access (Wilcoxon rank-sum test).

no_access <- filter(samples, Modality == "No access")
wilcox.test(score ~ Genotype, data = no_access, exact = FALSE)


# --- Figure 4C ------------------------------------------------------------------------
# Mean growth score (+/- SE) per cultivar and treatment, with per-sample scores. Letters
# come from the pairwise tests: treatments sharing a letter do not differ (q >= 0.05).
# Points are jittered with a fixed seed.

letter_groups <- function(cultivar) {
  res <- filter(tests, Genotype == cultivar)
  l <- multcompLetters(setNames(res$q, paste(res$Comparison_1, res$Comparison_2, sep = "-")),
                       threshold = 0.05)$Letters
  data.frame(Genotype = cultivar, Modality = names(l), letter = l)
}

cld <- rbind(letter_groups("CELESTO"), letter_groups("IDILLIC")) %>%
  left_join(groups, by = c("Genotype", "Modality")) %>%
  group_by(Genotype) %>%
  mutate(y_pos = pmax(mean_score + se_score, max_score) + 0.08 * max(max_score)) %>%
  ungroup()

treatment_colours <- c("No access" = "#000000", "Continuous access" = "#CC79A7",
                       "Daytime access" = "#F5C400", "Nighttime access" = "#0072B2")

set.seed(64121)
figure_4c <- ggplot(groups, aes(Modality, mean_score, fill = Modality)) +
  geom_col(width = 0.68, alpha = 0.85, colour = "black", linewidth = 0.4) +
  geom_errorbar(aes(ymin = pmax(mean_score - se_score, 0), ymax = mean_score + se_score),
                width = 0.18, linewidth = 0.8) +
  geom_jitter(data = samples, aes(Modality, score), width = 0.08, size = 2.5, alpha = 0.9,
              shape = 21, fill = "white", colour = "black", stroke = 0.5, inherit.aes = FALSE) +
  geom_text(data = cld, aes(Modality, y_pos, label = letter), vjust = -0.4, size = 10,
            inherit.aes = FALSE) +
  scale_fill_manual(values = treatment_colours) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2))) +
  facet_wrap(~ Genotype) +
  labs(x = NULL, y = "Growth score per plate") +
  theme_bw(base_size = 35) +
  theme(axis.text.x = element_text(size = 16, angle = 45, hjust = 1, vjust = 1),
        axis.text.y = element_text(size = 30),
        strip.text.x = element_markdown(size = 26, face = "bold"),
        strip.background = element_rect(fill = "grey90"),
        strip.clip = "off",
        panel.border = element_rect(colour = "black", linewidth = 0.8),
        axis.line = element_line(linewidth = 0.7),
        axis.ticks = element_line(linewidth = 0.7),
        plot.margin = margin(t = 4, r = 4, b = 15, l = 4, unit = "mm"),
        panel.spacing.x = unit(15, "mm"))
figure_4c