# Nectar traits of the Celesto and Idillic cultivars.
# Nectar volume, sugar mass and sugar concentration per floret, and sugar composition
# (sucrose and hexoses).
# Produces Figure 1B.
#
# Input files, in data/nectar_traits/:
#   Nectar_volume.tsv  tab-separated, one row per capillary (one floret), with columns
#                      Cultivar (CELESTO, IDILLIC), Sowing (April, June), Sample_Name
#                      (plant), Volume_Nectar_ul, Mass_Sugar_ug and
#                      Sugar_Concentration_Brix (back-calculated for undiluted nectar)
#   Data_Comp.xlsx     one row per technical replicate of the enzymatic assay, with
#                      columns Sample (plant), Genotype, Sucrose, Fructose and Glucose (g/L)

library(dplyr)
library(tidyr)
library(readxl)
library(ggplot2)


# --- Import data -----------------------------------------------------------------

nectar <- read.delim("data/nectar_traits/Nectar_volume.tsv", header = TRUE, sep = "\t", dec = ".",
                     na.strings = c("", "NA"), stringsAsFactors = FALSE) %>%
  mutate(across(c(Volume_Nectar_ul, Mass_Sugar_ug, Sugar_Concentration_Brix), as.numeric))

composition <- read_xlsx("data/nectar_traits/Data_Comp.xlsx")


# --- Nectar volume, sugar mass and sugar concentration ------------------------------
# Values are averaged per plant over the sampled florets. Cultivars, then sowings, are
# compared with Wilcoxon rank-sum tests. Means and SD per cultivar.

plants <- nectar %>%
  group_by(Cultivar, Sowing, Sample_Name) %>%
  summarise(volume = mean(Volume_Nectar_ul, na.rm = TRUE),
            sugar_mass = mean(Mass_Sugar_ug, na.rm = TRUE),
            brix = mean(Sugar_Concentration_Brix, na.rm = TRUE),
            .groups = "drop")

wilcox.test(volume ~ Cultivar, data = plants, exact = FALSE)
wilcox.test(sugar_mass ~ Cultivar, data = plants, exact = FALSE)
wilcox.test(brix ~ Cultivar, data = plants, exact = FALSE)

wilcox.test(volume ~ Sowing, data = plants, exact = FALSE)
wilcox.test(sugar_mass ~ Sowing, data = plants, exact = FALSE)

plants %>%
  group_by(Cultivar) %>%
  summarise(n = n(),
            mean_volume = mean(volume), sd_volume = sd(volume),
            mean_sugar_mass = mean(sugar_mass), sd_sugar_mass = sd(sugar_mass),
            mean_brix = mean(brix), sd_brix = sd(brix))


# --- Figure 1B, nectar volume and sugar mass ----------------------------------------------
# One point per plant, shape by sowing date. Points are jittered with a fixed seed.

traits_long <- plants %>%
  pivot_longer(c(volume, sugar_mass), names_to = "Trait", values_to = "Value") %>%
  mutate(Trait = factor(Trait, levels = c("volume", "sugar_mass"),
                        labels = c("Nectar volume (\u00b5L/floret)", "Sugar mass (\u00b5g/floret)")))

set.seed(64121)
figure_1b_traits <- ggplot(traits_long, aes(Cultivar, Value)) +
  geom_boxplot(aes(fill = Cultivar), width = 0.6, linewidth = 0.6, colour = "black",
               outlier.shape = NA, alpha = 0.7) +
  geom_jitter(aes(shape = Sowing), colour = "black", width = 0.15, size = 5, alpha = 0.9) +
  facet_wrap(~ Trait, nrow = 2, scales = "free_y", strip.position = "top") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.30))) +
  scale_fill_manual(values = c(CELESTO = "grey70", IDILLIC = "grey30"), guide = "none") +
  scale_shape_manual(values = c(April = 16, June = 17), name = "Sowing") +
  labs(x = NULL, y = NULL) +
  theme_classic() +
  theme(axis.title = element_text(size = 36),
        axis.text.x = element_text(size = 34),
        axis.text.y = element_text(size = 34),
        strip.text = element_text(size = 36, face = "bold"),
        strip.placement = "outside",
        panel.border = element_rect(colour = "black", linewidth = 0.8),
        axis.line = element_line(linewidth = 0.7),
        axis.ticks = element_line(linewidth = 0.7),
        plot.margin = unit(rep(4, 4), "mm"),
        legend.title = element_text(size = 34),
        legend.text = element_text(size = 30),
        legend.key.size = unit(2, "cm"))
figure_1b_traits


# --- Sugar composition --------------------------------------------------------------------
# Negative concentrations (readings near the detection limit) are set to zero. For each
# technical replicate, sucrose and hexoses (glucose + fructose) are expressed as a
# percentage of total sugars, then averaged per plant. Means and SD per cultivar. Hexose
# percentages are compared between cultivars with a Kruskal-Wallis test.

composition_plants <- composition %>%
  mutate(across(c(Sucrose, Fructose, Glucose), ~ pmax(.x, 0)),
         Total = Sucrose + Fructose + Glucose) %>%
  filter(Total > 0) %>%
  group_by(Sample, Genotype) %>%
  summarise(Sucrose = mean(100 * Sucrose / Total),
            Hexose = mean(100 * (Glucose + Fructose) / Total),
            .groups = "drop")

composition_long <- composition_plants %>%
  pivot_longer(c(Sucrose, Hexose), names_to = "Sugar", values_to = "Percent") %>%
  mutate(Sugar = factor(Sugar, levels = c("Sucrose", "Hexose")))

composition_means <- composition_long %>%
  group_by(Genotype, Sugar) %>%
  summarise(n = n(), mean = mean(Percent), sd = sd(Percent), .groups = "drop")
composition_means

kruskal.test(Hexose ~ Genotype, data = composition_plants)


# --- Figure 1B, sugar composition ------------------------------------------------------------
# Mean percentage of sucrose and hexoses per cultivar, with one point per plant. Points
# are jittered with a fixed seed.

set.seed(64121)
figure_1b_composition <- ggplot(composition_means, aes(Genotype, mean, fill = Sugar)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_point(data = composition_long, aes(Genotype, Percent, group = Sugar),
             position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.8),
             shape = 21, size = 4, fill = "white", colour = "black", inherit.aes = FALSE) +
  scale_fill_grey(start = 0.2, end = 0.8) +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.24))) +
  labs(x = NULL, y = "Relative sugar proportion (%)", fill = "Sugar") +
  theme_bw(base_size = 35) +
  theme(axis.title = element_text(size = 36),
        axis.text.x = element_text(size = 34),
        axis.text.y = element_text(size = 34),
        legend.title = element_text(size = 35),
        legend.text = element_text(size = 34),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.8),
        axis.line = element_line(linewidth = 0.7),
        axis.ticks = element_line(linewidth = 0.7),
        plot.margin = margin(4, 4, 4, 4, "mm"))
figure_1b_composition