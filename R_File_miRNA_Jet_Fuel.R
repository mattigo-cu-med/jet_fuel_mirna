# ============================================================
# miRNA Analysis: Jet Fuel Exposed vs. Unexposed
# ============================================================

# ---- 1. Load packages ----
library(tidyverse)
library(gtsummary)
library(huxtable)
library(ggrepel)
library(tidytext)
library(randomForest)
library(vip)
library(colorRamp2)
library(ComplexHeatmap)

theme_set(theme_bw())

# ============================================================
# Data Note
# The data underlying this article cannot be shared publicly due to 
# institutional regulations and restrictions. The data will be shared on 
# reasonable request to both 
# usn.point-loma.navhlthrschcensan.mbx.nhrc-millennium-cohort-pi@health.mil 
# and dha.ncr.health-surv.mbx.afhs-ea-reports@health.mil.
# ============================================================

# Set paths to be changed by user
#recommend download Excel Workbook and save each worksheet as .txt file
data_dir <-  "INSERT YOUR DIRECTORY HERE "
setwd(data_dir)

# ============================================================
# All Summary
# This data in this section is available through processes outlined in Data Note
# ============================================================

# Load main analytic dataset 
final_data <- read.delim(file.path(data_dir, "Final_Text_Dataset.txt"))

# Create demographic/clinical summary table
summary_vars <- c(
  "service_cat", "sex_cat", "rceth_cat", "educ_cat", "smk_cat",
  "age", "bmi", "serum_days", "yr_tot", "yr_occ", "yot", "los", "numdep"
)

all_data_summary <-
  final_data |>
  tbl_summary(
    by = status_cat,
    include = all_of(summary_vars)
  ) |>
  add_p(
    pvalue_fun = label_style_pvalue(digits = 2),
    test = all_continuous() ~ "t.test"
  ) |>
  modify_spanning_header(c("stat_1", "stat_2") ~ "**Exposure Status**") |>
  add_overall() |>
  add_n() |>
  bold_labels()

all_data_summary

as_hux_xlsx(
  all_data_summary,
  file = "summary_table_all_miRNA.xlsx"
)

# Correlation between total military years and occupational years
cor.test(
  ~ yr_tot + yr_occ,
  data = final_data,
  use = "complete.obs"
)

# ============================================================
# Volcano Plot: All Participants
#This data is available in an Excel worksheet on github
# ============================================================

exposed_control_all <- read.csv(file.path(data_dir, "Exposed_Control_All.csv"))

all_volcano <- make_volcano_plot(
  data = exposed_control_all,
  id_col = "Name",
  logfc_col = "Log..fold.change",
  fdr_col = "FDR.p.value",
  y_limits = c(0, 7),
  plot_title = "All Participants"
)

all_volcano

ggsave("All_Volcano_Fig.pdf", all_volcano, width = 10, height = 6, dpi = 300)
ggsave("All_Volcano_Fig.svg", all_volcano, width = 10, height = 6, dpi = 300)

# ============================================================
# Navy Cohort Summary
# This data in this section is available through processes outlined in Data Note
# ============================================================
navy_data <- read.csv(file.path(data_dir, "Final_Dataset_Navy_Only.csv"))

navy_summary <-
  navy_data |>
  tbl_summary(
    by = status_cat,
    include = c(
      sex_cat, rceth_cat, educ_cat, smk_cat,
      age, bmi, serum_days, yr_tot, yr_occ, yot, los, numdep
    )
  ) |>
  add_p(pvalue_fun = label_style_pvalue(digits = 2)) |>
  modify_spanning_header(c("stat_1", "stat_2") ~ "**Exposure Status**") |>
  add_overall() |>
  add_n() |>
  bold_labels()

navy_summary

as_hux_xlsx(
  navy_summary,
  file = "summary_table_navy_miRNA.xlsx"
)

# ---- Deployment summary by exposure status ----
navy_data |>
  group_by(status_cat) |>
  summarise(
    mean_numdep = mean(numdep, na.rm = TRUE),
    q25_numdep = quantile(numdep, 0.25, na.rm = TRUE),
    q75_numdep = quantile(numdep, 0.75, na.rm = TRUE),
    .groups = "drop"
  )

wilcox.test(numdep ~ status_cat, data = navy_data)

# ============================================================
# Volcano Plot: Navy
#This data is available in an Excel worksheet on github
# ============================================================
exposed_control_navy <- read.delim(
  file.path(data_dir, "Exposed vs. Control.Navy.txt")
)

navy_volcano <- make_volcano_plot(
  data = exposed_control_navy,
  id_col = "ID",
  logfc_col = "Log2FC",
  fdr_col = "FDR.p.value",
  y_limits = c(0, 4),
  plot_title = "Navy Participants"
)

navy_volcano

ggsave("Navy_Volcano_Fig.pdf", navy_volcano, width = 10, height = 6, dpi = 300)
ggsave("Navy_Volcano_Fig.svg", navy_volcano, width = 10, height = 6, dpi = 300)

# ============================================================
# Air Force Cohort Summary
# This data in this section is available through processes outlined in Data Note
# ============================================================

AF_data <- read.csv(file.path(data_dir, "Final_Dataset_AF_Only.csv"))

AF_summary <-
  AF_data |>
  tbl_summary(
    by = status_cat,
    include = c(
      sex_cat, rceth_cat, educ_cat, smk_cat,
      age, bmi, serum_days, yr_tot, yr_occ, yot, los, numdep
    )
  ) |>
  add_p(pvalue_fun = label_style_pvalue(digits = 2)) |>
  modify_spanning_header(c("stat_1", "stat_2") ~ "**Exposure Status**") |>
  add_overall() |>
  add_n() |>
  bold_labels()

AF_summary

as_hux_xlsx(
  AF_summary,
  file = "summary_table_AF_miRNA.xlsx"
)

# ---- Deployment summary by exposure status ----
AF_data |>
  group_by(status_cat) |>
  summarise(
    mean_numdep = mean(numdep, na.rm = TRUE),
    q25_numdep = quantile(numdep, 0.25, na.rm = TRUE),
    q75_numdep = quantile(numdep, 0.75, na.rm = TRUE),
    .groups = "drop"
  )

wilcox.test(numdep ~ status_cat, data = AF_data)

# ============================================================
# Volcano Plot: Air Force
#This data is available in an Excel worksheet on github
# ============================================================

exposed_control_AF <- read.delim(
  file.path(data_dir, "Exposed vs. Control.AF.txt")
)

AF_volcano <- make_volcano_plot(
  data = exposed_control_AF,
  id_col = "Name",
  logfc_col = "Log2FC",
  fdr_col = "FDR.p.value",
  y_limits = c(0, 4),
  plot_title = "AF Participants"
)

AF_volcano

ggsave("AF_Volcano_Fig.pdf", navy_volcano, width = 10, height = 6, dpi = 300)
ggsave("AF_Volcano_Fig.svg", navy_volcano, width = 10, height = 6, dpi = 300)

# ============================================================
# Dot plot: miRNA direction and significance by group
#This data is available in an Excel worksheet on github
# ============================================================

Sex_Race_miRNA_Significant <- read.delim("~/Desktop/MIRECC/Data/miRNA/Final_Dataset/Sex_Race_LFC_Significance_LFC_Over_1.5.txt")

Sex_Race_miRNA_Significant <- Sex_Race_miRNA_Significant %>%
  mutate(
    signed_log2FC = case_when(
      Direction == "Up" ~ abs(log2FC),
      Direction == "Down" ~ -abs(log2FC),
      TRUE ~ log2FC
    ),
    neg_log10_p = -log10(p_value)
  )

Sex_Race_Dotplot <- ggplot(Sex_Race_miRNA_Significant, aes(
  x = Group,
  y = Name,
  size = neg_log10_p,
  color = signed_log2FC
)) +
  geom_point(alpha = 0.85) +
  facet_wrap(~ Branch, scales = "free_x") +
  scale_color_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0,
    name = "log2FC"
  ) +
  scale_size_continuous(name = "-log10 p-value") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text = element_text(face = "bold"),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  ) +
  labs(
    title = "Significant miRNA Differences by Sex/Race Group and Branch",
    x = "Sex/Race Group",
    y = "miRNA"
  )

Sex_Race_Dotplot 
ggsave("Sex_Race_Dotplot.pdf", Sex_Race_Dotplot, width = 10, height = 6, dpi = 300)
ggsave("Sex_Race_Dotplot.svg", Sex_Race_Dotplot, width = 10, height = 6, dpi = 300)

