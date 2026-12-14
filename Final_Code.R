##***************************
## Assignment_03 
##
## Question: Do encapsulated and non-encapsulated Trichinella species differ in how many transposable elements (TEs) they have, relative age, and their DNA sequence composition?
##
## Group07: Hasan, Rachel, Behnam, and Amin
##
## Section 01 written by: Hasan
## Section 02 written by: Rachel
## Section 03 written by: Behnam
##
## 2026-12-12
##***************************

## Packages used ----
rm(list = ls())
library(tidyverse)
conflicted::conflicts_prefer(dplyr::filter())
library(Biostrings)
library(randomForest)
library(viridis)
library(dbplyr)
conflicted::conflicts_prefer(dplyr::slice())
theme_set(theme_light())

# Define function of %notin%
`%notin%` = function(x, y) !(x %in% y)

## ___________Section 01: clean, combine and count (Hasan's Section) -----

## Which rows are real TEs? -----
ls_non_te = c( "Simple_repeat",
               "Low_complexity", "Satellite",
               "rRNA", "snRNA", "ARTEFACT",
               "Unknown")
ls_non_te
# list from the k-mer class script: repeats that are not transposable elements

## Cleaning function -----
fn_clean_te = function(file_path) {
  df_clean = read_csv(file_path, show_col_types = FALSE) |> 
    filter(matching_class %notin% ls_non_te) |> 
    # keep only the real TEs
    mutate(te_class = if_else(str_detect(matching_class, "^DNA|^RC"),
                              "DNA transposon", "Retrotransposon"),
           .after = matching_class) |> 
    # ^ means "starts with"; RC/Helitron is a DNA transposon (rolling circle)
    select(qry_id, perc_div, qry_width, repeat_id,
           matching_class, te_class, nucl_seq)
  return(df_clean)
}

# test the function on one file first
fn_clean_te("data/GCA_001447595.1.csv")
#==> 1037 TE rows instead of 41526 rows

## Run the function on all 12 files -----
ls_te_files = list.files("data", pattern = "^GCA.*csv$", full.names = TRUE)
ls_te_files
# pattern keeps only the 12 TE files (starts with GCA, ends with csv)

names(ls_te_files) = ls_te_files |> 
  basename() |> 
  str_remove(".csv")
ls_te_files
# the names become the accession, e.g. GCA_001447595.1

df_te = ls_te_files |> 
  map(fn_clean_te) |> 
  list_rbind(names_to = "Assembly_Accession")
df_te

df_te |> 
  count(Assembly_Accession)
#==> 12 species, each with 913 to 1319 TEs (13390 TEs in total)

## Add species names and group -----
df_genotypes = read_csv("data/2026-10-19_trich_genotypes.csv")
df_genotypes

ls_non_encapsulated = c("T4", "T10", "T11")
# T. pseudospiralis, T. papuae, T. zimbabwensis

df_te = df_te |> 
  left_join(select(df_genotypes, Taxon, Genotype, Assembly_Accession),
            by = "Assembly_Accession") |> 
  mutate(group = if_else(Genotype %in% ls_non_encapsulated,
                         "Non-encapsulated", "Encapsulated"),
         .after = Assembly_Accession)
df_te

df_te |> 
  count(Taxon, Genotype, group)
#==> 9 encapsulated and 3 non-encapsulated species

sum(is.na(df_te$group))
#==> 0, every row has a group

write_csv(df_te, "output/df_te_clean.csv")
# saved so Sections 2 and 3 can start from the clean table

## Summary table -----
df_te_summary = df_te |> 
  group_by(Taxon, Genotype, group, te_class) |> 
  summarise(n_copies = n(),
            total_bp = sum(qry_width),
            median_div = median(perc_div),
            .groups = "drop")
df_te_summary

df_te_counts = df_te_summary |> 
  select(Taxon, Genotype, group, te_class, n_copies) |> 
  pivot_wider(names_from = te_class, values_from = n_copies) |> 
  mutate(total = `DNA transposon` + Retrotransposon) |> 
  arrange(group, desc(total))
df_te_counts
# (*_*) Table 1

write_csv(df_te_counts, "output/table1_te_counts.csv")

## Do the two groups have different numbers of TEs? -----
wilcox.test(total ~ group, data = df_te_counts)
#==> W = 17, p = 0.6: no difference in TE number between the groups
# one value per species (n = 12), not one per TE copy,
# to avoid pseudoreplication

## Figure 1: TE copies per species -----
fig1 = df_te |> 
  ggplot(aes(x = Taxon, fill = te_class)) +
  geom_bar() +
  facet_grid(~ group, scales = "free_x", space = "free_x") +
  scale_fill_viridis_d(end = 0.8) +
  labs(
    title = "Number of TE copies in each Trichinella species",
    x = "Species",
    y = "Number of TE copies",
    fill = "TE class"
  ) +
  theme(axis.text.x = element_text(face = "italic", angle = 45, hjust = 1))
fig1
# (*_*) Figure 1

ggsave("output/fig1_te_counts.png", fig1, width = 9, height = 5)

## ___________The end of Section 01___________ -----

## ___________Section 02: TE Sequence Divergence and Relative Age Analysis (Rachel's Section) -----

## Check perc_div -----
summary(df_te$perc_div)
sum(is.na(df_te$perc_div))
# higher perc_div = more diverged from the consensus = older TE insertion (relative age)

## One value per species -----
df_div_species = df_te |> 
  group_by(Taxon, Genotype, group) |> 
  summarise(n_copies = n(),
            median_div = median(perc_div),
            mean_div = mean(perc_div),
            .groups = "drop") |> 
  arrange(group, median_div)
df_div_species
# (*_*) Table 2

write_csv(df_div_species, "output/table2_te_divergence.csv")

## Do the two groups differ in TE age? -----
res_wilcox_div = wilcox.test(median_div ~ group, data = df_div_species)
res_wilcox_div
# n = 9 encapsulated vs 3 for non-encapsulated

## Figure 2: TE divergence per species -----
fig2 = df_te |> 
  mutate(Taxon = fct_reorder(Taxon, perc_div, .fun = median)) |> 
  ggplot(aes(x = Taxon, y = perc_div, fill = group)) +
  geom_boxplot(alpha = 0.8) +
  facet_wrap(~ group, scales = "free_x") +
  scale_fill_viridis_d(begin = 0.35, end = 0.65) +
  labs(
    x = "Species",
    y = "Divergence from consensus (%)\n(higher = older relative age)"
  ) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none")
fig2
# (@_@) Figure 2
# boxes show all TE copies per species the test uses one median per species

ggsave("output/fig2_te_divergence.png", fig2)

## Sanity check: repeat within each TE class -----
# checks that the result is not driven by DNA transposons vs retrotransposons
df_div_class = df_te |> 
  group_by(Taxon, Genotype, group, te_class) |> 
  summarise(median_div = median(perc_div), .groups = "drop")
df_div_class

# one median per species within each TE class

ls_class_tests = df_div_class |> 
  split(~ te_class) |> 
  map(~ wilcox.test(median_div ~ group, data = .x))
ls_class_tests

# one Wilcoxon test per TE class (still one value per species)

df_div_class |>
  group_by(te_class, group) |>
  summarise(median_div = median(median_div), .groups = "drop")

#==> Results show that DNA transposons have lower sequence divergence (relatively younger) and median 21.7% vs 23.3% and younger insertion (W = 0, p = 0.009) in encapsulated species, and higher sequence divergence (relatively older) in non-encapsulated species, while retrotransposons have higher sequence divergence (relatively older) and median 23.0% vs 20.8% and older insertions (W = 26, p = 0.02624) in encapsulated species and lower sequence divergence (relatively younger) in non-encapsulated species.
#==> All TEs combined divergence also differ (W = 25, p = 0.0416)

## ___________The end of Section 02___________ -----

## ___________Section 03: TE sequence analysis using K-mers (Behnam's Section) -----

## Identify TE classes shared across species -----
df_te |> 
  count(matching_class, Taxon) |> 
  group_by(matching_class) |> 
  summarise(n_species = n()) |> 
  arrange(desc(n_species))
# Counted how many times each TE class occurs in each species.

## Display all TE classes and the number of species they occur in ----
df_te |> 
  count(matching_class, Taxon) |> 
  group_by(matching_class) |> 
  summarise(n_species = n()) |> 
  arrange(desc(n_species)) |> 
  print(n = 30)
# 14 TE classes were found in all 12 species.

## Compare shared TE classes between groups ----
df_te |> 
  count(matching_class, group, Taxon) |> 
  group_by(matching_class, group) |> 
  summarise(n_species = n(),
            n_sequences = sum(n)) |> 
  arrange(matching_class, group)
# Counted the number of species and TE sequences for each TE class separately in the encapsulated and non-encapsulated groups.
# 48 rows represent TE classes found in one or both groups.

## Display all TE classes and their representation in each group ----
df_te |> 
  count(matching_class, group, Taxon) |> 
  group_by(matching_class, group) |> 
  summarise(n_species = n(),
            n_sequences = sum(n)) |> 
  arrange(matching_class, group) |> 
  print(n = 50)
# For our analysis, we want a TE class that is present in all 12 species (9 encapsulated and 3 non-encapsulated) and has enough sequences in both groups for meaningful k-mer analysis.
# I pick LTR/Pao since it has all the mentioned conditions for the analysis (present in all 12 species and represented by 2143 sequences in 9 encapsulated species and 502 sequences in 3 non-encapsulated species.)

## Check the number of LTR/Pao sequences in each species ----
df_te |> 
  filter(matching_class == "LTR/Pao") |> 
  count(Taxon, Genotype, group) |> 
  arrange(group, Taxon)
# Confirmed that LTR/Pao sequences are available in all 12 species in good numbers. So, I will keep LTR/Pao for the analysis.

## Extract LTR/Pao sequences and calculate 4-mer frequencies ----
df_pao = df_te |> 
  filter(matching_class == "LTR/Pao") |> 
  select(Taxon, Genotype, group, qry_id, nucl_seq)

# Convert the nucleotide sequences into a DNAStringSet object.
seq_pao = DNAStringSet(df_pao$nucl_seq)

# Calculate 4-mer frequencies and combine them with the original data.
df_pao_kmer = cbind(
  df_pao,
  oligonucleotideFrequency(seq_pao, width = 4, as.prob = TRUE)
)

# Check the dimensions and first rows of the resulting data frame.
dim(df_pao_kmer)
df_pao_kmer |> head()
# AS the results show, there are 2645 LTR/Pao sequences and 256 4-mer frequency columns and the other 5 columns which are Taxon, Genotype, group, qry_id and nucl_seq, making it 261 columns in total.

## Calculate average LTR/Pao 4-mer frequencies for each group ----
df_pao_kmer_long = df_pao_kmer |> 
  pivot_longer(cols = 6:261,
               names_to = "kmer",
               values_to = "frequency")
# Converted the 256 frequency columns into a longer format.

# Calculate the average frequency of each 4-mer within each species.
df_pao_species = df_pao_kmer_long |> 
  group_by(Taxon, Genotype, group, kmer) |> 
  summarise(mean_frequency = mean(frequency))

# Calculate the average frequency of each 4-mer within each group.
df_pao_group = df_pao_species |> 
  group_by(group, kmer) |> 
  summarise(mean_frequency = mean(mean_frequency))

# Inspect the group averages.
df_pao_group
df_pao_group |> head()
# Obtained 512 group-level averages: 256 4-mers for each of the two groups.

# The two-stage averaging is needed. first, calculating each species' average. Second, calculating the average across species within each group. These prevent species with more LTR/Pao sequences from having more influence. In other words, I am making sure each species contributes equally.

## Visualize the distribution of LTR/Pao 4-mer frequencies ----

# ?scale_fill_viridis_d
# The existing default colours would not let us read the median line in the boxes. So, I used the help option to know what to use for that (begin and end).

df_pao_group |> 
  ggplot(aes(x = group, y = mean_frequency, fill = group)) +
  geom_boxplot() +
  scale_fill_viridis_d(begin = 0.35, end = 0.65) +
  labs(title = "LTR/Pao 4-mer Frequencies by Group",
       x = "Trichinella Group",
       y = "Mean 4-mer Frequency",
       fill = "Trichinella Group")
# Compared the distribution of group-average 4-mer frequencies in encapsulated and non-encapsulated taxa.
# Both groups have similar median frequencies and similar central distributions, but the non-encapsulated group has some 4-mers with much higher frequencies.

ggsave("output/fig3_pao_kmer_boxplot.png")
# Saved the LTR/Pao 4-mer frequency boxplot.

## Arrange the group-average 4-mer frequencies for comparison ----
df_pao_group_wide = df_pao_group |> 
  pivot_wider(names_from = group,
              values_from = mean_frequency)

# Inspect the reorganized data.
df_pao_group_wide
# Placed the average frequency of each 4-mer from both groups side by side for direct comparison.

## Calculate the difference in frequency between the two groups for all 256 LTR/Pao 4-mers ----
# Positive values indicate higher frequencies in non-encapsulated taxa.
# Negative values indicate higher frequencies in encapsulated taxa.

df_pao_group_wide = df_pao_group_wide |> 
  mutate(difference = `Non-encapsulated` - Encapsulated)
# Added a difference column by subtracting the encapsulated frequency from the non-encapsulated frequency for each 4-mer.

# Inspect the calculated differences.
df_pao_group_wide |> head()

## Identify the 10 largest frequency differences in each direction (encapsulated - and non-encapsulated +) ----

# Find the 10 4-mers with the highest positive differences.
df_pao_group_wide |> 
  arrange(desc(difference)) |> 
  head(10)

# Find the 10 4-mers with the lowest negative differences.
df_pao_group_wide |> 
  arrange(difference) |> 
  head(10)

## Visualize the direction and magnitude of the frequency differences across all 256 4-mers between the 2 groups ----
# Negative bars show higher frequencies in encapsulated taxa.
# Positive bars show higher frequencies in non-encapsulated taxa.

df_pao_group_wide |> 
  ggplot(aes(x = fct_reorder(kmer, difference),
             y = difference,
             fill = if_else(difference > 0,
                            "Non-encapsulated",
                            "Encapsulated"))) +
  geom_col() +
  geom_hline(yintercept = 0) +
  scale_fill_viridis_d(begin = 0.20, end = 0.80) +
  labs(title = "LTR/Pao 4-mer Frequency Differences Between Groups",
       x = "4-mer (sorted by frequency difference)",
       y = "Frequency Difference\n(Non-Encapsulated - Encapsulated)",
       fill = "Higher frequency in")

ggsave("output/fig4_pao_kmer_differences.png")
# Saved the plot as Figure 4.

## Select the 3 lowest and 3 highest differences and visualize ----
# Selection part
df_pao_top = bind_rows(
  df_pao_group_wide |> 
    arrange(difference) |> 
    slice(1:3),
  df_pao_group_wide |> 
    arrange(desc(difference)) |> 
    slice(1:3)
)

# Visualization part
df_pao_top |> 
  ggplot(aes(x = fct_reorder(kmer, difference),
             y = difference,
             fill = if_else(difference > 0,
                            "Non-encapsulated",
                            "Encapsulated"))) +
  geom_col() +
  geom_hline(yintercept = 0) +
  scale_fill_viridis_d(begin = 0.20, end = 0.80) +
  labs(title = "Largest LTR/Pao 4-mer Frequency Differences",
       x = "4-mer",
       y = "Frequency Difference\n(Non-encapsulated - Encapsulated)",
       fill = "Higher frequency in")

ggsave("output/fig5_pao_kmer_differences_top6.png")

## Check the species-level LTR/Pao 4-mer averages and verify that all 12 species are represented ----
# Inspect the first rows.
df_pao_species |> head()

# Count the species-level 4-mer averages available for each species.
df_pao_species |> 
  count(Taxon, group)
# All 12 species are represented, and each has 256 4-mer averages.

## Test differences in LTR/Pao 4-mer frequencies between groups ----
# Compare species-level frequencies using a Wilcoxon rank-sum test.
df_pao_stats = df_pao_species |> 
  ungroup() |> 
  group_by(kmer) |> 
  summarise(p_value = wilcox.test(mean_frequency ~ group)$p.value) |> 
  mutate(p_adjusted = p.adjust(p_value, method = "BH")) |> 
  arrange(p_adjusted)

# Inspect the 10 smallest adjusted p-values.
df_pao_stats |> head(10)
# The smallest adjusted p-value was 0.111, so none of the 256 4-mers had an adjusted p-value below 0.05. The results show that our statistical tests did not find sufficient evidence to identify any individual 4-mer as significantly different after the BH correction.

## Count the 4-mers with statistically significant adjusted p-values ----
df_pao_stats |> 
  filter(p_adjusted < 0.05) |> 
  summarise(n_significant = n())
# No 4-mers have adjusted p-values below 0.05.

##___________The end of Section 03___________ -----
