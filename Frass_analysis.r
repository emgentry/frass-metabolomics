## Figure 2 -- PCoA and PERMANOVA

#Load libraries
library (data.table)
library (vegan)
library(ape)
library(dplyr)
library(tidyr)
library(ggplot2)

df <- read.csv('Jactone_combined_output_quant.csv', header = FALSE)
df <- t(df)
df <- as.data.frame(df)
filenames <- df[[1]]
colnames(df) <- as.character(df[1, ])
df <- df[-1, ]
df[[1]] <- filenames[-1]
colnames(df)[1] <- "filename"
rownames(df) <- NULL

metadata <- fread("Jactone_metadata.tsv", sep="\t", header=TRUE)
data <- merge(metadata, df, by.x="filename", by.y="filename")
data <- data %>% mutate(across(6:last_col(), as.numeric))

# remove blank1b (contaminated blank)
data <- data %>% filter(filename != "blank1b.mzML")

# blank filter - keep features where the mean in frass is at least 3x the mean in blanks
frass_mean <- colMeans(data %>% filter(ATTRIBUTE_SAMPLETYPE == "frass") %>% select(-(1:5)))
blank_mean <- colMeans(data %>% filter(ATTRIBUTE_SAMPLETYPE == "blank") %>% select(-(1:5)))
blank_keep <- names(frass_mean)[frass_mean >= 3 * blank_mean & frass_mean > 0]
length(blank_keep)

# QC filter - keep features with CV <= 30% in the pooled QCs of each experiment
qc_keep <- function(exp) {
  qc <- data %>% filter(ATTRIBUTE_SAMPLETYPE == "QC", ATTRIBUTE_Experiment == exp) %>% select(all_of(blank_keep))
  cv <- apply(qc, 2, sd) / colMeans(qc) * 100
  blank_keep[colSums(qc > 0) == nrow(qc) & cv <= 30]
}

# filter for Experiment B frass and feed
data_filtered <- data %>% filter(ATTRIBUTE_Experiment == "B")
data_filtered <- data_filtered %>% filter(ATTRIBUTE_SAMPLETYPE %in% c("frass", "RFW"))

# Experiment B frass and feed - blank and QC filtered features, normalized by TIC
mat_filtered = as.matrix(data_filtered %>% select(all_of(qc_keep("B"))))
mat_filtered <- mat_filtered[, colSums(mat_filtered) > 0]
mat_filtered <- decostand(mat_filtered, method = "total")

# Experiment B frass
bray_filtered <- vegdist(mat_filtered, method = "bray")
PCOA_filtered <- pcoa(bray_filtered, correction = "cailliez")

var_explained <- PCOA_filtered$values$Rel_corr_eig * 100
var_explained

# Experiment B frass
PCOA_df_filtered <- as.data.frame(PCOA_filtered$vectors)
PCOA_df_filtered <- PCOA_df_filtered[, 1:3]
# flip Axis 1 to match the orientation in the paper (the sign of PCoA axes is arbitrary)
PCOA_df_filtered$Axis.1 <- -PCOA_df_filtered$Axis.1
pcoa.metadata_filtered <- cbind(data_filtered, PCOA_df_filtered, check.names = FALSE)

# generate PCoA plot for Experiment B frass
PCoA_filtered_plot <- ggplot(pcoa.metadata_filtered, aes(x = Axis.1, y = Axis.2, colour = ATTRIBUTE_BULKINGAGENT, shape = ATTRIBUTE_SAMPLETYPE)) +
        geom_point(size = 3) +
        theme_classic() +
        scale_color_manual(values=c("#00be57","black","#9b7ad7","#66A1D1","#00be57","#5a51dc","#d49f36","#552095","#507f2d","#db37aa","#84b67c","#5b83db","#d83979","#55baad","#dc4555","#62aad3","#8c3025","#417d61","#862977","#bba672","#403367","#da8a6d","#a79cd4")) +
        scale_shape_manual(values=c("frass" = "circle", "RFW" = "asterisk"))

PCoA_filtered_plot +
  stat_ellipse()

ggsave("frass_B_PCoA_Bray.pdf", width = 6, height = 3.5)

# PERMANOVA on frass only (feed is shown in the PCoA but not tested)
frass_B <- pcoa.metadata_filtered$ATTRIBUTE_SAMPLETYPE == "frass"
bray_frass <- as.dist(as.matrix(bray_filtered)[frass_B, frass_B])
metadata_frass <- pcoa.metadata_filtered[frass_B, ]

set.seed(42)
permanova <- adonis2(bray_frass ~ ATTRIBUTE_BULKINGAGENT, data = metadata_frass, permutations = 999)
permanova

disp_B <- betadisper(bray_frass, group = metadata_frass$ATTRIBUTE_BULKINGAGENT)
set.seed(42)
permutest(disp_B, permutations = 999)

# filter for frass and feed in experiment C
data_filtered_C <- data %>% 
  filter(ATTRIBUTE_Experiment == "C",
         ATTRIBUTE_SAMPLETYPE %in% c("frass", "RFW"),
         ATTRIBUTE_FOODWASTETYPE != "raw - preconsumer")

# Experiment C frass and feed - blank and QC filtered features, normalized by TIC
mat_filtered_C = as.matrix(data_filtered_C %>% select(all_of(qc_keep("C"))))
mat_filtered_C <- mat_filtered_C[, colSums(mat_filtered_C) > 0]
mat_filtered_C <- decostand(mat_filtered_C, method = "total")

# Experiment C frass
bray_filtered_C <- vegdist(mat_filtered_C, method = "bray")
PCOA_filtered_C <- pcoa(bray_filtered_C, correction = "cailliez")

var_explained_C <- PCOA_filtered_C$values$Rel_corr_eig * 100
var_explained_C

# Experiment C frass
PCOA_df_filtered_C <- as.data.frame(PCOA_filtered_C$vectors)
PCOA_df_filtered_C <- PCOA_df_filtered_C[, 1:3]
pcoa.metadata_filtered_C <- cbind(data_filtered_C, PCOA_df_filtered_C, check.names = FALSE)

# color feed by feed type (NDF or BFF)
pcoa.metadata_filtered_C <- pcoa.metadata_filtered_C %>%
  mutate(color_group = case_when(
    ATTRIBUTE_SAMPLETYPE == "RFW" & ATTRIBUTE_FOODWASTETYPE == "fermented" ~ "BFF",
    ATTRIBUTE_SAMPLETYPE == "RFW" ~ "NDF",
    TRUE ~ ATTRIBUTE_BULKINGAGENT))

# PCoA for Experiment C frass
PCoA_filtered_C <- ggplot(pcoa.metadata_filtered_C, aes(x = Axis.1, y = Axis.2, colour = color_group, shape = ATTRIBUTE_SAMPLETYPE)) +
        geom_point(size = 3) +
        theme_classic() +
        scale_color_manual(values=c("ceramic_bead" = "#00be57", "control" = "black", "expanded_clay" = "#f8766d", "plastic_ring" = "#66A1D1", "none" = "#9b7ad7", "NDF" = "#9b7ad7", "BFF" = "#b5b3b3")) +
        scale_shape_manual(values=c("frass" = "circle", "RFW" = "asterisk"))

PCoA_filtered_C +
  stat_ellipse(data = . %>% filter(ATTRIBUTE_SAMPLETYPE == "frass", ATTRIBUTE_FOODWASTETYPE == "fermented"),
               aes(group = ATTRIBUTE_FOODWASTETYPE),
               colour = "gray40",
               type = "t",
               na.rm = TRUE)

ggsave("frass_C_PCoA_Bray.pdf", width = 6, height = 3.5)

# PERMANOVA among BFF treatments (frass only)
bff <- pcoa.metadata_filtered_C$ATTRIBUTE_SAMPLETYPE == "frass" &
  pcoa.metadata_filtered_C$ATTRIBUTE_BULKINGAGENT %in% c("control", "expanded_clay", "plastic_ring", "ceramic_bead")
bray_bff <- as.dist(as.matrix(bray_filtered_C)[bff, bff])
metadata_bff <- pcoa.metadata_filtered_C[bff, ]

set.seed(42)
permanova <- adonis2(bray_bff ~ ATTRIBUTE_BULKINGAGENT, data = metadata_bff, permutations = 999)
permanova

disp <- betadisper(bray_bff, group = metadata_bff$ATTRIBUTE_BULKINGAGENT)
set.seed(42)
permutest(disp, permutations = 999)

# PERMANOVA CONT vs RFM (frass only)
cont_rfm <- pcoa.metadata_filtered_C$ATTRIBUTE_SAMPLETYPE == "frass" &
  pcoa.metadata_filtered_C$ATTRIBUTE_BULKINGAGENT %in% c("control", "none")
bray_cont_rfm <- as.dist(as.matrix(bray_filtered_C)[cont_rfm, cont_rfm])
metadata_cont_rfm <- pcoa.metadata_filtered_C[cont_rfm, ]

set.seed(42)
adonis2(bray_cont_rfm ~ ATTRIBUTE_BULKINGAGENT, data = metadata_cont_rfm, permutations = 999)

disp_C2 <- betadisper(bray_cont_rfm, group = metadata_cont_rfm$ATTRIBUTE_BULKINGAGENT)
set.seed(42)
permutest(disp_C2, permutations = 999)

## Figure 3 -- ClassyFire subclasses

library(forcats)
library(scales)

df <- read.csv('Jactone_feature_table.csv', header = TRUE, check.names=FALSE)
librarymatches <- fread("2acaa47cb3774f8991903fdb14408951-merged_results_with_gnps.tsv", sep="\t", header=TRUE)
data <- merge(librarymatches, df, by.x="#Scan#", by.y="row ID")

# keep only features that passed the blank filter in Part a
keep_ids <- sub("_.*", "", blank_keep)
data <- data %>% filter(`#Scan#` %in% keep_ids)

data_subclass <- aggregate(data[, 48:157], list(data$subclass), sum)
data_subclass$Group.1[data_subclass$Group.1 == "" | is.na(data_subclass$Group.1)] <- "unknown"

data_subclass <- t(data_subclass)
colnames(data_subclass) <- as.character(data_subclass[1, ])
data_subclass <- data_subclass[-1, ]
data_subclass <- as.data.frame(data_subclass, stringsAsFactors = FALSE)
data_subclass <- cbind(filename = rownames(data_subclass), data_subclass)
rownames(data_subclass) <- NULL

metadata <- fread("Jactone_metadata.tsv", sep="\t", header=TRUE)
data <- merge(metadata, data_subclass, by.x="filename", by.y="filename")

data.long <- gather(data = data, key = subclass, value = Abundance, -c(1:5))
data.long$Abundance <- as.numeric(data.long$Abundance)

## keep frass and feed samples for the plot
frass.plot <- data.long %>% filter(ATTRIBUTE_SAMPLETYPE %in% c("frass", "RFW"))
frass.plot <- frass.plot[!(frass.plot$ATTRIBUTE_FOODWASTETYPE == "raw - preconsumer"),]

# label feed by type and use treatment abbreviations
frass.plot <- frass.plot %>%
  mutate(ATTRIBUTE_BULKINGAGENT = case_when(
    ATTRIBUTE_SAMPLETYPE == "RFW" & ATTRIBUTE_FOODWASTETYPE == "raw" ~ "NDF",
    ATTRIBUTE_SAMPLETYPE == "RFW" & ATTRIBUTE_FOODWASTETYPE == "fermented" ~ "BFF",
    ATTRIBUTE_BULKINGAGENT == "none" ~ "RFM",
    ATTRIBUTE_BULKINGAGENT == "control" ~ "CONT",
    ATTRIBUTE_BULKINGAGENT == "ceramic_bead" ~ "BCR",
    ATTRIBUTE_BULKINGAGENT == "expanded_clay" ~ "LECA",
    ATTRIBUTE_BULKINGAGENT == "plastic_ring" ~ "KFM"))

# percent of annotated peak area within each sample
frass.samples <- frass.plot[!(frass.plot$subclass %in% c("N/A", "unknown")),]
frass.samples <- frass.samples %>%
  group_by(filename) %>%
  mutate(Percent = Abundance / sum(Abundance, na.rm = TRUE) * 100) %>%
  ungroup()

frass.samples <- frass.samples %>%
  mutate(subclass = fct_recode(subclass,
    "Phenolic compound" = "1-hydroxy-2-unsubstituted benzenoids",
    "Phenolic compound" = "Flavonoid glycosides",
    "Fatty acids and derivatives" = "Fatty acyl glycosides",
    "Flavins" = "Alloxazines and isoalloxazines",
    "Alcohols and Polyols" = "Alcohols and polyols", 
    "Alcohols and Polyols" = "Carbohydrates and carbohydrate conjugates",
    "Amines" = "Amines",
    "Amines" = "Phenylmethylamines",
    "Amines" = "Aniline and substituted anilines",
    "Amines" = "Quaternary ammonium salts",
    "Amino acids, peptides and amides" = "Amino acids, peptides, and analogues",
    "Amino acids, peptides and amides" = "Carboximidic acids",
    "Aryl-containing hydrocarbons" = "Phenyl-beta-methoxyacrylates",
    "Aryl-containing hydrocarbons" = "Phenylpropanes",
    "Carboxylic acids and derivatives" = "Carboxylic acid derivatives",
    "Carboxylic acids and derivatives" = "Benzoic acids and derivatives",
    "Phenolic compound" = "Linear diarylheptanoids",
    "Steroidal compounds" = "Bile acids, alcohols and derivatives",
    "Steroidal compounds" = "Cucurbitacins",
    "Fatty acids and derivatives" =  "Ceramides",
    "Fatty acids and derivatives" = "Fatty acids and conjugates",
    "Fatty acids and derivatives" = "Fatty acid esters",
    "Fatty acids and derivatives" = "Fatty alcohols",
    "Fatty acids and derivatives" = "Fatty amides",
    "Fatty acids and derivatives" = "Medium-chain hydroxy acids and derivatives",
    "Glycerolipids" = "Glycerophosphocholines",
    "Glycerolipids" = "Glycerophosphoethanolamines",
    "Glycerolipids" = "Monoradylglycerols",
    "Polyunsaturated acids and derivatives" = "Lineolic acids and derivatives",
    "Phenolic compound" = "Flavans",
    "Phenolic compound" = "Flavones",
    "Phenolic compound" = "Hydroxycinnamic acids and derivatives",
    "Phenolic compound" = "Methoxyphenols",
    "Phenolic compound" = "O-methylated flavonoids",
    "Phenolic compound" = "Isoflav-2-enes",
    "Phenolic compound" = "Dibenzylbutanediol lignans",
    "Phenolic compound" = "Diphenylethers",
    "Purines and pyrazoles" = "Purines and purine derivatives",
    "Purines and pyrazoles" = "Pyrazoles",                      
    "Indoles and derivatives" = "Indoles",     
    "Indoles and derivatives" = "Indolyl carboxylic acids and derivatives", 
    "Pyranones" = "Pyranones and derivatives",
    "Steroidal compounds" = "Steroidal alkaloids",
    "Steroidal compounds" = "Steroidal glycosides",
    "Terpenoids" = "Diterpenoids",
    "Terpenoids" = "Terpene glycosides",
    "Terpenoids" = "Terpene lactones",
    "Terpenoids" =  "Sesquiterpenoids",
    "Terpenoids" = "Triterpenoids",
  ))

# average the within-sample percents across replicates
frass.plot <- frass.samples %>%
  group_by(filename, ATTRIBUTE_BULKINGAGENT, ATTRIBUTE_Experiment, subclass) %>%
  summarize(Percent = sum(Percent)) %>%
  group_by(ATTRIBUTE_BULKINGAGENT, ATTRIBUTE_Experiment, subclass) %>%
  summarize(subclass_abundance = mean(Percent))

write.csv(frass.samples, "frass.samples.csv")
write.csv(frass.plot, "frass.plot.csv")

met_cols <- c(
  "Flavins" = "white",  
  "Amines" = "black",
  "Amino acids, peptides and amides" = "#E76F51",
  "Aryl-containing hydrocarbons" = "#00B4EE",
  "Carboxylic acids and derivatives" = "#E9C46A",
  "Terpenoids" = "#F06292",
  "Fatty acids and derivatives" = "#1B9E77",
  "Bilirubins" = "green",
  "Glycerolipids" = "yellow",
  "Indoles and derivatives" = "#1F78B4",
  "Polyunsaturated acids and derivatives" = "pink",
  "Purines and pyrazoles" = "gray",
  "Phenolic compound" = "#A6CEE3",
  "Alcohols and Polyols" = "#9D79D6",
  "Steroidal compounds" = "maroon"
)

frass.plot$ATTRIBUTE_BULKINGAGENT <- factor(frass.plot$ATTRIBUTE_BULKINGAGENT, levels=c("NDF", "BFF", "RFM", "CONT", "BCR", "LECA","KFM"))

plot <- ggplot(frass.plot, aes(x = ATTRIBUTE_BULKINGAGENT, y = subclass_abundance))+
  geom_col(aes(fill = subclass), position = "fill", width = 0.7, show.legend = TRUE) +
  scale_fill_manual(values = met_cols) +
  scale_y_continuous(labels = percent) +
  labs(x = "Treatment", y = "% of library annotations by peak area abundances", fill = "Metabolite subclass") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
  facet_wrap(~ATTRIBUTE_Experiment, ncol = 2, scales = "free_x")

plot

ggsave("frass_Subclass_plots.pdf", plot, width = 7, height = 4)

# per-sample plot for SI
sample.plot <- frass.samples %>%
  group_by(filename, ATTRIBUTE_BULKINGAGENT, ATTRIBUTE_Experiment, subclass) %>%
  summarize(Percent = sum(Percent))
sample.plot$ATTRIBUTE_BULKINGAGENT <- factor(sample.plot$ATTRIBUTE_BULKINGAGENT, levels=c("NDF", "BFF", "RFM", "CONT", "BCR", "LECA","KFM"))

plot_SI <- ggplot(sample.plot, aes(x = filename, y = Percent)) +
  geom_col(aes(fill = subclass), position = "fill", width = 0.7) +
  scale_fill_manual(values = met_cols) +
  scale_y_continuous(labels = percent) +
  labs(x = "Sample", y = "% of library annotations by peak area abundances", fill = "Metabolite subclass") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
  facet_grid(~ATTRIBUTE_Experiment + ATTRIBUTE_BULKINGAGENT, scales = "free_x", space = "free_x")

plot_SI

ggsave("frass_Subclass_plots_per_sample.pdf", plot_SI, width = 12, height = 4)
