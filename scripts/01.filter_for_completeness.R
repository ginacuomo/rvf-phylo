# 01.filter_for_completeness.R

# Author: Gina Cuomo-Dannenburg
# Date: 23/01/2026
# 
# Purpose: Filter out sequences that so much missing data that they do not satisfy the threshold
# Input: fasta file that has been aligned using genious. These have been split by segment
# Output: the above data but with sequences remove that contain less than the specified threshold

# library
library(Biostrings)
library(ggplot2)
library(tidyverse)

# set threshold here 
threshold <- 0.3 # keep sequences that are at least 1-threshold (70%) complete

# 1. Small segment --------------------------------------------------------
# read data
seqs_s <- readDNAStringSet("data-generation/s_alignment.fasta")
seq_char_s <- as.character(seqs_s)

# split into codons
codons_s <- lapply(seq_char_s, split_codons)

# define what we want to count as informative codons of information
is_informative <- function(codon) {
  grepl("^[ACGT]{3}$", codon)
}

# TODO: write some tests for this function

# count missing and informative codons
codon_stats_s <- lapply(codons_s, function(cds) {
  informative <- sum(sapply(cds, is_informative))
  total <- length(cds)
  missing <- total - informative
  
  data.frame(
    total_codons = total,
    informative_codons = informative,
    missing_codons = missing,
    fraction_missing = missing / total # want this value to be below the threshold
  )
})

codon_stats_s <- do.call(rbind, codon_stats_s)
rownames(codon_stats_s) <- names(seqs_s)

# quickly look at distribution of missing data
ggplot(codon_stats_s, aes(x = fraction_missing)) + 
  geom_histogram(binwidth = 0.02) + theme_bw() + 
  geom_vline(xintercept = threshold, lty = "dashed")

codon_stats_s %>%
  dplyr::mutate(retain = if_else(fraction_missing <= threshold, TRUE, FALSE)) %>%
  dplyr::group_by(retain) %>%
  dplyr::reframe(n = n())

# omit sequences missing more sequences than the threshold value
omit_sequences_s <- codon_stats_s %>%
  filter(fraction_missing > threshold) %>%
  rownames()
print(omit_sequences_s)

filtered_seqs_s <- seqs_s[!names(seqs_s) %in% omit_sequences_s]
length(seqs_s) - length(filtered_seqs_s) == length(omit_sequences_s)

# 2. M segment --------------------------------------------------------
# read data
seqs_m <- readDNAStringSet("data-generation/m_alignment.fasta")
seq_char_m <- as.character(seqs_m)

# split into codons
codons_m <- lapply(seq_char_m, function(x) {
  n <- nchar(x)
  starts <- seq(1, n - 2, by = 3)
  substring(x, starts, starts + 2)
})

# count missing and informative codons
codon_stats_m <- lapply(codons_m, function(cds) {
  informative <- sum(sapply(cds, is_informative))
  total <- length(cds)
  missing <- total - informative
  
  data.frame(
    total_codons = total,
    informative_codons = informative,
    missing_codons = missing,
    fraction_missing = missing / total # want this value to be below the threshold
  )
})

codon_stats_m <- do.call(rbind, codon_stats_m)
rownames(codon_stats_m) <- names(seqs_m)

# quickly look at distribution of missing data
ggplot(codon_stats_m, aes(x = fraction_missing)) + 
  geom_histogram(binwidth = 0.02) + theme_bw() + 
  geom_vline(xintercept = threshold, lty = "dashed")

codon_stats_m %>%
  dplyr::mutate(retain = if_else(fraction_missing <= threshold, TRUE, FALSE)) %>%
  dplyr::group_by(retain) %>%
  dplyr::reframe(n = n())

# omit sequences missing more sequences than the threshold value
omit_sequences_m <- codon_stats_m %>%
  filter(fraction_missing > threshold) %>%
  rownames()
print(omit_sequences_m)

filtered_seqs_m <- seqs_m[!names(seqs_m) %in% omit_sequences_m]
length(seqs_m) - length(filtered_seqs_m) == length(omit_sequences_m)



# 3. L segment --------------------------------------------------------
# read data
seqs_l <- readDNAStringSet("data-generation/l_alignment.fasta")
seq_char_l <- as.character(seqs_l)

# split into codons
codons_l <- lapply(seq_char_l, function(x) {
  n <- nchar(x)
  starts <- seq(1, n - 2, by = 3)
  substring(x, starts, starts + 2)
})

# count missing and informative codons
codon_stats_l <- lapply(codons_l, function(cds) {
  informative <- sum(sapply(cds, is_informative))
  total <- length(cds)
  missing <- total - informative
  
  data.frame(
    total_codons = total,
    informative_codons = informative,
    missing_codons = missing,
    fraction_missing = missing / total # want this value to be below the threshold
  )
})

codon_stats_l <- do.call(rbind, codon_stats_l)
rownames(codon_stats_l) <- names(seqs_l)

# quickly look at distribution of missing data
ggplot(codon_stats_l, aes(x = fraction_missing)) + 
  geom_histogram(binwidth = 0.02) + theme_bw() + 
  geom_vline(xintercept = threshold, lty = "dashed")

codon_stats_l %>%
  dplyr::mutate(retain = if_else(fraction_missing <= threshold, TRUE, FALSE)) %>%
  dplyr::group_by(retain) %>%
  dplyr::reframe(n = n())

# omit sequences missing more sequences than the threshold value
omit_sequences_l <- codon_stats_l %>%
  filter(fraction_missing > threshold) %>%
  rownames()
print(omit_sequences_l)

filtered_seqs_l <- seqs_l[!names(seqs_l) %in% omit_sequences_l]
length(seqs_l) - length(filtered_seqs_l) == length(omit_sequences_l)

# 4. Add notes to metadata for incomplete sequences --------------------------
# read metadata file
metadata <- read.csv("data/metadata.csv", header = TRUE)

# vector of omitted sequences with editted names so they match the metadata
omit_sequences <- c(omit_sequences_s,
                    omit_sequences_m,
                    omit_sequences_l) 
omit_sequences <- sub("\\..*$", "", omit_sequences)

# note that the IDs in the metadata and sequence files do not match
metadata <- metadata %>% 
  dplyr::mutate(incomplete = if_else(Accession %in% omit_sequences, TRUE, FALSE)) 

# exclude sequences that feature certain words in GenBank title
metadata <- metadata %>%
  dplyr::mutate(patent = grepl(pattern = "patent|modified|unverified", GenBank_Title, ignore.case = TRUE))

omit_patent <- metadata %>%
  filter(patent == TRUE) %>%
  pull(Accession)

# make look up table
seq_names <- c(names(filtered_seqs_s),
               names(filtered_seqs_m),
               names(filtered_seqs_l)) %>%
  unique()

lookup <- seq_names %>%
  as.data.frame()
names(lookup) <- c("seq_id")
lookup$meta_id <- sub("\\..*$", "", lookup$seq_id)



# output file
writeXStringSet(filtered_seqs_s, "data-generation/01_s_completeness.fasta")
writeXStringSet(filtered_seqs_m, "data-generation/01_m_completeness.fasta")
writeXStringSet(filtered_seqs_l, "data-generation/01_l_completeness.fasta")

# 5. Add notes about reversed sequences -----------------------------------
seq_names <- c(names(seqs_s), names(seqs_m), names(seqs_l))

# identify reversed sequences and then keep only matching variable part
reversed_seqs <- seq_names[grepl("_\\(reversed\\)$", seq_names)]
reversed_seqs <- sub("\\..*$", "", reversed_seqs)

metadata <- metadata %>% 
  dplyr::mutate(reversed = if_else(Accession %in% reversed_seqs, TRUE, FALSE)) 

# reorder columns
metadata <- metadata %>%
  relocate(incomplete, reversed)

# output the metadata file
write.csv(metadata, "data/metadata.csv", row.names = FALSE)

# make a csv of the sequences that are missing a collection date or country of sample
missing_date <- metadata %>% 
  filter(incomplete == FALSE) %>% 
  filter(Collection_Date == "")

missing_country <- metadata %>% 
  filter(incomplete == FALSE) %>%
  filter(Country == "")

missing_info <- rbind(missing_date, missing_country) %>%
  distinct()

write.csv(missing_info, "data/01.missing-info.csv", row.names = FALSE)

