# This purpose of this script is to take a list of species and output a list of
# accessions from NCBI. Those accessions can then be used to download relevant
# sequences using the E-Utilities commands. See
# github.com/karajones/eDNA_db_scripts for more info.

library(tidyverse) # string and data frame manipulation
library(taxonomizr) # getting taxids and accessions
library(here) # optional: for organizing paths (you can also hard code paths or setwd if you prefer)

#Create accessions database ---------------------------------------------------
# This commented out line will download the NCBI names and nodes database. It's
# quite large (100+ Gb at this point?) so this step takes a while. The database
# is updated every day so, while you don't have to run this step if you
# previously downloaded the database, you may want to re-build the database
# periodically to keep it up to date. See the taxonomizr documentation for more
# info: https://github.com/sherrillmix/taxonomizr
#taxonomizr::prepareDatabase("accessionTaxa.sql", indexTaxa=TRUE)

## Set path to the database ----
db_path <- "/Users/kjones/taxonomizr_db/accessionTaxa.sql"

# Initial checklist cleaning ---------------------------------------------------
# Input should be a text file with one taxon per line and no column header. The
# taxonomizr commands are case-sensitive, but the code below should fix any
# issues.

##  Import raw species list ----
taxa_list <- readr::read_table(here::here("taxa_list.txt"), col_names = "taxa") |>
  # clean up any white space issues and change to sentence case
  dplyr::mutate(taxa = str_trim(str_squish(str_to_sentence(taxa)))) |>
  # deduplicate taxa
  dplyr::distinct(taxa)

# Get taxonomic IDs ------------------------------------------------------------

## Get taxonomic IDs for each taxon ----
taxids <- taxonomizr::getId(taxa_list$taxa, sqlFile = db_path, onlyScientific = TRUE) %>%
  tibble::tibble(taxa_list, .name_repair = ~ c("taxid", "taxa"))

## Optional: clean-up taxids ----
# If you received a warning that there were multiple
# IDs for one taxa, you will need to disambiguate the IDs before moving on to the
# next step. The code below outputs the taxonomy for each taxid associated with
# an ambiguous taxa.
taxids_dis <- taxids |>
  # Filter the taxids for the row(s) with multiple matches (they are separated by commas)
  dplyr::filter(str_detect(taxid, ",")) |>
  # Pull the taxids
  dplyr::pull(taxid) |>
  # Split taxids into character vector
  stringr::str_split_1(",") %>%
  # Get taxonomy for taxids
  taxonomizr::getTaxonomy(db_path)

# Once you've found the correct taxid, replace the taxid for that taxa in the
# `taxids` tibble. Below is an example, replacing multiple taxids for Ctenophora
# with the correct taxid of 10197. Modify as needed for your taxa/taxids. Note
# that this overwrites the previous `taxids` tibble to enable continuity with
# the proceeding code.
taxids <- taxids |>
  dplyr::mutate(taxid = if_else(taxa == "Ctenophora", "10197", taxid))

# Get accessions for taxids ----------------------------------------------------
# The accessions database will only match the *exact* taxid to an accession.
# That is, if the taxid is for a family, only sequences assigned at the family
# level will be returned, not any genera or species in that family. To get all
# the taxa within a family/class/etc., you have to first create a list
# of taxids from all of the descendants of the target taxa.

## Get names of descendants ----
descendants <- taxonomizr::getDescendants(na.omit(taxids$taxid), sqlFile = db_path)

## Get descendant taxids ----
descendants_taxids <- taxonomizr::getId(descendants, sqlFile = db_path, onlyScientific = TRUE) |>
  # Merge into tibble with descendant names
  tibble::tibble(descendants, .name_repair = ~ c("taxid", "taxa")) |>
  separate_longer_delim(cols = "taxid", delim = ",")

## Combine the taxids for the taxa and descendants and create a list of all taxids ----
all_taxids <- bind_rows(taxids, descendants_taxids)

## Get the full taxonomy for each taxa (optional, this can be useful later for filtering) ----
all_taxids_taxonomy <- all_taxids |>
  pull(taxid) |>
  taxonomizr::getTaxonomy(
    db_path,
    desiredTaxa = c("phylum", "class", "order", "family", "genus", "species")) |>
  bind_cols(all_taxids) |>
  # Remove shotgun sequences, scaffolds, chromosomes, etc.
  dplyr::filter(str_detect(str_to_lower(taxa), "scaffold|shotgun|unverified|chromosome|uncultured|environmental", negate = TRUE),
                !is.na(genus))

# Get accessions for the taxids ----
accessions <- taxonomizr::getAccessions(all_taxids_taxonomy$taxid, sqlFile = db_path, version = "version") |>
  # Rename columns
  dplyr::rename("taxid" = taxa, "version" = accession) |>
  # Remove any taxids without accessions
  dplyr::filter(!is.na(version)) |>
  # Join accessions with taxa information
  dplyr::left_join(all_taxids_taxonomy, by = join_by(taxid)) |>
  # Sort by accession
  dplyr::arrange(version)


# Categorize accessions (optional) ---------------------------------------------

# The rest of this script uses a combination of accession prefixes and
# letter/number counts to tag the source of the sequences with broad categories.
# Accessions may not always categorize correctly because the definitions are
# fuzzy. See https://www.ncbi.nlm.nih.gov/genbank/acc_prefix/ for more
# information about accession prefixes. RefSeq-specific prefixes are explained
# here:
# https://www.ncbi.nlm.nih.gov/books/NBK21091/table/ch18.T.refseq_accession_numbers_and_mole/?report=objectonly

# Tag accessions with likely source based on prefixes. There should only be
# three types of sequences in the nucleotide database: "Nucleotide" should be
# shorter sequences, such as amplicons. "WGS" are longer sequences sourced from
# whole genome shotgun sequencing and/or assembly scaffolds. "RefSeq" sequences
# are curated from the nucleotide database and are therefore all duplicates of
# other accessions so I exclude them.
tagged_accessions <- accessions |>
  # Remove any lines that don't seem like accession numbers
  dplyr::filter(str_detect(version, "[0-9]\\.[0-9]")) |>
  # Remove version number from accession
  dplyr::mutate(accession = stringr::str_remove(version, "\\.[0-9]")) |>
  # Count letters, numbers, and determine whether accession contains underscore
  dplyr::mutate(letters = stringr::str_count(accession, "[a-zA-Z]"),
                numbers = stringr::str_count(accession, "[0-9]")) |>
  # Determine the accession format (e.g., 2+6 = 2 letters followed by 6 numbers)
  dplyr::mutate(source = case_when(
    letters == 1 & numbers == 5 ~ "Nucleotide",
    letters == 2 & numbers == 6 ~ "Nucleotide",
    letters == 2 & numbers == 8 ~ "Nucleotide",
    letters == 4 & numbers > 7 ~ "WGS",
    letters == 6 & numbers > 8 ~ "WGS",
    str_detect(accession, "_") ~ "RefSeq",
    .default = NA_character_)) |>
  # Tag nucleotide scaffolds as WGS
  dplyr::mutate(source = case_when(
    str_detect(accession, "^AN|BA|CH|CM|DF|DG|DS|EM|EN|EP|EQ|GG|GL|JH|KB|KD|KE|KI|KK|KL|KN|KQ|KV|KZ|LD|ML|MU|PS|FA") ~ "WGS",
    .default = source
  )) |>
  # Remove extraneous columns
  dplyr::select(-c(accession, letters, numbers))

## Count tags (optional) ----
tagged_accessions |>
  dplyr::group_by(source) |>
  dplyr::summarise(n_distinct(version))

## Filter by source to produce a list of accessions to download summaries ----
filtered_accessions <- tagged_accessions |>
  dplyr::filter(source == "Nucleotide") |>
  dplyr::arrange(version)


# Save accession ---------------------------------------------------------------

## Save accessions to a file ----
readr::write_tsv(accessions, here::here("nucleotide_accessions.tsv"))

## Save list of accessions to download ----
readr::write_lines(filtered_accessions$version, here::here("nucleotide_accessions_list.txt"))


# OPTIONAL: Get accession summaries --------------------------------------------
# You can use "nucleotide_accessions_list.txt" saved above to download the
# sequences (see code at bottom of script), but I prefer to get summaries of the
# accessions before I download the sequences. Long sequences will throw an error
# so it's best to exclude those and many of the sequences will be off-target
# without further curation.

## Get summary of accessions using esummary (use in command line) ----
# esummary -db nucleotide -input nucleotide_accessions_list.txt -mode xml | xtract -pattern DocumentSummary -element AccessionVersion,Slen,Title,Biomol,MolType,Genome > nucleotide_accessions_summary.tsv


## Import summaries ----
# Note: the warning message usually just means some accessions were missing info, which is normal
accessions_summary <- read.table(here::here("nucleotide_accessions_summary.tsv"), header = FALSE, sep = "\t", fill = TRUE,
                                 col.names = c("version","length","title","biomol","moltype","genome"))

## Re-import accessions if not still in environment ----
#filtered_accessions <- readr::read_tsv(here::here("nucleotide_accessions.tsv"))


## Define ambiguous phrases in species names ----
ambiguities <- c("aff.", " aff ", "sp.", " sp ", " x ", "cf.", " cf ")

## Filter to remove likely off-target sequences and clean up taxonomy ----
filtered_summary <- accessions_summary |>
  # Remove any duplicate accessions
  dplyr::distinct() |>
  # Filter accessions
  dplyr::filter(
    # Keep only genomic (removes mRNA and other unwanted sequences)
    biomol == "genomic",
    # Remove plastids and chloroplasts
    # Do not remove NAs since many undefined genomes are still valid
    (!genome %in% c("plastid", "chloroplast") | is.na(genome)),
    # Remove shotgun sequences, scaffolds, chromosomes, etc.
    str_detect(str_to_lower(title), "scaffold|shotgun|unverified|chromosome|uncultured|environmental", negate = TRUE),
    # Remove short sequences
    length > 80
  ) |>
  # Add taxonomy info pulled previously
  dplyr::left_join(filtered_accessions, by = join_by(version)) |>
  # Clean up species names and downgrade ambiguous species to genus
  dplyr::mutate(
    # Remove species with digits in name (usually sample numbers)
    species = if_else(stringr::str_detect(species, "[:digit:]"), NA_character_, species),
    # Remove species with ambiguous phrases
    species = if_else(stringr::str_detect(stringr::str_to_lower(species), paste(ambiguities, collapse = "|")), NA_character_, species)) |>
  # Parse any extraneous information from species name into a separate column
  separate_wider_regex(species, patterns = c(species = "\\S+ \\S+", " ", species_extra = ".*"), too_few = "align_start")


# OPTIONAL: Tag sequences with genes -------------------------------------------
# The genes associated with each sequence can sometimes be gleaned from the
# sequence title. There is no standardization of the gene names used in titles,
# so below are some of the most common keywords and phrases associated with each
# of the genes commonly used for metabarcoding. Sequences not tagged with gene
# names are unlikely to be helpful for animal metabarcoding and can be
# discarded.

## Define gene patterns for gene detection regex ----
COX1_patterns <- c(
  "COI", "CO1", "COX1", "cox-1", "COXI", "Cytochrome c oxidase I",
  "Cytochrome c oxidase subunit I", "Cytochrome oxidase subunit I",
  "Cytochrome c oxidase 1", "Cytochrome c oxidase subunit 1",
  "Cytochrome oxidase subunit 1", "cytochrome oxidase I"
)

COX2_patterns <- c(
  "COII", "CO2", "COX2", "cox-2", "COXII", "Cytochrome c oxidase II",
  "Cytochrome c oxidase subunit II", "Cytochrome oxidase subunit II",
  "Cytochrome c oxidase subunit II", "Cytochrome c oxidase 2",
  "Cytochrome c oxidase subunit 2", "Cytochrome oxidase subunit 2",
  "Cytochrome c oxidase subunit 2", "cytochrome oxidase II"
)

COX3_patterns <- c(
  "COIII", "CO3", "COX3", "cox-3", "COXIII", "Cytochrome c oxidase III",
  "Cytochrome c oxidase subunit III", "Cytochrome oxidase subunit III",
  "Cytochrome c oxidase subunit III", "Cytochrome c oxidase 3",
  "Cytochrome c oxidase subunit 3", "Cytochrome oxidase subunit 3",
  "Cytochrome c oxidase subunit 3", "cytochrome oxidase III"
)

CYTB_patterns <- c("cytb", "cytochrome b")
ND1_patterns <- c("NADH.?1","ND1","NADH dehydrogenase.?1")
ND2_patterns <- c("NADH.?2","ND2","NADH dehydrogenase.?2")
ND3_patterns <- c("NADH.?3","ND3","NADH dehydrogenase.?3")
ND4_patterns <- c("NADH.?4","ND4","NADH dehydrogenase.?4")
ND5_patterns <- c("NADH.?5","ND5","NADH dehydrogenase.?5")
ND6_patterns <- c("NADH.?6","ND6","NADH dehydrogenase.?6")
rRNA_12S_patterns <- c("12S")
rRNA_16S_patterns <- c("16S")
rRNA_18S_patterns <- c("18S")
rRNA_28S_patterns <- c("28S")
rRNA_un_patterns <- c("large subunit", "small subunit", "LSU", "SSU") # ambiguous rRNA
ITS_patterns <- c("ITS","internal transcribed spacer")

## Create regex list ----
gene_patterns <- list(
  "COX1" = regex(paste(unique(COX1_patterns), collapse = "|"), ignore_case = TRUE),
  "COX2" = regex(paste(unique(COX2_patterns), collapse = "|"), ignore_case = TRUE),
  "COX3" = regex(paste(unique(COX3_patterns), collapse = "|"), ignore_case = TRUE),
  "CYTB" = regex(paste(unique(CYTB_patterns), collapse = "|"), ignore_case = TRUE),
  "ND1"  = regex(paste(unique(ND1_patterns), collapse = "|"), ignore_case = TRUE),
  "ND2"  = regex(paste(unique(ND2_patterns), collapse = "|"), ignore_case = TRUE),
  "ND3"  = regex(paste(unique(ND3_patterns), collapse = "|"), ignore_case = TRUE),
  "ND4"  = regex(paste(unique(ND4_patterns), collapse = "|"), ignore_case = TRUE),
  "ND5"  = regex(paste(unique(ND5_patterns), collapse = "|"), ignore_case = TRUE),
  "ND6"  = regex(paste(unique(ND6_patterns), collapse = "|"), ignore_case = TRUE),
  "rRNA_12S"  = regex(paste(unique(rRNA_12S_patterns), collapse = "|"), ignore_case = TRUE),
  "rRNA_16S"  = regex(paste(unique(rRNA_16S_patterns), collapse = "|"), ignore_case = TRUE),
  "rRNA_18S"  = regex(paste(unique(rRNA_18S_patterns), collapse = "|"), ignore_case = TRUE),
  "rRNA_28S"  = regex(paste(unique(rRNA_28S_patterns), collapse = "|"), ignore_case = TRUE),
  "ITS"  = regex(paste(unique(ITS_patterns), collapse = "|"), ignore_case = TRUE),
  "rRNA_un" = regex(paste(unique(rRNA_un_patterns), collapse = "|"), ignore_case = TRUE)
)

## Tag genes loop ----

# Loop through the title to pull out gene names. This might take a couple of
# minutes to run if there are a lot of accessions. This is parallelized with
# furrr.

## Start parallelized session ----
library(furrr) # needed for parallelization

## Use all available cores minus one
plan(multisession, workers = availableCores() - 1)

## Run loop to filter summaries ----
filtered_summary_genes <- filtered_summary |>
  mutate(
    gene = furrr::future_map_chr(title, ~ {
      # For each title, find which patterns from the list match
      found_genes <- names(gene_patterns)[map_lgl(gene_patterns, \(pattern) str_detect(.x, pattern))]

      # If any genes were found, paste them together, separated by a comma.
      # Otherwise, return NA.
      if (length(found_genes) > 0) {
        paste(found_genes, collapse = ",")
      } else {
        NA_character_
      }
    })
  ) |>
  # If no genes were identified, check if the sequence is a complete or partial mitogenome
  mutate(
    gene = if_else(
      is.na(gene) & str_detect(title, regex("^(?=.*(complete|partial))(?=.*mitochondri\\w*).*$", ignore_case = TRUE)),
      "mitogenome",
      gene
    )
  )

## Close session ----
plan(sequential)

## Filter accessions ----
final_accessions <- filtered_summary_genes |>
  # Remove accessions with no tagged genes
  dplyr::filter(!is.na(gene))


# Save final accession output --------------------------------------------------
# Save the output and download the curated sequences!

## Save accessions tibble ----
readr::write_tsv(final_accessions, here::here("final_nucleotide_accessions2.tsv"))

## Save list of accessions to download ----
readr::write_lines(final_accessions$version, here::here("final_nucleotide_accessions_list2.txt"))

## Get fasta of sequences (in command line) ----
# efetch -input final_nucleotide_accessions_list.txt -db nucleotide -format fasta >> final_nucleotide_accessions.fa


# Stats! -----------------------------------------------------------------------

# Count number of sequences for each gene
accession_count <- final_accessions |>
  dplyr::mutate(phylum = if_else(is.na(phylum), "Myzozoa", phylum),
                species = if_else(is.na(species)&!is.na(genus), paste0(genus, " sp."), species)) |>
  # Convert to long format by gene name
  tidyr::separate_longer_delim(cols = "gene", delim = ",") |>
  dplyr::group_by(gene, phylum, class) |>
  dplyr::summarise(n_accession = n_distinct(version),
                   n_families = n_distinct(family),
                   .groups = "drop")
  #tidyr::pivot_wider(id_cols = gene, names_from = c(phylum, class), values_from = n_accession)

accession_count |>
  dplyr::mutate(class = if_else(is.na(class), paste0("Unclassified ", phylum), class)) |>
  ggplot() +
  aes(gene, fct_rev(class), size = n_families, fill = n_accession) +
  scale_fill_viridis_c(option = "mako", direction = -1) +
  geom_point(stroke = 0.2, shape = 21, color = "black") +
  scale_size_continuous(range = c(2,8),
                        breaks = c(1, 10, 100, 1000)) +
  facet_grid(phylum ~ ., scales= "free_y", space = "free", switch = "y") +
  theme_minimal() +
  theme(
    axis.text = element_text(family = "Arial", size = 12),
    axis.title = element_blank(),
    axis.text.x = element_text(angle = 90, hjust = 1),
    strip.background.y = element_rect(fill = "grey90", linewidth = 0),
    strip.placement = "outside"
  ) +
  guides(fill = guide_colorbar(title = "Number of\naccessions"),
         size = guide_legend(title = "Number of\nfamilies"))

accession_count |>
  dplyr::mutate(class = if_else(is.na(class), paste0("Unclassified ", phylum), class)) |>
  ggplot() +
  aes(gene, fct_rev(class), size = n_families, fill = n_accession) +
  geom_tile(color = "white", linewidth = 0.2) +
  scale_fill_viridis_c(option = "rocket", direction = -1) +
  facet_grid(phylum ~ ., scales= "free_y", space = "free") +
  theme_minimal() +
  theme(
    axis.text = element_text(family = "Arial", size = 12),
    axis.title = element_blank(),
    axis.text.x = element_text(angle = 90, hjust = 1),
    strip.background.y = element_rect(fill = "grey90", linewidth = 0),
    strip.placement = "outside"
  )
