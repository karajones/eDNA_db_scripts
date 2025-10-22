# eDNA metabarcoding database scripts

A collection of scripts to help get starting on creating a curated metabarcoding reference database to use when assigning taxonomy to eDNA-derived sequences. 

>[!CAUTION]
>This repository is still a work in progress!

The most extensive sequence repository is NCBI's GenBank. (Most data from other repositories, like BOLD and ENA, are cross-posted to GenBank.) The nucleotide database is very large (several TBs) and it would take a lot of space and computational resources to download and trawl the whole thing for sequences revlevant to metabarcoding. Alternatives like [ElasticBLAST](https://blast.ncbi.nlm.nih.gov/doc/elastic-blast/) allow the user to BLAST via the cloud, but that generally costs money. (And who has that?) 

I attempt to get around these issues by curating a list of relevant accessions *before* downloading their associated sequences. My prefered method for downloading a large volume of sequences is to use the [Entrez Direct E-utilities](https://www.ncbi.nlm.nih.gov/books/NBK179288/) through the command line because it allows for decent control over filtering the sequences. The steps below explain how to go from a list of taxa to a curated metabarcoding reference database.

## Getting taxids for a list of taxa

While you can query GenBank using the taxon name directly, the results are more accurate if you look up the appropriate taxonomic ID (taxid) for the taxa of interest. If you only have a few taxa you're looking for, it might be easier to just look up the IDs in the [Taxonomy Database](https://www.ncbi.nlm.nih.gov/datasets/taxonomy/tree/). It's up to you which taxonomic level to use; you need to use a high enough level that you get a range of species but not so many that you have a bunch of irrelevant sequences. For example, if you are focusing on marine taxa, you might not need *all* arthropods (a very large group!), so it might make more sense to use the taxonomic IDs of the just marine classes instead.

If you have a longer list of species, you can use the `01_get_sequences.R` script along with the [`tazonomizr`](https://github.com/sherrillmix/taxonomizr) package to query a local copy of the NCBI names and nodes database for taxonomy information (see below).

## DOWNLOADING SEQUENCES OPTION A: ONE-STEP ESEARCH/EFETCH

The `esearch` and `efetch` commands from the [Entrez Direct E-utilities](https://www.ncbi.nlm.nih.gov/books/NBK179288/) are run on the command line and query NCBI directly. Crafting a useful query takes a little bit of preparation because you ideally want to find matches for your taxa while filtering out sequences that are irrelevant. 

The core of the query are the taxids, which should be prefaced with "txid" and marked as [ORGN] (organism). Any number of taxids can be combined in an `OR` statement: e.g. `"txid6960"[ORGN] OR "txid6854"[ORGN]`. 

The second portion of the query should contain any filters you want to include or exclude. For example, if you want to *include* **only** mitochondrial sequences, then you can use `AND`: e.g. `AND mitochondrion[filter]`. If you want to *exclude* sequences with certain keywords in the description, you can use `NOT`: e.g. `NOT "unclassified"[Title] NOT "environmental[Title]`. You can also set up filters for length limits, sequences that were submitted between certain dates, etc. 

Efetch can return results from the query in a different formats, such as XML, JSON, and FASTA (i.e., `-format fasta`). 

Below is an example of query for getting mitochondrial sequences for Hexapods and Arachnids, output as a fasta file:

```bash
esearch -db nuccore -query '("txid6960"[ORGN] OR "txid6854"[ORGN]) AND (mitochondrion[filter] NOT "PREDICTED"[Title] NOT "chromosome"[Title] NOT "UNVERIFIED"[Title] NOT "unclassified"[Title] NOT "environmental[Title]' | efetch -format fasta > NCBI_hexapoda_and_arachnids.fa
```

### A few tips on query building

You can use the query builder on the GenBank homepage to help put the query together. If you search in the [Nucelotide](https://www.ncbi.nlm.nih.gov/nuccore/) database, you can filter the results using the menu on the left side of the page and the esearch query will automatically update in the "Search details" box on the right side of the page. You can also test your query by posting just the query itself in the Nucelotide search box:

```bash
("txid6960"[ORGN] OR "txid6854"[ORGN]) AND (mitochondrion[filter] NOT "PREDICTED"[Title] NOT "chromosome"[Title] NOT "UNVERIFIED"[Title] NOT "unclassified"[Title] NOT "environmental[Title]
```

Finally, it's always good to double-check just how many sequences your query returns before fetching them. If you run just the `esearch` query, Entrez Direct will return the *Count* of sequences (which should also match the number of items returned if you run the query on GenBank). As of writing, the above query returns 3,802,604 sequences:

```
 <ENTREZ_DIRECT>
  <Db>nuccore</Db>
  <WebEnv>MCID_68f64be2037298c21d07622e</WebEnv>
  <QueryKey>1</QueryKey>
  <Count>3802604</Count>
  <Step>1</Step>
  <Elapsed>1</Elapsed>
</ENTREZ_DIRECT>
```

## DOWNLOADING SEQUENCES OPTION B: CURATING ACCESSIONS

The disadvantage of using `esearch`/`efetch` as explained above is that it's a blunt instrument: you have to do quite a bit of guessing and hope the keywords you're using are adequate. The steps below outline the iterative process outlined in the `01_get_sequences.R` script. It takes longer, but you'll get a lot more information about the sequences that are available and which species are represented by those seequences.

The `01_get_sequences.R` script relies heavily on the helpful [`tazonomizr`](https://github.com/sherrillmix/taxonomizr) package in R, which requires you to download and store a copy of the NCBI names and nodes database locally. It's easy to do but the database is currently about ~100 Gb. However, once the database is created, it's much faster to put together some basic information about the taxa and accessions available to filter out those that are clearly irrelevant.

>[!WARNING]
>The names and nodes database is updated daily so if you will need to rebuild it locally periodically to keep it up to date!

### 1. Get all accessions for a list of taxa

The script initially returns *all* available accessions for each taxon, after which the accessions are filtered using the accession prefix codes to remove accessions that are unlikely to be useful for metabarcoding (i.e., whole genome shotgun sequences). See [here](https://www.ncbi.nlm.nih.gov/genbank/acc_prefix/) for more information about accession prefixes.
   
### 2. Sumarize and filter accessions

If you want to get additional information about the sequences, such as sequence length and description, you can use the `esummary` function of the [Entrez Direct E-utilities](https://www.ncbi.nlm.nih.gov/books/NBK179288/) to download summary data for each of the accessions that are potentially of interest. This will allow you to really curate the sequences *before* downloading them, with the trade-off that it can take just as long to download the summaries as it does to download the sequences themselves! Doing so will prevent you from accidentally downloading many more Gbs of data than is necessary, but it's up to you whether this step is worth it.

### 3. Download sequences to a fasta file with `efetch`

Once you have a list of curated accessions, you can use `efetch` to download the associated sequences:

```bash
efetch -input final_nucleotide_accessions_list.txt -db nucleotide -format fasta >> final_nucleotide_accessions.fa
```
<!--

## Building a metabarcoding reference sequence database

Regardless of which method you used above, you should have a fasta file with sequences at this point. The next series of scripts works similarly to [rCRUX](https://github.com/CalCOFI/rCRUX) in that it takes a set of primers, compares them to a database of potential reference sequences, performs a rudimentary in silico PCR to identify "seed" sequences, and then BLASTs those seed sequences against the potential reference sequences to capture sequences without primers. Some primary differences between the approach I use here and rCRUX:

1. Rather than BLASTing the primers against the sequences, I use functions from the `bioseq` package to crop the sequences. This forces full-length primer sequence matches, while still allowing for errors in the sequences. The number of allowed errors can be modified to create more stringent matches.

2. rCRUX uses taxonomy to limit the number of seed sequences used in BLAST searches (i.e., only one seed sequence per genus) whereas I use all the seed sequences to maximize the number of matches. On the flip side, my way takes longer.

3. These scripts are set up to loop through a list of primers, rather than one at a time, which can be helpful if you want to test a bunch of them in one go.

4. Right now the instructions are focused on using sequences from NCBI, but the scripts were designed to be source-agnostic and can be used with any sequences with some modifications, as long as taxonomy is provided. I haven't included instruction for doing that, but I will be incorporating those features in future versions. :shipit:


### Basic overview of database building

The scripts are currently set up to save the outfiles from each step so that they can be re-imported with the next script in the sequence. At the moment, some of the steps may be redundant because of this. Below are basic descriptions for each script. The parameters (such as allowing a 20% error rate) seem to work fairly well but feel free to modify them. Please see the documentation within the scripts for more details!

#### `02_in_silico_PCR.R`
* Import all potential reference sequences and a data frame of primer pairs (and their associated information)
* For each primer pair:
  - create a dictionary of all disambiguated primers
  - crop sequences that match forward and reverse primers (allowing for 20% error) to create seed sequences
  - filter sequences by min/max expected amplicon length (allowing 20% difference between expected and actual length)
  - outputs a csv *for each primer* with accession, sequence, length, forward primer match, number of forward primer errors, reverse primer match, and number of reverse primer errors

Note that only one match per accession is kept, with the "winner" of multiple matches chosen from the sequence with the fewest reverse primer mismatches. 

#### `03_summarize_seed_sequences.R`
* Import the seed sequences and calculate statistics per primer pair
* Deduplicate seed sequences and export as one fasta file for each primer pair

#### `04_blast_seed_sequences.R`
* Import all potential reference sequences
* For each primer pair
  - BLAST seed sequences against all reference sequences
  - crop sequences to length of BLAST match
  - reverse-complement any sequences that matched 3'--> 5'
  - remove duplicate sequences *with the same taxonomy* (duplicate sequences with different taxonomy are kept)
  - outputs three csv files with unfiltered BLAST results, filtered BLAST results, and deduplicated sequence database

Note that each seed sequence can match *multiple* reference sequences, but only one match per reference is kept, with the "winner" of multiple matches chosen from the sequence with the highest bitscore. The database includes the accession, sequence length, sequence, taxonomy (kingdom through species), original GenBank sequence description, and some other info about the match.

-->

#### `05_db_summary_and_export.R`
* Import the database csv files, summarize results, filter database further (if desired)
* Export formatted database for use in taxonomy assignment


