# Genome-Fragment-Analyzer
This tool extracts amino acid sequences from genome data (specific species or virus), cleaves them into fragments of a user-defined length, and performs statistical analysis to determine if a specific fragment is significantly overrepresented within a particular country.

Prerequisites
This pipeline requires Perl and the following modules:
- `Bio::SeqIO` (for parsing GenBank files)
- `Statistics::R` (or any module you used for the Fisher test)

Input Requirements

Before running the scripts, ensure you have the following files prepared:

1. `.gbff` Files: GenBank flat files containing the genomic data.
2. Metadata File (`.txt`): A tab-delimited text file mapping each `.gbff` filename to its corresponding country of origin.

#Metadata File Example:
```text
GCA_000858485.1.gbff	Spain
GCA_003032865.1.gbff	Portugal
GCA_003032885.1.gbff	Portugal
GCA_003032905.1.gbff	Kenya
GCA_003032915.1.gbff	Kenya
GCA_003033005.1.gbff	Italy
GCA_003047675.1.gbff	Benin
GCA_003047695.1.gbff	Portugal
GCA_003047715.1.gbff	Spain
```


Pipeline & Usage

#Step 1. Amino Acid Sequence Extraction
Extracts amino acid sequences from the designated GenBank files and maps them to their respective countries.

Command:
```text
perl Perl/AASeq_Extraction_From_Genbank.pl DownloadFolder/*.gbff Input/Sequence_Country_Data.txt Output/AASeq.fasta Output/Acc_Country_table.txt
```
#Step 2. Sequence Fragmentation
Generates sliding-window fragments from the extracted sequences. You can adjust the length and interval parameters. 
*(Note: Any remaining trailing sequences shorter than the specified length will be automatically filtered out).*

Command:
```text
#Usage: perl Perl/Sequence_Fragmentation.pl [Input_FASTA] [Output_Dir] [Output_Prefix] [Length] [Interval]
perl Perl/Sequence_Fragmentation.pl Output/AASeq.fasta Output AASequence_Fragmentation 10 1
```
#Step 3. Statistical Analysis & Table Generation
Calculates the occurrence of each fragment across different strains and performs Fisher's Exact Test to evaluate country-specific enrichment.

Command:
```text
perl Perl/Country_Specific_seq_table_with_fisher.pl Output/AASequence_Fragmentation_length_10_Interval_1.fasta Output/Acc_Country_table.txt Output/Fisher_table.txt
```
