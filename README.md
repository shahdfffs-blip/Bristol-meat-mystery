# Bristol-meat-mystery

This is my MSc Bioinformatics assignment. It uses 100 DNA sequences, one protein-coding region
from each bacterial isolate, collected from 8 food outlets. I used them to work out how many groups
of bacteria there are, which protein the sequences code for, which bacteria the groups belong to,
and which outlets might be linked to the food poisoning outbreak.

## Repository structure

```
data/
  sequences_by_outlet.zip        original data from the assignment
  sequences_by_outlet/           the same data after unzipping (8 outlet folders, 100 FASTA files)

working_sequences/               Step 1 output (100 FASTA files with the outlet name in the header)

scripts/
  Step 1
    1-PrepareData.sh             Bash script
  Steps 2 and 3
    2-SequenceGroups.Rmd         R script
    pcoa_by_outlet.png           Figure 1
    pcoa_by_group.png            Figure 2
    representatives.fasta        DNA of the 5 representative sequences
  Step 4
    4-ORFprediction.py           Python script
    representative_proteins.fasta  translated ORFs of the 5 representatives
  Step 5 (manual, NCBI)
    BLASTresults/nr/             BLASTP results against nr (CSV)
    BLASTresults/OutGroup/       BLASTP results against Swiss-Prot, limited to E. coli (CSV)
    references.fasta             20 references + outgroup downloaded from NCBI
```

I kept everything in `scripts` in one folder (the list above is only grouped by step to make it
easier to read), because each step reads the output of the step before it from the same folder.

## Software

- Git Bash (Windows): bash, unzip, sed
- R and RStudio: ape, ggplot2, cluster, DECIPHER (installed with BiocManager)
- Python 3: biopython
- Web tools: NCBI BLASTP, NCBI Protein

Versions I used: R 4.6.1, Python 3.14.9 and biopython 1.88. The R package versions are printed at
the end of each Rmd file with `sessionInfo()`.

## How to run the analysis

### Step 1 – Prepare the data (Bash)

From the main folder of the repository, run this in Git Bash:

```
unzip data/sequences_by_outlet.zip -d data/
bash scripts/1-PrepareData.sh
```

The script copies the FASTA files from the 8 outlet folders into `working_sequences` and adds the
outlet name to the start of each header, so `>seq013` becomes `>outlet_01|seq013`. This way I
always know which outlet a sequence came from. Only the header lines change; the DNA stays the same.

To check that all 100 sequences are there (it should print 100):

```
cat working_sequences/*.fasta | grep -c ">"
```

### Steps 2 and 3 – Sequence groups and representatives (R)

Open `scripts/2-SequenceGroups.Rmd` in RStudio and run all the chunks.

The sequences are not all the same length, so I aligned them first with `AlignSeqs()` from
DECIPHER. Then I calculated the pairwise distances with `dist.dna()` using the JC69 model, and used
them for a PCoA with `cmdscale()`, keeping 10 axes. I ran k-means on these 10 axes for k = 2 to 10
(`nstart = 25`, `set.seed(123)`) and chose the number of groups using the mean silhouette width.
The highest value was for k = 5 (0.811), so I used five groups.

For each group, I picked as the representative the sequence with the smallest average JC69
distance to the other sequences in that group.

*AI-assisted (Claude):* saving the figures with `ggsave()` and the way the
representatives were chosen were suggested by AI. The rest of this step follows the Phylogenetics practical.

### Step 4 – ORF prediction and translation (Python)

From the `scripts` folder, run:

```
python 4-ORFprediction.py
```

I started from the longest-ORF code in the Python practical and changed it so that it looks in all
6 reading frames (3 on each strand), uses the bacterial genetic code (`table=11`) and starts the
ORF at the first start codon (ATG, GTG or TTG). It then picks the longest ORF of each
representative and translates it.

*AI-assisted (Claude):* using `table=11`, allowing GTG and TTG as start codons, starting the ORF at
the first start codon and writing the reverse-strand code were suggested by AI. Checking all six
frames comes from the Python lecture.

### Step 5 – BLASTP (manual, NCBI website)

This step was done by hand on the NCBI website, so there is no script for it. See "Manual steps"
below.

## Manual steps

### Step 5 – BLASTP (NCBI website, 26–27 November 2026)

I ran BLASTP for each of the five proteins in `representative_proteins.fasta` against the **nr**
database, with Max target sequences set to 5000, and saved the hit tables as CSV files in
`scripts/BLASTresults/nr/`.

To choose the references I used these cut-offs: E-value ≤ 1e-5, query coverage ≥ 97% and percent
identity ≥ 77%. I picked 77% because it let me include a more distant genus for every group (the
lowest was *Georgenia ruanii* for group 4, at 77.30%), while still staying well above the identity
of the outgroup (60.2% or less). I left out partial sequences, MAGs, unnamed species ("sp.") and
hits where the taxonomy did not look right. For each representative I tried to cover some
taxonomic breadth: the closest named species, a closely related species (from the same genus when
possible) and two other genera with lower identity.

For the outgroup, I searched the five proteins against **UniProtKB/Swiss-Prot** with Organism set
to *Escherichia coli* (taxid:562) and chose Q0TA78.1 (*E. coli* 536). These CSV files are in
`scripts/BLASTresults/OutGroup/`.

I downloaded the 21 sequences in FASTA format from NCBI Protein (Send to > File > FASTA) and put
them together in `scripts/references.fasta`. HHA6352772.1 and MGP5079620.1 are WGS records, so I
had to download them separately. For group 2 I first picked MGO1758743.1, but it turned out to be
a MAG, so I replaced it with WP_224183614.1 (*Macrococcus armenti*).

*AI-assisted (Claude):* the 77% identity and 97% coverage cut-offs, the way the four references were
chosen and leaving out MAGs were suggested by AI. The E-value cut-off (1e-5) is from the Week 2
practical.

Accessions used: Q88XZ3.2, WP_260210480.1, WP_065937617.1, KRN81423.1, HHA6352772.1,
WP_031787941.1, WP_224183614.1, WP_340403060.1, WP_012751038.1, WP_345360685.1, WP_278856784.1,
WP_481737786.1, MGP5079620.1, WP_096798595.1, WP_058235310.1, WP_152230074.1, WP_013582405.1,
WP_251868742.1, WP_415694640.1, WP_485090712.1, and Q0TA78.1 (outgroup).
