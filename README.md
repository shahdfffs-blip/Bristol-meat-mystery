# Bristol-meat-mystery

MSc Bioinformatics assignment. 100 DNA sequences (one protein-coding region per bacterial isolate)
from 8 food outlets were analysed to find how many bacterial sequence groups there are, which protein
the sequences encode, which taxa the groups belong to, and which outlets may be linked to the outbreak.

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
```

All files in `scripts` are in one folder (the list above is only grouped by step), because each
step reads the output of the step before it from the same folder.

## Software

- Git Bash (Windows): bash, unzip, sed
- R and RStudio: ape, ggplot2, cluster, DECIPHER (installed with BiocManager)
- Python 3: biopython

Versions used: R 4.6.1, Python 3.14.9, biopython 1.88
(R package versions are printed at the end of each Rmd file.)

## How to run the analysis

### Step 1 – Prepare the data (Bash)
Run in Git Bash from the main folder of the repository:

```
unzip data/sequences_by_outlet.zip -d data/
bash scripts/1-PrepareData.sh
```

Copies the FASTA files from the 8 outlet folders into `working_sequences` and adds the outlet
name to each header, e.g. `>seq013` becomes `>outlet_01|seq013`. The DNA is not changed.

Check (should print 100):

```
cat working_sequences/*.fasta | grep -c ">"
```

### Steps 2 and 3 – Sequence groups and representatives (R)
Open `scripts/2-SequenceGroups.Rmd` in RStudio and run all chunks.

- Sequences aligned with `AlignSeqs()` (DECIPHER), because they have different lengths.
- Pairwise distances: `dist.dna()`, model JC69.
- PCoA: `cmdscale()`, 10 axes.
- k-means on the 10 PCoA axes, `nstart = 25`, k = 2 to 10, `set.seed(123)`.
- Number of groups = k with the highest mean silhouette width (k = 5, 0.811).
- Representative of each group = sequence with the smallest mean JC69 distance to the other
  sequences in its group.

### Step 4 – ORF prediction and translation (Python)
Run from the `scripts` folder:

```
python 4-ORFprediction.py
```

Based on the longest ORF code from the Python practical, changed to:
- check all 6 reading frames (3 forward and 3 reverse)
- use the bacterial genetic code (`table=11`)
- start the ORF at the first start codon (ATG, GTG or TTG)
- select the longest ORF and translate it