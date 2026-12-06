# Bristol-meat-mystery

This repository contains the code and results for my MSc Bioinformatics assignment. The data are
100 DNA sequences, one protein-coding region from each bacterial isolate, collected from 8 food
outlets in Bristol. The aim was to find out how many groups of bacteria there are, which protein
the sequences code for, which bacteria the groups belong to, and which outlets might be linked to
the food poisoning outbreak.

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
  Step 6
    6-CleanHeaders.py            Python script
    all_sequences.fasta          26 sequences with clean headers
    alignment.aln                MSA before trimming (Phylogeny.fr, MUSCLE)
    alignment_clean.aln          MSA after trimming (Gblocks)
  Step 7
    7-PhylogeneticTree.Rmd       R script
    tree.png                     Figure 3, rooted tree
    tree.nwk                     rooted tree in Newick format
```

All the files in `scripts` are kept in one folder (the list above is only grouped by step to make
it easier to read), because each step reads the output of the step before it.

## Software

- Git Bash (Windows): bash, unzip, sed
- R and RStudio: ape, ggplot2, cluster, DECIPHER (installed with BiocManager), phangorn
- Python 3: biopython
- Web tools: NCBI BLASTP, NCBI Protein, Phylogeny.fr

Versions I used: R 4.6.1, Python 3.14.9 and biopython 1.88.

## How to run the analysis

### Step 1 – Prepare the data (Bash)

The sequences are stored in eight separate outlet folders, and their headers do not say which
outlet each sequence came from. So before the analysis, I copied all the files into one folder and
added the outlet name to each header. From the main folder of the repository, run in Git Bash:

```
unzip data/sequences_by_outlet.zip -d data/
bash scripts/1-PrepareData.sh
```

The script loops over the outlet folders and uses `sed` to change only the header lines, so
`>seq013` becomes `>outlet_01|seq013`. The DNA sequences themselves are not changed.

To check that all 100 sequences are there (it should print 100):

```
cat working_sequences/*.fasta | grep -c ">"
```

### Steps 2 and 3 – Sequence groups and representatives (R)

Open `scripts/2-SequenceGroups.Rmd` in RStudio and run all the chunks.

To find out how many groups of bacteria there are, I compared all the sequences with each other.
The sequences have different lengths, so they first need to be aligned, which I did with
`AlignSeqs()` from DECIPHER. I then calculated the pairwise distances with `dist.dna()` using the
JC69 model, which corrects for more than one change happening at the same site. These distances
were summarised with a PCoA (`cmdscale()`, 10 axes), and I ran k-means on the 10 axes for k = 2 to
10 (`nstart = 25`, `set.seed(123)`). I did not fix the number of groups in advance; instead I used
the mean silhouette width to choose k. The highest value was for k = 5 (0.811), so I used five
groups.

For each group, I picked as the representative the sequence with the smallest average JC69
distance to the other sequences in that group, because this is the most central sequence of the
group.

*AI-assisted (Claude):* Claude suggested and explained saving the figures with `ggsave()` and
picking the most central sequence of each group as its representative. I selected the approach,
and adapted, ran and tested the code myself. Everything else in this step follows the Phylogenetics
practical, except the alignment with DECIPHER, which I adapted from the DECIPHER website.

### Step 4 – ORF prediction and translation (Python)

An open reading frame (ORF) is a stretch of DNA that starts with a start codon, ends with a stop
codon and could code for a protein. To find the ORF in each representative, run this from the
`scripts` folder:

```
python 4-ORFprediction.py
```

I started from the longest-ORF code in the Python practical. As in the lecture, the code translates
all six reading frames (three on each strand) and keeps the longest stretch without a stop codon. I
changed it to use the bacterial genetic code (`table=11`), because the samples are bacteria, and to
start the ORF at the first start codon (ATG, GTG or TTG). The longest ORF of each representative is
then translated and saved in `representative_proteins.fasta`.

*AI-assisted (Claude):* Claude suggested and explained using the bacterial code (`table=11`),
allowing GTG and TTG as start codons, starting the ORF at the first start codon and adding the
reverse strand to the code. I selected the approach, and adapted, ran and tested the code myself.
The idea of checking all six frames comes from the Python lecture.

### Step 5 – BLASTP (manual step, NCBI website, 26–27 November 2026)

BLASTP compares a protein sequence with a database of known proteins to find similar sequences.
This step was done by hand on the NCBI website, so there is no script for it.

I ran BLASTP for each of the five proteins in `representative_proteins.fasta` against the **nr**
database, with Max target sequences set to 5000, and saved the hit tables as CSV files in
`scripts/BLASTresults/nr/`. The top hits for all five proteins were DNA-directed RNA polymerase
subunit beta (RpoB).

To choose the references, I used these cut-offs: E-value ≤ 1e-5, query coverage ≥ 97% and percent
identity ≥ 77%. I picked 77% because it let me include a more distant genus for every group (the
lowest was *Georgenia ruanii* for group 4, at 77.30%), while still staying well above the identity
of the outgroup (60.2% or less). I left out partial sequences, MAGs, unnamed species ("sp.") and
hits where the taxonomy did not look right. For each representative I tried to cover some
taxonomic breadth: the closest named species, a closely related species (from the same genus when
possible) and two other genera with lower identity.

For the outgroup, I needed a sequence from outside the groups in my data that is still a homolog of
all five proteins. I searched the five proteins against **UniProtKB/Swiss-Prot** with Organism set
to *Escherichia coli* (taxid:562) and chose Q0TA78.1 (*E. coli* 536). These CSV files are in
`scripts/BLASTresults/OutGroup/`.

I downloaded the 21 sequences in FASTA format from NCBI Protein (Send to > File > FASTA) and put
them together in `scripts/references.fasta`. HHA6352772.1 and MGP5079620.1 are WGS records, so I
had to download them separately. For group 2 I first picked MGO1758743.1, but it turned out to be
a MAG, so I replaced it with WP_224183614.1 (*Macrococcus armenti*).

Accessions used: Q88XZ3.2, WP_260210480.1, WP_065937617.1, KRN81423.1, HHA6352772.1,
WP_031787941.1, WP_224183614.1, WP_340403060.1, WP_012751038.1, WP_345360685.1, WP_278856784.1,
WP_481737786.1, MGP5079620.1, WP_096798595.1, WP_058235310.1, WP_152230074.1, WP_013582405.1,
WP_251868742.1, WP_415694640.1, WP_485090712.1, and Q0TA78.1 (outgroup).

*AI-assisted (Claude):* Claude suggested and explained possible approaches for choosing the
references: the 77% identity and 97% coverage cut-offs, how to pick the four references and leaving
out MAGs. I reviewed the suggestions, selected the final approach, and ran the BLAST searches and
checked the hits and references myself. The E-value cut-off (1e-5) comes from the Week 2 practical.

### Step 6 – Multiple sequence alignment (Python + manual step on Phylogeny.fr)

A multiple sequence alignment lines up all the sequences so that each column compares the same
position in every protein. Before aligning, I put the 21 sequences downloaded from NCBI into
`scripts/references.fasta`. Then, from the `scripts` folder, run:

```
python 6-CleanHeaders.py
```

This puts the 5 representative proteins, the 20 references and the outgroup together in
`all_sequences.fasta`. It also changes the headers so they have no spaces or special characters
(for example `Group1_outlet_08_seq092` or `Lactiplantibacillus_pentosus_WP_260210480.1`), because
they become the tip labels of the tree, as in the Week 3 practical. The script is written in plain
Python without Biopython, because Windows blocked one of the Biopython files on my computer.

*AI-assisted (Claude):* Claude suggested and explained an approach for reading the FASTA files and
cleaning up the headers. I selected the approach, and adapted, ran and tested the code myself.

Then I made the alignment by hand on Phylogeny.fr ("A la Carte"). I uploaded
`scripts/all_sequences.fasta` and used MUSCLE for the alignment and Gblocks to remove the badly
aligned parts, with the default settings, as in the Week 3 practical. I downloaded both alignments
to `scripts/`: `alignment.aln` (before Gblocks) and `alignment_clean.aln` (after Gblocks). The
alignment had 1579 positions before trimming and 933 after. I only used the trimmed alignment, and
I made the tree in R instead of on Phylogeny.fr (Step 7).

### Step 7 – Phylogenetic tree (R)

Open `scripts/7-PhylogeneticTree.Rmd` in RStudio and run all the chunks.

Neighbour joining is a distance-based method: it builds the tree step by step by joining the
sequences that are closest to each other. The script reads the trimmed alignment
(`alignment_clean.aln`), calculates protein distances with `dist.ml()` using the JTT model, and
builds a neighbour-joining tree with `nj()`. Some branch lengths came out negative, so I set them to
0, as in the Week 3 practical. I rooted the tree with the *E. coli* outgroup using `root()`, and
checked how well each node is supported with 100 bootstrap replicates (`set.seed(123)`). The
representatives are shown in red so they are easy to find. The tree is saved as `tree.png`
(Figure 3) and `tree.nwk` (Newick format).

*AI-assisted (Claude):* Claude suggested and explained using `read.phyDat()`, `dist.ml()` with the
JTT model, `bootstrap.phyDat()` and `prop.clades()`, and colouring the representatives in red. I
selected the approach, and adapted, ran and tested the code myself.

Neighbour joining, rooting with an outgroup and the idea of bootstrap support all come from the
Phylogenetics practical.

## Manual steps

Two parts of the analysis were done by hand on websites rather than with code: the BLASTP searches
in Step 5 (NCBI) and the alignment in Step 6 (Phylogeny.fr). All the settings and choices are
written in those steps above, so they can be repeated.

## Reflection

Looking back, these are the main choices I made and why:

- **Bash for Step 1.** The brief asked for Bash. A simple `for` loop with `sed` only changes the
  header lines, so the DNA itself stays exactly the same.
- **Aligning before calculating distances (Step 2).** `dist.dna()` compares sequences position by
  position, so sequences of different lengths have to be aligned first. I could not use
  Phylogeny.fr for this, because it accepts a maximum of 50 sequences (Week 3 practical) and I had
  100, so I aligned them in R with DECIPHER.
- **Not fixing the number of groups in advance.** I followed the Phylogenetics practical (JC69
  distances, PCoA and k-means) and let the silhouette width decide k. Groups 3, 4 and 5 overlapped
  on the first two PCoA axes, so I also looked at axes 3 and 4, where they separated clearly.
- **Representatives (Step 3).** I chose the most central sequence of each group, so it is the one
  that best represents the group. Each one was also the longest in its group, so none was cut short.
- **ORF prediction (Step 4).** I started from the practical's longest-ORF code and used the
  bacterial genetic code, because the samples are bacteria and all five ORFs start with GTG or TTG
  rather than ATG.
- **References and outgroup (Step 5).** I reported my BLAST cut-offs, as recommended in the Week 2
  practical summary, and tried to choose references from several genera. The outgroup (*E. coli*)
  is outside both phyla in my data (Bacillota and Actinomycetota) but is still a homolog of all
  five proteins.
- **Alignment and tree (Steps 6 and 7).** MUSCLE and Gblocks are the tools from the Week 3 lecture.
  I built the tree in R instead of Phylogeny.fr and iTOL so that the tree, the rooting and the
  bootstrap can all be repeated from code. I used JTT because the tree is built from protein
  sequences.

**Limitations and what I would do differently.** The tree is based on one gene (*rpoB*), so it can
identify the bacteria but cannot show whether a strain carries toxin genes. Neighbour joining is a
simple method and I only used 100 bootstrap replicates; a maximum-likelihood tree with more
replicates, as in the Phylogenetics practical, would give stronger support. If I did this again, I
would also screen the group 2 isolates for enterotoxin genes.

## Use of AI
I used Claude (Anthropic) as an assistant during this project. It explained concepts and methods, 
suggested possible approaches and example code for parts of the analysis, and helped me understand and fix errors.
I selected the approaches, and adapted, ran and tested all the code myself. I also ran all the analyses and checked the code, results and references against the lectures, the practicals and the original sources.

The steps where Claude suggested or explained an approach are marked with 
*AI-assisted (Claude)* in each step above and in the scripts.