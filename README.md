# mystery-meat

Bioinformatic analysis of an unidentified protein-coding DNA region sequenced from 100 bacterial isolates collected from meat samples at 8 fast-food outlets in Bristol. The aim is to work out how many distinct sequence groups are present, which protein the region encodes, which bacterial taxa the groups represent and which outlets may be implicated.

## Summary of results:
- the 100 sequences fall into 5 clusters (k-means with wilhouette analysis)
- BLASTp identifies the encoded protein as DNA-directed RNA polymerase subunit beta (RpoB)
- four clusters group with taxa not linked to food poisoning. Cluster 4 groups with _Staphylococcus aureus_ and is found only at outlet_01 and outlet_02

## Software and dependencies
- Bash v3.2.57 - awk
- R v4.5.3 - Biostrings, DECIPHER, ape, ggplot2, cluster
- Python v3.12.5 - biopython
- NCBI BLASTp (web interface)
- Phylogeny.fr v2.0 (custom pipeline) - MAFFT v7.526, ClipKit v2.11.4, IQ-Tree v2.4.0

## How to reproduce the analysis:

### Step 1: Prepare the data (Bash)
- Open 01_combining_files.sh in bash
- This script merges all FASTA files into all_sequences.fasta and adds the outlet name to each header (>outlet_01|original_header)

### Step 2: Cluster the sequences and selected representatives (R)
- Open 02_identifying_clustering.Rmd in RStudio
- This script aligns the sequences (DECIPHER::AlignSeqs)
- It then calculates pairwise distances (ape::dist.dna, model = "N", the number of nucleotide differences)
- It runs PCoA (cmdscale, 10 axes) and plots PCoA1 against PCoA2 coloured by outlet
- It runs k-means (nstart = 25) for k = 2 to 10 on the 10 PCoA coordinates and calculates the mean silhouette width for each k
- It selects the k with the highest mean silhouette width (k = 5), reruns k-means and plots the clusters
- It selects one representative per cluster (the sequence with the lowest mean pairwise distance to the other sequences in its cluster) and writes sequence_representatives.fasta

### Step 3: Predict and translate ORFs (Python)
- Open 03_orf_translation.py in Python or VSCode
- Each representative is translated in the three forward reading frames using the standard genetic code
- Each translation is split at stop codons and the longest stretch is kept as the ORF
- Output is ORFs_protein.fasta

### Step 4: BLASTp search (manual)
- Go to the NCBI BLAST web interface and choose Protein BLAST (blastp)
- Paste each of the five sequences from ORFs_protein.fasta
- Database: non-redundant protein sequences (nr). All other settings: defaults
- Run the search, filter for hits with >80% identity and >80% query coverage
- For every query, the top hit was DNA-directed RNA polymerase subunit beta (RpoB) (E-value 0.0, 100% query coverage, 90.37% to 99.83% identity)

### Step 5: Choose references and an outgroup (manual)
- Choose four sequences for each representative, using identity, taxonomic identity and annotation to guide the choice, aiming for taxonomic breadth.
- Only one reference per genus was kept where possible, so close relatives with a genus (including other _Staphylococcus_ species) were not included
- Download each reference protein sequence from NCBI (FASTA)
- Download the outgroup sequence, _Salmonella anatum_ RpoB (AUB29596.1) - _Gammaproteobacterium,_ whereas the clusters belong to _Bacillota_ and _Actinomycetota_
- Combine the 5 representatives, 20 references and the outgroup in one FASTA file = representative_reference_outgroup_seqs.fasta

### Step 6: Build the phylogenetic tree (manual)
- Go to phylogeny.fr and choose the "A la carte" mode
- Edit representative_reference_outgroup_seqs.fasta - remove extra info other than organism name and accession number and change spaces into "_"
- Upload representative_reference_outgroup_seqs.fasta
- Set up the pipeline: alignment with MAFFT --> alignment trimming with ClipKit --> tree inference with IQ-Tree
- Run, root the tree on _Salmonella anatum_ and colour the tips by cluster. Save the image
- Download alignment, trimmed alignment and the tree (Newick)

## Rationale:

### Bash and awk for data preparation
- Merging the fasta files together in a script keeps the step reproducible and less time-consuming.
- Prefixing each header with the outlet name keeps the origin of every sequence known for later steps

### Alignment before distances (DECIPHER)
- Distances between sequences are only meaningful is the positions can be compared, so the sequences have to be aligned first

### Number of nuceotide differences as the distance (ape)
- The sequences come from the same gene so counting the differences is easily interpretable and does not need an evolutionary model

### PCoA
- We can visualise the structure of the dataset on a distance matrix
- Ten axes were kept for clustering so that the structure beyond the first two axes was not lost

### K-means with silhouette analysis
- K-means needs the number of clusters in advance and silhouette width is an objective way to choose it rather than visually (k = 3)
- K-means was run 25 times from different starting points (nstart = 25) to avoid a poor local optimum

### Medoid representatives
- Choosing the most central sequence in its cluster (lowest mean distance to others) means the sequence is most likely to represent the whole cluster the best

### Longest ORF in three forward frames (Python)
- The region is known to be protein-coding, so the longest stop-free stretch is the most likely coding sequence
- We didn't search for the reverse strand as the representatives gave near-full-length RpoB matches at 100% query coverage on the forward strand
- The translated proteins begin with L or V rather than M due to the use of alternative start codons using the standard genetic code

### BLASTp rather than BLASTn
- Protein sequences are more conserved than DNA, so protein searches are more sensitive for finding relates taxa and RpoB is highly conserved across bacteria

### Filtering references at 80% identity and coverage
- This keeps close homologues that align across most of the query and doesn't show distant mathces that would degrade the alignment

### _Salmonella anatum_ as the outgroup
- Its RpoB is similar enough to align but comes from a lineage clearly outside of the five clusters, so it can root the tree

### Phylogeny.fr with Mafft, ClipKit and IQ-Tree
- Mafft is a standard and accurate aligner
- ClipKit removes poorly aligned columns
- IQ-Tree gives maximum-likelihood trees with bootstrap support
- Using the web pipeline makes the workflow accessible
