Human Mitochondrial DNA (mtDNA) Mutation & Protein Translation Analysis

"Python" (https://img.shields.io/badge/Python-3-blue?logo=python)
"Biopython" (https://img.shields.io/badge/Biopython-Bioinformatics-green)
"NCBI" (https://img.shields.io/badge/Data-NCBI-orange)
"Project" (https://img.shields.io/badge/Field-Computational%20Biology-purple)

## About the Project

This project focuses on genetic variation in human mitochondrial DNA, specifically the MT-CO1 (COX1) gene. Using Python and publicly available sequence data from NCBI, I compared mitochondrial gene sequences, identified nucleotide differences, and examined whether these changes affected the encoded protein.

I chose this project because I wanted to understand how changes in DNA relate to the proteins produced by our cells. Coming from a Zoology background, I had studied biological concepts mainly through textbooks and theoretical coursework. I wanted to gain practical experience working with real biological data and explore how programming can be applied to molecular biology.

## Biological Background

Mitochondria are essential for cellular energy production and contain their own DNA. The MT-CO1 gene encodes cytochrome c oxidase subunit I, a component of Complex IV in the mitochondrial electron transport chain.

Changes in DNA sequences can affect the codons that determine amino acids during protein translation. Some changes are synonymous, meaning the encoded amino acid remains the same, while others are nonsynonymous and result in an amino acid substitution.

## Data Source

Sequence data were retrieved from the NCBI Nucleotide database.

- Organism: Homo sapiens
- Reference accession: NC_012920.1
- Reference mitochondrial genome length: 16,569 bp
- Gene analysed: MT-CO1 (COX1)
- Coding sequence length: 1,542 bp
- Comparison sequences: Five additional human mitochondrial genome records

## Tools and Technologies

- Python 3
- Biopython
- Pandas
- NumPy
- Matplotlib
- Seaborn
- NCBI Nucleotide Database

## Analysis Performed

1. Retrieved the human mitochondrial reference genome from NCBI.
2. Extracted the MT-CO1 coding sequence.
3. Calculated gene length and GC content.
4. Retrieved and compared five additional human mitochondrial sequences.
5. Identified nucleotide differences between the sequences.
6. Translated DNA sequences using the vertebrate mitochondrial genetic code (NCBI translation table 2).
7. Classified codon changes as synonymous or nonsynonymous.
8. Calculated sequence similarity.
9. Generated a pairwise similarity matrix and heatmap.
10. Created nucleotide variation summaries and visualisations.
11. Retrieved available sequence metadata.

## Results

Reference Sequence Analysis

Parameter| Result
Mitochondrial genome length| 16,569 bp
MT-CO1 gene length| 1,542 bp
Guanine (G)| 250
Cytosine (C)| 463
GC content| 46.24%

## Nucleotide Variations

Six unique variable positions were identified across the five comparison sequences.

Position| Reference| Alternative
489| T| C
810| C| T
1059| G| A
1125| C| T
1293| C| T
1353| C| T

The variation at position 1125 was observed in four of the five comparison records.

## Protein Translation

The reference MT-CO1 coding sequence translated into 513 amino acids followed by a terminal stop codon.

All five comparison protein sequences contained 513 amino acids and showed no amino acid differences compared with the reference protein. All identified codon changes were synonymous in this dataset.

Sequence Similarity

Accession| Similarity
PZ630908.1| 99.87%
PZ630907.1| 99.87%
PZ630906.1| 99.87%
PZ534560.1| 99.81%
PZ547866.1| 100.00%

## Visualisations

### 1. Pairwise MT-CO1 Sequence Similarity

![MT-CO1 Similarity Heatmap](./mt_co1_similarity_heatmap.png)

### 2. Nucleotide Variation

![MT-CO1 Nucleotide Variation](./mt_co1_nucleotide_variation_plot.png)

### 3. Synonymous Codon Changes

This chart shows the number of synonymous mutation observations at each codon position across the comparison sequences.

![MT-CO1 Codon Changes](./mt_co1_codon_change_plot.png)

## Project Structure

    human-mtDNA-mutation-analysis/
    ├── data/
    │   ├── reference_sequence.gb
    │   ├── mt_co1_reference.fasta
    │   ├── mt_co1_comparison_sequences.fasta
    │   ├── mt_co1_mutation_summary.csv
    │   ├── mt_co1_nucleotide_variation_summary.csv
    │   ├── mt_co1_sequence_metadata.csv
    │   └── .gitkeep
    ├── mtdna_analysis.py
    ├── requirements.txt
    ├── mt_co1_similarity_heatmap.png
    ├── mt_co1_nucleotide_variation_plot.png
    └── README.md

## Conclusion

The analysis identified six unique nucleotide variation positions in the selected MT-CO1 sequences. Although nucleotide differences were present, none resulted in changes to the encoded amino acid sequence. All identified codon changes were synonymous, and the comparison protein sequences remained identical to the reference.

This work gave me practical experience in retrieving biological sequence data, analysing DNA variations, translating coding sequences, and comparing proteins using Python.

## Limitations

The analysis was based on only five comparison sequences, so the findings cannot be generalised to the wider human population. Synonymous changes are not necessarily biologically neutral, and this analysis does not establish whether any identified variation affects mitochondrial function or is associated with disease.

## Future Work

The analysis could be extended using a larger collection of mitochondrial sequences, additional mitochondrial genes, and further investigation into the functional significance of genetic variations.

---

Project area: Bioinformatics / Computational Biology
Data source: NCBI Nucleotide Database