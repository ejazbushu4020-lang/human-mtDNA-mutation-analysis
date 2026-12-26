from Bio import Entrez
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

# Identify ourselves to NCBI
Entrez.email = "ejazbushu4020@gmail.com"

# Reference genome accession number
accession = "NC_012920.1"

# Retrieve the reference genome from NCBI
print("Connecting to NCBI...")

handle = Entrez.efetch(
    db="nuccore",
    id=accession,
    rettype="gb",
    retmode="text"
)

# Read the downloaded sequence record
record = SeqIO.read(handle, "genbank")

# Close the connection
handle.close()

# Display basic information
print("Download successful!")
print("Organism:", record.annotations["organism"])
print("Sequence length:", len(record.seq))

# Save the reference genome
output_file = "data/reference_sequence.gb"

SeqIO.write(record, output_file, "genbank")

print("Reference sequence saved successfully!")

# Extract the MT-CO1 coding sequence (CDS)

print("\nSearching for the MT-CO1 coding sequence...")

# Find the COX1 coding sequence in the reference genome
for feature in record.features:

    if feature.type == "CDS":

        gene_name = feature.qualifiers.get("gene", [""])[0]

        if gene_name == "COX1":

            # Extract the coding sequence
            co1_sequence = feature.extract(record.seq)

            # Display information
            print("Gene found:", gene_name)
            print("Gene length:", len(co1_sequence), "bases")

            # Save the gene sequence
            output_file = "data/mt_co1_reference.fasta"

            gene_record = record[:0]
            gene_record.id = "Human_MT-CO1"
            gene_record.description = "Human mitochondrial COI reference coding sequence"
            gene_record.seq = co1_sequence

            SeqIO.write(gene_record, output_file, "fasta")

            print("MT-CO1 sequence saved successfully!")

            break

        # Calculate GC content of the MT-CO1 gene

print("\nCalculating GC content...")

# Convert the DNA sequence into uppercase letters
sequence = str(co1_sequence).upper()

# Count the G and C bases
guanine_count = sequence.count("G")
cytosine_count = sequence.count("C")

# Calculate total G and C bases
gc_count = guanine_count + cytosine_count

# Calculate GC percentage
gc_percentage = (gc_count / len(sequence)) * 100

# Display the results
print("Guanine (G):", guanine_count)
print("Cytosine (C):", cytosine_count)
print("Total G + C:", gc_count)
print("GC content:", round(gc_percentage, 2), "%")

# Search NCBI for additional human COX1 sequences

print("\nSearching NCBI for human COX1 sequences...")

search_handle = Entrez.esearch(
    db="nuccore",
    term="Homo sapiens[Organism] AND COX1[Gene] AND mitochondrion[filter]",
    retmax=5
)

search_results = Entrez.read(search_handle)

search_handle.close()

# Get the sequence record IDs
sequence_ids = search_results["IdList"]

print("Number of records found:", len(sequence_ids))
print("Record IDs:", sequence_ids)

# Retrieve the five sequence records from NCBI

print("\nRetrieving sequence records...")

fetch_handle = Entrez.efetch(
    db="nuccore",
    id=sequence_ids,
    rettype="gb",
    retmode="text"
)

# Read all five records
records = list(SeqIO.parse(fetch_handle, "genbank"))

fetch_handle.close()

# Display information about each record
for record in records:

    print("\nAccession:", record.id)
    print("Description:", record.description)
    print("Sequence length:", len(record.seq))
    print("Organism:", record.annotations.get("organism", "Unknown"))

    # Extract MT-CO1 from all five human mitochondrial genomes

print("\nExtracting MT-CO1 from the five records...")

co1_records = []

for record in records:

    for feature in record.features:

        if feature.type == "CDS":

            gene_name = feature.qualifiers.get("gene", [""])[0]

            if gene_name == "COX1":

                co1_sequence = feature.extract(record.seq)
                sequence = str(co1_sequence).upper()

                if len(sequence) != 1542:
                    print("Skipping", record.id, "- unexpected sequence length:", len(sequence))
                    break

                if len(sequence) % 3 != 0:
                    print("Skipping", record.id, "- sequence length is not divisible by 3")
                    break

                if any(base not in "ATGC" for base in sequence):
                    print("Skipping", record.id, "- ambiguous or invalid bases found")
                    break

                gene_record = SeqRecord(
                    co1_sequence,
                    id=record.id,
                    description="Human mitochondrial MT-CO1"
                )

                co1_records.append(gene_record)

                print("Accession:", record.id)
                print("MT-CO1 length:", len(co1_sequence), "bases")
                print("Sequence validation: Passed")

                break

# Save all extracted sequences in one FASTA file

output_file = "data/mt_co1_comparison_sequences.fasta"

SeqIO.write(co1_records, output_file, "fasta")

print("\nExtracted sequences:", len(co1_records))
print("Sequences saved successfully!")

# Compare MT-CO1 sequences with the reference sequence

print("\nComparing sequences with the reference...")

# Load the original reference sequence
reference_record = SeqIO.read(
    "data/mt_co1_reference.fasta",
    "fasta"
)

reference_sequence = str(reference_record.seq).upper()

# Load the five comparison sequences
comparison_records = list(
    SeqIO.parse("data/mt_co1_comparison_sequences.fasta", "fasta")
)

# Compare each sequence with the reference
for record in comparison_records:

    comparison_sequence = str(record.seq).upper()

    differences = []

    for position, (reference_base, comparison_base) in enumerate(
        zip(reference_sequence, comparison_sequence), start=1
    ):

        if reference_base != comparison_base:

            differences.append(
                (position, reference_base, comparison_base)
            )

    print("\nAccession:", record.id)
    print("Total nucleotide differences:", len(differences))
    print("First 10 differences:", differences[:10])

    # Translate the reference MT-CO1 DNA sequence

print("\nTranslating the reference MT-CO1 sequence...")

# Translate using the vertebrate mitochondrial genetic code
reference_protein = reference_record.seq.translate(table=2)

# Display the protein sequence information
print("Reference protein length:", len(reference_protein), "amino acids")
print("Reference protein sequence:")
print(reference_protein)

# Translate and compare all MT-CO1 protein sequences

print("\nTranslating comparison MT-CO1 sequences...")

# Read the comparison DNA sequences
co1_records = list(SeqIO.parse(
    "data/mt_co1_comparison_sequences.fasta",
    "fasta"
))

# Translate the reference sequence without the stop symbol
reference_protein = reference_record.seq.translate(table=2)
reference_protein = str(reference_protein).rstrip("*")

# Translate and compare each sequence
for record in co1_records:

    # Translate using vertebrate mitochondrial genetic code
    comparison_protein = record.seq.translate(table=2)
    comparison_protein = str(comparison_protein).rstrip("*")

    # Count amino acid differences
    protein_differences = 0

    for reference_amino_acid, comparison_amino_acid in zip(
        reference_protein, comparison_protein
    ):
        if reference_amino_acid != comparison_amino_acid:
            protein_differences += 1

    print("\nAccession:", record.id)
    print("Protein length:", len(comparison_protein))
    print("Amino acid differences:", protein_differences)

    # Identify synonymous nucleotide differences at the codon level

print("\nIdentifying synonymous mutations...")

# Convert the reference DNA sequence into a string
reference_dna = str(reference_record.seq).upper()

for record in co1_records:

    comparison_dna = str(record.seq).upper()

    print("\nAccession:", record.id)

    # Examine each codon
    for position in range(0, len(reference_dna), 3):

        reference_codon = reference_dna[position:position + 3]
        comparison_codon = comparison_dna[position:position + 3]

        # Check whether the codons are different
        if reference_codon != comparison_codon:

            # Translate both codons
            reference_amino_acid = str(
                reference_record.seq[position:position + 3].translate(table=2)
            )

            comparison_amino_acid = str(
                record.seq[position:position + 3].translate(table=2)
            )

            print("Codon position:", position // 3 + 1)
            print("Reference codon:", reference_codon)
            print("Comparison codon:", comparison_codon)
            print("Reference amino acid:", reference_amino_acid)
            print("Comparison amino acid:", comparison_amino_acid)

            if reference_amino_acid == comparison_amino_acid:
                print("Classification: Synonymous")
            else:
                print("Classification: Nonsynonymous")

            print("-------------------------")

            # Calculate percentage similarity with the reference sequence

print("\nCalculating sequence similarity...")

reference_dna = str(reference_record.seq).upper()

for record in co1_records:

    comparison_dna = str(record.seq).upper()

    matching_bases = 0

    for reference_base, comparison_base in zip(
        reference_dna, comparison_dna
    ):
        if reference_base == comparison_base:
            matching_bases += 1

    similarity = (matching_bases / len(reference_dna)) * 100

    print("\nAccession:", record.id)
    print("Matching bases:", matching_bases)
    print("Sequence similarity:", round(similarity, 2), "%")

    # Create a pairwise sequence similarity matrix

import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

print("\nCreating pairwise sequence similarity matrix...")

# Combine the reference and comparison sequences
all_sequences = [reference_record] + co1_records

# Create labels for the matrix
sequence_names = ["Reference"]

for record in co1_records:
    sequence_names.append(record.id)

# Create an empty similarity matrix
similarity_matrix = []

for sequence_a in all_sequences:

    row = []

    for sequence_b in all_sequences:

        dna_a = str(sequence_a.seq).upper()
        dna_b = str(sequence_b.seq).upper()

        matching_bases = 0

        for base_a, base_b in zip(dna_a, dna_b):
            if base_a == base_b:
                matching_bases += 1

        similarity = (matching_bases / len(dna_a)) * 100

        row.append(round(similarity, 2))

    similarity_matrix.append(row)

# Convert the matrix into a DataFrame
similarity_df = pd.DataFrame(
    similarity_matrix,
    index=sequence_names,
    columns=sequence_names
)

print(similarity_df)

# Create the heatmap
plt.figure(figsize=(10, 8))

sns.heatmap(
    similarity_df,
    annot=True,
    fmt=".2f",
    cmap="YlGnBu",
    vmin=99,
    vmax=100
)

plt.title("Pairwise MT-CO1 Sequence Similarity (%)")
plt.tight_layout()

# Save the heatmap
plt.savefig("mt_co1_similarity_heatmap.png", dpi=300)


# Create a mutation summary table

print("\nCreating mutation summary table...")

mutation_data = []

reference_dna = str(reference_record.seq).upper()

for record in co1_records:

    comparison_dna = str(record.seq).upper()

    for position in range(0, len(reference_dna), 3):

        reference_codon = reference_dna[position:position + 3]
        comparison_codon = comparison_dna[position:position + 3]

        if reference_codon != comparison_codon:

            reference_amino_acid = str(
                reference_record.seq[position:position + 3].translate(table=2)
            )

            comparison_amino_acid = str(
                record.seq[position:position + 3].translate(table=2)
            )

            if reference_amino_acid == comparison_amino_acid:
                classification = "Synonymous"
            else:
                classification = "Nonsynonymous"

            mutation_data.append({
                "Accession": record.id,
                "Codon Position": position // 3 + 1,
                "Reference Codon": reference_codon,
                "Comparison Codon": comparison_codon,
                "Reference Amino Acid": reference_amino_acid,
                "Comparison Amino Acid": comparison_amino_acid,
                "Classification": classification
            })

# Convert the mutation data into a DataFrame
mutation_df = pd.DataFrame(mutation_data)

# Display the mutation summary
print(mutation_df)

# Save the mutation summary as a CSV file
mutation_df.to_csv(
    "data/mt_co1_mutation_summary.csv",
    index=False
)

print("\nMutation summary saved successfully.")

# Analyse the distribution of nucleotide variations

print("\nAnalysing nucleotide variation distribution...")

# Create a dictionary to store variations
mutation_positions = {}

for record in co1_records:

    comparison_dna = str(record.seq).upper()

    for position, (reference_base, comparison_base) in enumerate(
        zip(reference_dna, comparison_dna), start=1
    ):

        if reference_base != comparison_base:

            mutation_key = (
                position,
                reference_base,
                comparison_base
            )

            if mutation_key not in mutation_positions:
                mutation_positions[mutation_key] = []

            mutation_positions[mutation_key].append(record.id)

# Organise the results into a table
variation_data = []

for mutation_key, accessions in mutation_positions.items():

    position, reference_base, comparison_base = mutation_key

    variation_data.append({
        "Nucleotide Position": position,
        "Reference Base": reference_base,
        "Alternative Base": comparison_base,
        "Number of Sequences": len(accessions),
        "Accessions": ", ".join(accessions)
    })

variation_df = pd.DataFrame(variation_data)

# Sort variations by nucleotide position
variation_df = variation_df.sort_values(
    by="Nucleotide Position"
)

print(variation_df)

# Save the variation summary
variation_df.to_csv(
    "data/mt_co1_nucleotide_variation_summary.csv",
    index=False
)

print("\nNucleotide variation summary saved successfully.")

# Visualise nucleotide variation across MT-CO1

print("\nCreating nucleotide variation plot...")

plt.figure(figsize=(12, 5))

plt.bar(
    variation_df["Nucleotide Position"],
    variation_df["Number of Sequences"],
    width=25
)

plt.xlabel("Nucleotide Position")
plt.ylabel("Number of Sequences with Variation")
plt.title("Distribution of Nucleotide Variations in MT-CO1")

plt.xticks(variation_df["Nucleotide Position"])

plt.tight_layout()

# Save the plot
plt.savefig(
    "mt_co1_nucleotide_variation_plot.png",
    dpi=300
)

print("Nucleotide variation plot saved successfully.")

# Verify metadata of the five comparison sequences

print("\nVerifying comparison sequence metadata...")

metadata_data = []

for record in co1_records:
    handle = Entrez.efetch(
        db="nuccore",
        id=record.id,
        rettype="gb",
        retmode="text"
    )

    genbank_record = SeqIO.read(handle, "genbank")
    handle.close()

    source_feature = next(
        (feature for feature in genbank_record.features
         if feature.type == "source"),
        None
    )

    qualifiers = source_feature.qualifiers if source_feature else {}

    organism = qualifiers.get("organism", ["Not available"])[0]
    country = qualifiers.get("country", ["Not available"])[0]
    collection_date = qualifiers.get("collection_date", ["Not available"])[0]
    isolate = qualifiers.get("isolate", ["Not available"])[0]

    print("\nAccession:", record.id)
    print("Organism:", organism)
    print("Country:", country)
    print("Collection date:", collection_date)
    print("Isolate:", isolate)

    metadata_data.append({
        "Accession": record.id,
        "Organism": organism,
        "Country": country,
        "Collection Date": collection_date,
        "Isolate": isolate
    })

metadata_df = pd.DataFrame(metadata_data)

metadata_df.to_csv(
    "data/mt_co1_sequence_metadata.csv",
    index=False
)

print("\nMetadata verification file saved successfully.")
