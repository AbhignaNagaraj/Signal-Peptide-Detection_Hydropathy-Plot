Signal Peptide Identification and Hydropathy Analysis Pipeline


📌 Overview

This repository contains a Python-based bioinformatics pipeline for automated signal peptide identification, hydropathy profiling, and sequence parsing of protein sequences.

The pipeline is designed for computational biology and protein engineering workflows and was developed as part of a technical assessment.

For each input protein sequence, the pipeline:

Identifies the native N-terminal signal peptide

Extracts the mature protein sequence

Generates Kyte–Doolittle hydropathy plots

Exports results in FASTA, PNG, and CSV formats


✨ Features

Works with multiple protein sequences

Generalizable signal peptide detection using Kyte–Doolittle hydrophobicity

Automated generation of:

Signal peptide FASTA files

Mature protein FASTA files

Hydropathy plots (PNG/JPEG)

Consolidated CSV summary


Fully offline and reproducible

Suitable for wild-type vs mutant comparison


📂 Repository Structure


├── signal_peptide_pipeline.py      # Main integrated analysis script

├── input_proteins.fasta            # Input protein sequences (FASTA)

├── results/                         # Auto-generated outputs

│   ├── signal_peptide_summary.csv

│   ├── *_hydropathy.png

│   ├── *_signal_peptide.fasta

│   └── *_mature_protein.fasta

└── README.md


🧬 Methodology

Signal Peptide Identification

Signal peptides are identified using an N-terminal sliding-window approach based on average Kyte–Doolittle hydrophobicity.

A hydrophobicity threshold of 1.6 is used, reflecting the minimum hydrophobicity required for efficient ER targeting and signal recognition particle (SRP) binding.

Hydropathy Profiling

Kyte–Doolittle hydropathy plots are generated to visualize:

N-terminal hydrophobic signal peptides

Cleavage sites

Hydrophobicity distribution across the full protein sequence

Sequence Parsing

Detected signal peptides are removed to generate the mature protein sequence, which is exported for downstream analysis.


📥 Input Format

The input must be a plain-text FASTA file containing one or more protein sequences.

Example : input_proteins.fasta (given with the repository)


⚠️ Important

File must be saved as plain text

Only valid amino-acid characters (A–Z)

No formatting characters or rich text


🛠 Requirements

Python 3.9+

Biopython

Matplotlib

Install dependencies

python3 -m pip install biopython matplotlib


▶️ Usage

Run the pipeline using:

python3 signal_peptide_pipeline.py

All outputs will be written automatically to the results/ directory.


📊 Output Files

For each protein sequence:

Hydropathy plot
<ProteinID>_hydropathy.png

Signal peptide FASTA
<ProteinID>_signal_peptide.fasta

Mature protein FASTA
<ProteinID>_mature_protein.fasta

CSV Summary

A consolidated CSV file is generated:
results/signal_peptide_summary.csv
Containing:
Protein ID
Total sequence length
Signal peptide detection status
Signal peptide length
Average signal peptide hydrophobicity
Mature protein length


🧠 Interpretation

Hydrophobic N-terminal peaks (>1.6) indicate signal peptides

Lower hydrophobicity beyond the cleavage site is consistent with soluble mature proteins

CSV summary enables rapid comparison across multiple variants


🚀 Applications

Secreted protein analysis

Recombinant protein expression planning

Signal peptide validation

Protein engineering and mutation analysis

Bioinformatics training and technical assessments


📚 References

Kyte, J. & Doolittle, R.F. (1982). A simple method for displaying the hydropathic character of a protein. Journal of Molecular Biology.

von Heijne, G. (1985). Signal sequences: The limits of variation. Journal of Molecular Biology.


👤 Author

Developed as part of a computational biology / bioinformatics technical assessment.


📄 License

This project is intended for academic, educational, and evaluation purposes.
