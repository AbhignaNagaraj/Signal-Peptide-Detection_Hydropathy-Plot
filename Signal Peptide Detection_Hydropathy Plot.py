from Bio import SeqIO
import matplotlib.pyplot as plt
import os
import csv

# Kyte–Doolittle hydropathy scale
KYTE_DOOLITTLE = {
    'A': 1.8,  'C': 2.5,  'D': -3.5, 'E': -3.5,
    'F': 2.8,  'G': -0.4, 'H': -3.2, 'I': 4.5,
    'K': -3.9, 'L': 3.8,  'M': 1.9,  'N': -3.5,
    'P': -1.6, 'Q': -3.5, 'R': -4.5, 'S': -0.8,
    'T': -0.7, 'V': 4.2,  'W': -0.9, 'Y': -1.3
}


def calculate_hydropathy(sequence, window=9):
    positions, values = [], []
    for i in range(len(sequence) - window + 1):
        window_seq = sequence[i:i+window]
        if any(aa not in KYTE_DOOLITTLE for aa in window_seq):
            continue
        avg = sum(KYTE_DOOLITTLE[aa] for aa in window_seq) / window
        positions.append(i + window // 2 + 1)
        values.append(avg)
    return positions, values


def identify_signal_peptide(sequence, min_len=15, max_len=30, threshold=1.6):
    for length in range(min_len, max_len + 1):
        segment = sequence[:length]
        if any(aa not in KYTE_DOOLITTLE for aa in segment):
            continue
        avg_hydro = sum(KYTE_DOOLITTLE[aa] for aa in segment) / length
        if avg_hydro >= threshold:
            return length, segment, sequence[length:], avg_hydro
    return None, None, sequence, None


def write_fasta(filename, header, sequence):
    with open(filename, "w") as f:
        f.write(f">{header}\n")
        for i in range(0, len(sequence), 60):
            f.write(sequence[i:i+60] + "\n")


def save_hydropathy_plot(sequence, protein_id, sp_len,
                         outdir, window=9, threshold=1.6,
                         fmt="png"):
    positions, values = calculate_hydropathy(sequence, window)

    plt.figure(figsize=(10, 4))
    plt.plot(positions, values, color="blue", label="Hydropathy (KD)")
    plt.axhline(threshold, color="red", linestyle="--",
                label="Signal peptide threshold (1.6)")
    plt.axhline(0, color="gray", linestyle=":")

    if sp_len:
        plt.axvline(sp_len, color="green", linestyle="--",
                    label=f"Cleavage site (pos {sp_len})")
        plt.axvspan(1, sp_len, color="orange", alpha=0.25,
                    label="Signal peptide")

    plt.xlabel("Residue Position")
    plt.ylabel("Average Hydrophobicity")
    plt.title(f"Hydropathy Plot: {protein_id}")
    plt.legend()
    plt.tight_layout()

    filename = os.path.join(outdir, f"{protein_id}_hydropathy.{fmt}")
    plt.savefig(filename, dpi=300)
    plt.close()


def analyze_fasta(fasta_file, outdir="results", plot_format="png"):
    os.makedirs(outdir, exist_ok=True)

    summary_rows = []

    for record in SeqIO.parse(fasta_file, "fasta"):
        seq = str(record.seq)
        protein_id = record.id.replace(" ", "_")

        print(f"\nProcessing: {record.id}")

        sp_len, sp_seq, mature_seq, sp_avg_hydro = identify_signal_peptide(seq)

        if sp_seq:
            sp_detected = "Yes"
            write_fasta(
                os.path.join(outdir, f"{protein_id}_signal_peptide.fasta"),
                f"{record.id}_signal_peptide",
                sp_seq
            )
        else:
            sp_detected = "No"
            sp_len = 0
            sp_avg_hydro = 0.0

        write_fasta(
            os.path.join(outdir, f"{protein_id}_mature_protein.fasta"),
            f"{record.id}_mature_protein",
            mature_seq
        )

        save_hydropathy_plot(
            seq,
            protein_id,
            sp_len,
            outdir,
            fmt=plot_format
        )

        summary_rows.append({
            "Protein_ID": record.id,
            "Sequence_Length": len(seq),
            "Signal_Peptide_Detected": sp_detected,
            "Signal_Peptide_Length": sp_len,
            "Signal_Peptide_Avg_Hydrophobicity": round(sp_avg_hydro, 3),
            "Mature_Protein_Length": len(mature_seq)
        })

    # Write CSV summary
    summary_csv = os.path.join(outdir, "signal_peptide_summary.csv")
    with open(summary_csv, "w", newline="") as csvfile:
        fieldnames = summary_rows[0].keys()
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(summary_rows)

    print(f"\nSummary CSV written to: {summary_csv}")


if __name__ == "__main__":
    fasta_input = "input_proteins.fasta"
    analyze_fasta(fasta_input, outdir="results", plot_format="png")
