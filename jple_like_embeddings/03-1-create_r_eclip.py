#!/usr/bin/env python3
import numpy as np
from pathlib import Path
import sys

def main():
    if len(sys.argv) != 4:
        print("Usage: python script.py <peaks_base_dir> <protein_list.txt> <output.npz>")
        sys.exit(1)
    
    peaks_base_dir, protein_list_file, output_file = sys.argv[1:]
    
    # Load target proteins
    with open(protein_list_file) as f:
        target_proteins = {line.strip() for line in f if line.strip()}
    
    kmer_set = set()
    protein_data = {}
    
    # Process both cell lines
    for cell_line in ["HepG2", "K562"]:
        peaks_dir = Path(peaks_base_dir) / cell_line

        for fasta_file in peaks_dir.glob("*.fasta"):
            protein = fasta_file.stem
            if protein not in target_proteins:
                continue
                
            if protein not in protein_data:
                protein_data[protein] = {}
            
            with open(fasta_file) as f:
                seq = ""
                for line in f:
                    if line.startswith('>'):
                        if seq:
                            # Process accumulated sequence
                            for i in range(len(seq) - 6):
                                kmer = seq[i:i+7]
                                kmer_set.add(kmer)
                                # Calculate strength from previous header
                                try:
                                    strength = float(prev_header.split('|')[2][3:]) * float(prev_header.split('|')[3][5:])
                                    if strength > protein_data[protein].get(kmer, 0):
                                        protein_data[protein][kmer] = strength
                                except:
                                    pass
                            seq = ""
                        prev_header = line[1:].strip()
                    else:
                        seq += line.strip()
                
                # Process last sequence
                if seq:
                    for i in range(len(seq) - 6):
                        kmer = seq[i:i+7]
                        kmer_set.add(kmer)
                        try:
                            strength = float(prev_header.split('|')[2][3:]) * float(prev_header.split('|')[3][5:])
                            if strength > protein_data[protein].get(kmer, 0):
                                protein_data[protein][kmer] = strength
                        except:
                            pass
    
    # Create final matrix
    proteins = sorted(protein_data.keys())
    kmers = sorted(kmer_set)
    kmer_idx = {kmer: i for i, kmer in enumerate(kmers)}
    
    matrix = np.zeros((len(proteins), len(kmers)), dtype=np.float32)
    
    for i, protein in enumerate(proteins):
        for kmer, strength in protein_data[protein].items():
            matrix[i, kmer_idx[kmer]] = strength
    
    # Calculate z-scores
    z_matrix = matrix.copy()
    for i in range(matrix.shape[0]):
        row = matrix[i, :]
        mean_val = np.mean(row)
        std_val = np.std(row)
        if std_val > 1e-10:
            z_matrix[i, :] = (row - mean_val) / std_val
        else:
            z_matrix[i, :] = 0
    
    
    np.savez(output_file, matrix=z_matrix, proteins=proteins, kmers=kmers)

if __name__ == "__main__":
    main()