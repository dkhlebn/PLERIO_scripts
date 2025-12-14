#!/usr/bin/env python3
import numpy as np
import sys
from collections import defaultdict

def load_target_proteins(protein_list_file):
    target_proteins = set()
    with open(protein_list_file, 'r') as f:
        for line in f:
            protein = line.strip()
            if protein:
                target_proteins.add(protein)
    return target_proteins

def main():
    if len(sys.argv) != 4:
        print("Usage: python script.py <fasta_file> <protein_list.txt> <output.npz>")
        sys.exit(1)
    
    fasta_file, protein_list_file, output_file = sys.argv[1], sys.argv[2], sys.argv[3]
    
    # Load target proteins
    target_proteins = load_target_proteins(protein_list_file)
    
    # Read FASTA and group by protein (only target proteins)
    protein_regions = defaultdict(list)
    current_protein = ""
    
    with open(fasta_file, 'r') as f:
        for line in f:
            if line.startswith('>'): 
                current_protein = line[1:].strip().split('_dom')[0]
                # Skip if protein not in target list
                if current_protein not in target_proteins:
                    current_protein = ""
            elif current_protein:
                protein_regions[current_protein].append(line.strip())
    
    proteins = list(protein_regions.keys())
    
    # First pass: collect all unique gapped 5-mers
    kmer_set = set()
    for region_list in protein_regions.values():
        for region_seq in region_list:
            for j in range(len(region_seq) - 4):
                kmer = region_seq[j:j+5]
                # Generate gapped patterns
                kmer_set.add(kmer[0] + 'X' + kmer[2] + kmer[3] + kmer[4])
                kmer_set.add(kmer[0] + kmer[1] + 'X' + kmer[3] + kmer[4])
                kmer_set.add(kmer[0] + kmer[1] + kmer[2] + 'X' + kmer[4])
    
    patterns = sorted(kmer_set)
    pattern_to_idx = {pattern: idx for idx, pattern in enumerate(patterns)}
    
    # Second pass: count occurrences
    P = np.zeros((len(proteins), len(patterns)), dtype=np.uint16)
    
    for i, protein in enumerate(proteins):
        counter = np.zeros(len(patterns), dtype=np.uint16)
        
        for region_seq in protein_regions[protein]:
            for j in range(len(region_seq) - 4):
                kmer = region_seq[j:j+5]
                
                # Check each gapped pattern
                pattern1 = kmer[0] + 'X' + kmer[2] + kmer[3] + kmer[4]
                pattern2 = kmer[0] + kmer[1] + 'X' + kmer[3] + kmer[4]
                pattern3 = kmer[0] + kmer[1] + kmer[2] + 'X' + kmer[4]
                
                for pattern in [pattern1, pattern2, pattern3]:
                    idx = pattern_to_idx.get(pattern)
                    if idx is not None:
                        counter[idx] += 1
        
        P[i, :] = counter

    np.savez(output_file, matrix=P, proteins=proteins, patterns=patterns)

if __name__ == "__main__":
    main()