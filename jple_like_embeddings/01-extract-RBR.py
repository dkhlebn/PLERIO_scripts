#!/usr/bin/env python3
import sys
from collections import defaultdict

def extract_flanked_domains(domtblout, fasta, output, flank=15):
    # Load protein sequences
    seqs = {}
    with open(fasta) as f:
        seq_id, seq = "", ""
        for line in f:
            if line.startswith('>'):
                if seq:
                    seqs[seq_id] = seq
                seq_id = line[1:].split()[0]
                seq = ""
            else:
                seq += line.strip()
        if seq:
            seqs[seq_id] = seq

    # Parse domains
    domains = defaultdict(list)
    with open(domtblout) as f:
        for line in f:
            if line.startswith('#'):
                continue
            parts = line.split()
            if len(parts) < 19:
                continue
            protein = parts[3]
            if protein in seqs:
                start, end = int(parts[17]), int(parts[18])
                domains[protein].append((start, end, parts[0]))

    # Write flanked domains
    with open(output, 'w') as out:
        for protein, doms in domains.items():
            seq = seqs[protein]
            for i, (start, end, name) in enumerate(doms):
                flank_start = max(0, start - 1 - flank)
                flank_end = min(len(seq), end + flank)
                out.write(f">{protein}_dom{i+1}_{name}_{start}-{end}\n")
                out.write(f"{seq[flank_start:flank_end]}\n")

if __name__ == "__main__":
    if len(sys.argv) != 4:
        print("Usage: python script.py <domtblout> <fasta> <output.fasta>")
        sys.exit(1)
    extract_flanked_domains(sys.argv[1], sys.argv[2], sys.argv[3])