import os
import glob
import json
import subprocess
import pandas as pd
from collections import defaultdict

GENOME_FA = "hg38.fna"
WEIGHTS_FILE = "K562_singleprot_linreg_weights.json"
hepg2_weights_file = "HepG2_singleprotein_weights.json"
ECLIP_DIR = "./eCLIP_peaks"
EXTERNAL_DIR = "./clipdb_data"
MERGED_ECLIP_DIR = "./merged_eCLIP"
SCORES_DIR = "./scores"
STRATIFIED_DIR = "./stratified"

def calculate_region_score(sequence, kmer_weights, kmer_len):
    region_score = 0.0
    seq_len = len(sequence)
    for i in range(seq_len - kmer_len + 1):
        kmer = sequence[i:i + kmer_len]
        if not set(kmer).issubset({'A', 'C', 'G', 'T'}):
            continue
        region_score += kmer_weights.get(kmer, 0.0)
    return region_score


def score_peaks(bed_file, output_prefix, protein_weights, kmer_lengths):
    fasta_file = f"{output_prefix}.fa"
    scored_bed = f"{output_prefix}.scored.bed"
    subprocess.run(
        ["bedtools", "getfasta", "-fi", GENOME_FA, "-bed", bed_file, "-fo", fasta_file],
        check=True
    )
    scores = []
    current_seq = ""
    with open(fasta_file) as f:
        for line in f:
            if line.startswith('>'):
                if current_seq:
                    total_score = 0.0
                    for k in kmer_lengths:
                        total_score += calculate_region_score(
                            current_seq,
                            protein_weights[f"{k}mer"],
                            k
                        )
                    scores.append(total_score)
                    current_seq = ""
                continue
            current_seq += line.strip().upper()
        if current_seq:
            total_score = 0.0
            for k in kmer_lengths:
                total_score += calculate_region_score(
                    current_seq,
                    protein_weights[f"{k}mer"],
                    k
                )
            scores.append(total_score)
    with open(bed_file) as bed_in, open(scored_bed, 'w') as bed_out:
        for i, line in enumerate(bed_in):
            if i >= len(scores):
                break
            parts = line.strip().split('\t')
            chrom, start, end = parts[0], parts[1], parts[2]
            bed_out.write(f"{chrom}\t{start}\t{end}\t{scores[i]}\n")
    os.remove(fasta_file)


os.makedirs(SCORES_DIR, exist_ok=True)
os.makedirs(STRATIFIED_DIR, exist_ok=True)
with open(WEIGHTS_FILE, "r") as f:
    weights_data = json.load(f)
model_weights_df = pd.DataFrame(weights_data)
with open(hepg2_weights_file, "r") as f:
    weights_data = json.load(f)
hepg2_weights = pd.DataFrame(weights_data)

protein_kmer_weights = defaultdict(lambda: defaultdict(dict))

for kmer, row in model_weights_df.iterrows():
    kmer_len = len(kmer)
    for protein, weight in row.items():
        if pd.isna(weight):
            continue
        protein_kmer_weights[protein][f"{kmer_len}mer"][kmer] = float(weight)
for kmer, row in hepg2_weights.iterrows():
    kmer_len = len(kmer)
    for protein, weight in row.items():
        if pd.isna(weight):
            continue
        if protein not in protein_kmer_weights:
            protein_kmer_weights[protein][f"{kmer_len}mer"][kmer] = float(weight)

processed_proteins = {os.path.basename(f).split('.')[0]
                     for f in glob.glob(os.path.join(MERGED_ECLIP_DIR, "*.bed"))}

for protein in sorted(processed_proteins):
    print(f"Processing {protein}...")
    if protein not in protein_kmer_weights:
        continue
    protein_weights = protein_kmer_weights[protein]
    kmer_lengths = [3,5]
    eclip_file = os.path.join(MERGED_ECLIP_DIR, f"{protein}.merged_eCLIP.bed")
    score_peaks(
        bed_file=eclip_file,
        output_prefix=os.path.join(SCORES_DIR, f"{protein}.eCLIP"),
        protein_weights=protein_weights,
        kmer_lengths=kmer_lengths
    )
    for protocol in ["PAR-CLIP", "HITS-CLIP", "iCLIP"]:
        ext_file = os.path.join(EXTERNAL_DIR, f"{protein}.{protocol}.merged.bed")
        if os.path.exists(ext_file):
            score_peaks(
                bed_file=ext_file,
                output_prefix=os.path.join(SCORES_DIR, f"{protein}.{protocol}"),
                protein_weights=protein_weights,
                kmer_lengths=kmer_lengths
            )
        else:
            print(f"  No {protocol} data available for {protein}")

for protein in sorted(processed_proteins):
    if protein not in protein_kmer_weights:
        continue
    protein_weights = protein_kmer_weights[protein]
    kmer_lengths = [3,5]
    if not kmer_lengths:
        continue
    for protocol in ["PAR-CLIP", "HITS-CLIP", "iCLIP"]:
        eclip_file = os.path.join(MERGED_ECLIP_DIR, f"{protein}.merged_eCLIP.bed")
        ext_file = os.path.join(EXTERNAL_DIR, f"{protein}.{protocol}.merged.bed")
        print(f"Stratifying peaks for {protein} ({protocol})...")
        base_prefix = os.path.join(STRATIFIED_DIR, f"{protein}.{protocol}")
        common_bed = base_prefix + ".common.bed"
        eclip_only_bed = base_prefix + ".eclip_only.bed"
        ext_only_bed = base_prefix + ".ext_only.bed"
        subprocess.run(
            f"bedtools intersect -a {eclip_file} -b {ext_file} > {common_bed}",
            shell=True, check=True
        )
        subprocess.run(
            f"bedtools intersect -a {eclip_file} -b {ext_file} -v > {eclip_only_bed}",
            shell=True, check=True
        )
        subprocess.run(
            f"bedtools intersect -a {ext_file} -b {eclip_file} -v > {ext_only_bed}",
            shell=True, check=True
        )
        for group_name, bed_file in [
            ("common", common_bed),
            ("eclip_only", eclip_only_bed),
            ("ext_only", ext_only_bed)
        ]:
            if os.path.exists(bed_file) and os.path.getsize(bed_file) > 0:
                score_peaks(
                    bed_file=bed_file,
                    output_prefix=base_prefix + f".{group_name}",
                    protein_weights=protein_weights,
                    kmer_lengths=kmer_lengths
                )
            else:
                print(f"  Skipping {group_name} group (empty or missing)")
