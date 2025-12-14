#!/usr/bin/env python3
import argparse
import pandas as pd
import numpy as np
from Bio import SeqIO
from Bio.Seq import Seq
import json
from numba import njit
from tqdm.auto import tqdm

# -----------------------------
# Helper functions
# -----------------------------

def load_counts(counts_file):
    df = pd.read_csv(counts_file, sep=r"\s+", header=None, names=["symbol","count"])
    df["count"] = pd.to_numeric(df["count"], errors="coerce").fillna(0)
    return df

def load_mapping(mapping_file):
    df = pd.read_csv(mapping_file, sep="\t", header=None, names=["ENSG","symbol"])
    return df

def load_bed(bed_file):
    bed = pd.read_csv(bed_file, sep="\t", header=None,
                      names=["chr","start","end","gene_id","dot","strand"])
    return bed

def load_peaks(peaks_file):
    df = pd.read_csv(peaks_file, sep="\t", header=None,
                     names=["chr","start","end","gene_id","dot","strand","seq"])
    peak_dict = {}
    for gid, g in df.groupby("gene_id"):
        peak_dict[gid] = list(zip(g["start"].values, g["end"].values))
    return peak_dict

def build_genome_index(genome_fasta):
    genome = {}
    for rec in SeqIO.parse(genome_fasta, "fasta"):
        genome[rec.id] = str(rec.seq.upper())
    return genome

def extract_gene_sequences(bed, genome):
    g2seq = {}
    for _, row in bed.iterrows():
        chrom, start, end, gid, strand = row["chr"], int(row["start"]), int(row["end"]), row["gene_id"], row["strand"]
        if chrom not in genome:
            continue
        seq = genome[chrom][start:end]
        if strand == "-":
            seq = str(Seq(seq).reverse_complement())
        g2seq[gid] = seq
    return g2seq

def load_top_antitop_kmers(json_file, protein, topn=10):
    data = json.load(open(json_file))
    if protein not in data:
        raise KeyError(f"{protein} not in JSON")
    kmers_scores = data[protein]
    sorted_kmers = sorted(kmers_scores.items(), key=lambda x: x[1], reverse=True)
    top_kmers = [k for k,s in sorted_kmers[:topn]]
    anti_kmers = [k for k,s in sorted_kmers[-topn:]]
    return top_kmers, anti_kmers

# -----------------------------
# Numba accelerated kmer counting
# -----------------------------

@njit
def count_kmers_numba(seq, kmers_list):
    """Counts kmers using njit; seq and kmers_list are uppercase strings."""
    total = 0
    n = len(seq)
    for kmer in kmers_list:
        klen = len(kmer)
        if klen > n:
            continue
        for i in range(n - klen + 1):
            match = True
            for j in range(klen):
                if seq[i+j] != kmer[j]:
                    match = False
                    break
            if match:
                total += 1
    return total

@njit
def count_kmers_normalized_numba(seq, kmers_list):
    total = 0.0
    n = len(seq)
    for kmer in kmers_list:
        klen = len(kmer)
        if klen > n:
            continue
        positions = n - klen + 1
        cnt = 0
        for i in range(positions):
            match = True
            for j in range(klen):
                if seq[i+j] != kmer[j]:
                    match = False
                    break
            if match:
                cnt += 1
        total += cnt / positions
    return total

@njit
def count_kmers_peak_numba(seq, peak_starts, peak_ends, kmers_list):
    """Count k-mers inside/outside peaks (raw counts)."""
    n = len(seq)
    mask = np.zeros(n, dtype=np.bool_)
    for i in range(len(peak_starts)):
        start = max(0, peak_starts[i])
        end = min(n, peak_ends[i])
        for j in range(start, end):
            mask[j] = True

    in_count = 0
    out_count = 0
    for kmer in kmers_list:
        klen = len(kmer)
        if klen > n:
            continue
        for i in range(n - klen + 1):
            match = True
            for j in range(klen):
                if seq[i+j] != kmer[j]:
                    match = False
                    break
            if match:
                # check if all positions are in peak
                in_peak = True
                for j in range(klen):
                    if not mask[i+j]:
                        in_peak = False
                        break
                if in_peak:
                    in_count += 1
                else:
                    out_count += 1
    return in_count, out_count

# -----------------------------
# Main
# -----------------------------

def main(args):
    counts = load_counts(args.counts)
    mapping = load_mapping(args.mapping)
    bed = load_bed(args.gtf_bed)
    genome = build_genome_index(args.genome)
    peak_dict = load_peaks(args.peaks) if args.peaks else {}

    # Merge counts + mapping
    df = counts.merge(mapping, on="symbol", how="left").dropna(subset=["ENSG"]).rename(columns={"ENSG":"gene_id"})

    # Extract sequences
    gene2seq = extract_gene_sequences(bed, genome)
    df["rna_length"] = df["gene_id"].apply(lambda g: len(gene2seq.get(g,"")))

    # RPKM
    total_counts = df["count"].sum()
    df["RPKM"] = df["count"] / df["rna_length"] * 1e9 / total_counts

    # Filter top/bottom 5%
    lower, upper = df["RPKM"].quantile(0.05), df["RPKM"].quantile(0.95)
    df = df[(df["RPKM"] >= lower) & (df["RPKM"] <= upper)].copy()

    # Load top/anti-top kmers
    top_kmers, anti_kmers = load_top_antitop_kmers(args.importance, args.protein, args.topn)
    top_kmers_arr = np.array([list(k) for k in top_kmers])
    anti_kmers_arr = np.array([list(k) for k in anti_kmers])

    # Precompute counts
    n_top, n_anti, n_top_norm, n_anti_norm = [], [], [], []
    n_top_in, n_top_out, n_anti_in, n_anti_out = [], [], [], []

    for gid in tqdm(df["gene_id"], total=len(df)):
        seq = gene2seq.get(gid,"").upper()
        # total raw counts
        n_top.append(count_kmers_numba(seq, top_kmers))
        n_anti.append(count_kmers_numba(seq, anti_kmers))
        # normalized
        n_top_norm.append(count_kmers_normalized_numba(seq, top_kmers))
        n_anti_norm.append(count_kmers_normalized_numba(seq, anti_kmers))
        # peak-aware
        if gid in peak_dict:
            starts = np.array([s for s,e in peak_dict[gid]], dtype=np.int64)
            ends = np.array([e for s,e in peak_dict[gid]], dtype=np.int64)
            top_in, top_out = count_kmers_peak_numba(seq, starts, ends, top_kmers)
            anti_in, anti_out = count_kmers_peak_numba(seq, starts, ends, anti_kmers)
        else:
            top_in, top_out = count_kmers_numba(seq, top_kmers), 0
            anti_in, anti_out = count_kmers_numba(seq, anti_kmers), 0
        n_top_in.append(top_in)
        n_top_out.append(top_out)
        n_anti_in.append(anti_in)
        n_anti_out.append(anti_out)

    # Assign to df
    df["n_top_kmers"] = n_top
    df["n_anti_kmers"] = n_anti
    df["n_top_kmers_norm"] = n_top_norm
    df["n_anti_kmers_norm"] = n_anti_norm
    df["n_top_kmers_in_peak"] = n_top_in
    df["n_top_kmers_out_peak"] = n_top_out
    df["n_anti_kmers_in_peak"] = n_anti_in
    df["n_anti_kmers_out_peak"] = n_anti_out
    df["RNA_in_peak"] = df["gene_id"].apply(lambda g: g in peak_dict)

    # Quartiles
    df["quartile"] = pd.qcut(df["RPKM"], 4, labels=["Q1","Q2","Q3","Q4"])

    # Reorder and save
    out_df = df[["symbol","count","RPKM","quartile","rna_length","RNA_in_peak",
                 "n_top_kmers","n_anti_kmers",
                 "n_top_kmers_norm","n_anti_kmers_norm",
                 "n_top_kmers_in_peak","n_top_kmers_out_peak",
                 "n_anti_kmers_in_peak","n_anti_kmers_out_peak"]]

    out_df.to_csv(args.outcsv, index=False)
    print(f"Saved to {args.outcsv}")

# -----------------------------
if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--counts", required=True)
    parser.add_argument("--mapping", required=True)
    parser.add_argument("--gtf_bed", required=True)
    parser.add_argument("--genome", required=True)
    parser.add_argument("--importance", required=True)
    parser.add_argument("--protein", required=True)
    parser.add_argument("--peaks", default=None, help="Protein peak BED with gene annotation")
    parser.add_argument("--topn", type=int, default=10)
    parser.add_argument("--outcsv", required=True)
    args = parser.parse_args()
    main(args)
