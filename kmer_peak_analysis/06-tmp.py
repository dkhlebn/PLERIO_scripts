#!/usr/bin/env python3
import argparse
import pandas as pd
import numpy as np
from Bio import SeqIO
from tqdm.auto import tqdm
import json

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
    """Return dict gene_id -> list of (start,end) tuples of peaks"""
    df = pd.read_csv(peaks_file, sep="\t", header=None,
                     names=["chr","start","end","gene_id","dot","strand","seq"])
    peak_dict = {gid: list(zip(g["start"], g["end"])) for gid, g in df.groupby("gene_id")}
    return peak_dict

def build_genome_index(genome_fasta):
    genome = {rec.id: rec.seq.upper() for rec in SeqIO.parse(genome_fasta, "fasta")}
    return genome

def extract_gene_sequences(bed, genome):
    g2seq = {}
    for _, row in bed.iterrows():
        chrom, start, end, gid, strand = row["chr"], int(row["start"]), int(row["end"]), row["gene_id"], row["strand"]
        if chrom not in genome: continue
        seq = genome[chrom][start:end]
        if strand == "-": seq = seq.reverse_complement()
        g2seq[gid] = str(seq)
    return g2seq

def load_top_antitop_kmers(json_file, protein, topn=10):
    data = json.load(open(json_file))
    if protein not in data: raise KeyError(f"{protein} not in JSON")
    kmers_scores = data[protein]
    sorted_kmers = sorted(kmers_scores.items(), key=lambda x: x[1], reverse=True)
    top_kmers = [k for k,s in sorted_kmers[:topn]]
    anti_kmers = [k for k,s in sorted_kmers[-topn:]]
    return top_kmers, anti_kmers

def count_kmers_fast(seq, kmers):
    """Count occurrences of each k-mer using sliding window."""
    seq = seq.upper()
    total = 0
    for k in kmers:
        kl = len(k)
        if len(seq) < kl: continue
        total += sum(seq[i:i+kl] == k for i in range(len(seq)-kl+1))
    return total

def count_kmers_normalized(seq, kmers):
    seq = seq.upper()
    total = 0.0
    for k in kmers:
        kl = len(k)
        if len(seq) < kl: continue
        total += sum(seq[i:i+kl] == k for i in range(len(seq)-kl+1)) / (len(seq)-kl+1)
    return total

def count_kmers_peak_vectorized(seq, peak_positions, kmers):
    """Use boolean mask for in/out peak k-mer counts without creating new strings."""
    seq = seq.upper()
    seq_len = len(seq)
    mask = np.zeros(seq_len, dtype=bool)
    for start,end in peak_positions:
        mask[max(0,start):min(seq_len,end)] = True

    # precompute all kmers positions
    in_count = out_count = 0
    for k in kmers:
        kl = len(k)
        if seq_len < kl: continue
        windows = [seq[i:i+kl] for i in range(seq_len-kl+1)]
        for i,w in enumerate(windows):
            if w == k:
                # position belongs to in/out peak?
                if mask[i:i+kl].all(): in_count += 1
                else: out_count += 1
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

    df = counts.merge(mapping, on="symbol", how="left").dropna(subset=["ENSG"]).rename(columns={"ENSG":"gene_id"})
    gene2seq = extract_gene_sequences(bed, genome)

    df["rna_length"] = df["gene_id"].apply(lambda g: len(gene2seq.get(g,"")))
    total_counts = df["count"].sum()
    df["RPKM"] = df["count"] / df["rna_length"] * 1e9 / total_counts
    lower, upper = df["RPKM"].quantile(0.05), df["RPKM"].quantile(0.95)
    df = df[(df["RPKM"] >= lower) & (df["RPKM"] <= upper)].copy()

    top_kmers, anti_kmers = load_top_antitop_kmers(args.importance, args.protein, args.topn)

    # vectorized counts
    n_top = []
    n_anti = []
    n_top_norm = []
    n_anti_norm = []
    n_top_in = []
    n_top_out = []
    n_anti_in = []
    n_anti_out = []

    for gid in tqdm(df["gene_id"], total=len(df)):
        seq = gene2seq.get(gid,"")
        n_top.append(count_kmers_fast(seq, top_kmers))
        n_anti.append(count_kmers_fast(seq, anti_kmers))
        n_top_norm.append(count_kmers_normalized(seq, top_kmers))
        n_anti_norm.append(count_kmers_normalized(seq, anti_kmers))

        if gid in peak_dict:
            in_top, out_top = count_kmers_peak_vectorized(seq, peak_dict[gid], top_kmers)
            in_anti, out_anti = count_kmers_peak_vectorized(seq, peak_dict[gid], anti_kmers)
        else:
            in_top, out_top = count_kmers_fast(seq, top_kmers), 0
            in_anti, out_anti = count_kmers_fast(seq, anti_kmers), 0

        n_top_in.append(in_top)
        n_top_out.append(out_top)
        n_anti_in.append(in_anti)
        n_anti_out.append(out_anti)

    df["n_top_kmers"] = n_top
    df["n_anti_kmers"] = n_anti
    df["n_top_kmers_norm"] = n_top_norm
    df["n_anti_kmers_norm"] = n_anti_norm
    df["n_top_kmers_in_peak"] = n_top_in
    df["n_top_kmers_out_peak"] = n_top_out
    df["n_anti_kmers_in_peak"] = n_anti_in
    df["n_anti_kmers_out_peak"] = n_anti_out

    df["quartile"] = pd.qcut(df["RPKM"], 4, labels=["Q1","Q2","Q3","Q4"])
    df["RNA_in_peak"] = df["gene_id"].apply(lambda g: g in peak_dict)

    out_cols = ["symbol","count","RPKM","quartile","rna_length","RNA_in_peak",
                "n_top_kmers","n_anti_kmers","n_top_kmers_norm","n_anti_kmers_norm",
                "n_top_kmers_in_peak","n_top_kmers_out_peak","n_anti_kmers_in_peak","n_anti_kmers_out_peak"]

    df[out_cols].to_csv(args.outcsv, index=False)
    print(f"Saved output to {args.outcsv}")


# -----------------------------
if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--counts", required=True)
    parser.add_argument("--mapping", required=True)
    parser.add_argument("--gtf_bed", required=True)
    parser.add_argument("--genome", required=True)
    parser.add_argument("--importance", required=True)
    parser.add_argument("--protein", required=True)
    parser.add_argument("--peaks", default=None)
    parser.add_argument("--topn", type=int, default=10)
    parser.add_argument("--outcsv", required=True)
    args = parser.parse_args()
    main(args)
