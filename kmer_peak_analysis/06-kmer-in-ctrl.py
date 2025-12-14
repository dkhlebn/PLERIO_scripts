#!/usr/bin/env python3
import argparse
import pandas as pd
import numpy as np
from Bio import SeqIO
from Bio.Seq import Seq
import json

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

def build_genome_index(genome_fasta):
    genome = {}
    for rec in SeqIO.parse(genome_fasta, "fasta"):
        genome[rec.id] = rec.seq.upper()
    return genome

def extract_gene_sequences(bed, genome):
    """Return dict gene_id -> transcript sequence"""
    g2seq = {}
    for _, row in bed.iterrows():
        chrom = row["chr"]
        start = int(row["start"])
        end = int(row["end"])
        gid = row["gene_id"]
        strand = row["strand"]

        if chrom not in genome:
            continue
        seq = genome[chrom][start:end]
        if strand == "-":
            seq = seq.reverse_complement()
        g2seq[gid] = str(seq)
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

def count_kmers(seq, kmers):
    """Count occurrences (non-unique) of each kmer in seq and sum"""
    seq = seq.upper()
    total = 0
    for k in kmers:
        total += seq.count(k)
    return total


def count_kmers_normalized(seq, kmers):
    """Count kmers normalized by available positions per k-mer"""
    seq = seq.upper()
    total = 0.0
    for kmer in kmers:
        k = len(kmer)
        if len(seq) < k:
            continue
        positions = len(seq) - k + 1
        total += seq.count(kmer) / positions
    return total


def main(args):
    counts = load_counts(args.counts)
    mapping = load_mapping(args.mapping)
    bed = load_bed(args.gtf_bed)
    genome = build_genome_index(args.genome)

    # Map symbols to ENSG
    df = counts.merge(mapping, on="symbol", how="left")
    df = df.dropna(subset=["ENSG"]).rename(columns={"ENSG":"gene_id"})

    # Extract transcript sequences
    gene2seq = extract_gene_sequences(bed, genome)

    # Compute RNA length
    df["rna_length"] = df["gene_id"].apply(lambda g: len(gene2seq.get(g,"")))

    # Calculate RPKM
    total_counts = df["count"].sum()
    df["RPKM"] = df["count"] / df["rna_length"] * 1e9 / total_counts  # counts per kb per million

    # Filter out top 5% and bottom 5% RPKM
    lower = df["RPKM"].quantile(0.05)
    upper = df["RPKM"].quantile(0.95)
    df = df[(df["RPKM"] >= lower) & (df["RPKM"] <= upper)].copy()

    # Load top/anti-top kmers
    top_kmers, anti_kmers = load_top_antitop_kmers(args.importance, args.protein, args.topn)

    # Count kmers
    df["n_top_kmers"] = df["gene_id"].apply(lambda g: count_kmers(gene2seq.get(g,""), top_kmers))
    df["n_anti_kmers"] = df["gene_id"].apply(lambda g: count_kmers(gene2seq.get(g,""), anti_kmers))
    df["n_top_kmers_norm"] = df["gene_id"].apply(lambda g: count_kmers_normalized(gene2seq.get(g,""), top_kmers))
    df["n_anti_kmers_norm"] = df["gene_id"].apply(lambda g: count_kmers_normalized(gene2seq.get(g,""), anti_kmers))

    # Assign quartiles on RPKM
    df["quartile"] = pd.qcut(df["RPKM"], 4, labels=["Q1","Q2","Q3","Q4"])

    # Reorder columns
    out_df = df[["symbol","count","RPKM","quartile","rna_length","n_top_kmers","n_anti_kmers", "n_top_kmers_norm", "n_anti_kmers_norm"]]

    # Save
    out_df.to_csv(args.outcsv, index=False)
    print(f"Saved output to {args.outcsv}")

if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--counts", required=True)
    parser.add_argument("--mapping", required=True)
    parser.add_argument("--gtf_bed", required=True)
    parser.add_argument("--genome", required=True)
    parser.add_argument("--importance", required=True)
    parser.add_argument("--protein", required=True)
    parser.add_argument("--topn", type=int, default=10)
    parser.add_argument("--outcsv", required=True)
    args = parser.parse_args()
    main(args)
