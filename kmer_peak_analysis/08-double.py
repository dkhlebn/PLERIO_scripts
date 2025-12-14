#!/usr/bin/env python3
"""
kmer_peak_feature_pipeline.py

Now adds option --ann to get transcript lengths from annotation file.
"""

import argparse
import json
from collections import defaultdict
import csv
import os
from tqdm.auto import tqdm
# ---------------------- utilities ----------------------

def parse_ensg2symb(path):
    d = {}
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split()
            if len(parts) >= 2:
                d[parts[0]] = parts[1]
    return d


def parse_symb_expr(path):
    d = defaultdict(int)
    total = 0
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split()
            if len(parts) < 2:
                continue
            sym = parts[0]
            try:
                cnt = float(parts[1])
            except ValueError:
                cnt = 0.0
            d[sym] += cnt
            total += cnt
    return dict(d), total


def parse_bed_seq(path):
    recs = []
    if not os.path.exists(path):
        return recs
    with open(path) as f:
        for line in f:
            if not line.strip():
                continue
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 7:
                parts = line.split()
            if len(parts) < 7:
                continue
            start = int(parts[1])
            end = int(parts[2])
            ensg = parts[3] if parts[3] != '' else None
            strand = parts[5]
            seq = parts[6].upper()
            recs.append({'ensg': ensg, 'start': start, 'end': end, 'strand': strand, 'seq': seq})
    return recs


def parse_annotation_lengths(path):
    d = {}
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split('\t')
            if len(parts) < 4:
                continue
            ensg = parts[3]
            start = int(parts[1])
            end = int(parts[2])
            d[ensg] = end - start
    return d


def sliding_count(seq, kmer):
    k = len(kmer)
    return sum(1 for i in range(len(seq) - k + 1) if seq[i:i+k] == kmer)

# ---------------------- main processing ----------------------

def process_protein(protein, weights, ensg2symb_path, expr_path, bed_peaks_file, bed_inpeaks_file, bed_outpeaks_file, ann_file=None, topk=10, out_prefix=None):
    ensg2symb = parse_ensg2symb(ensg2symb_path)
    expr, total_reads = parse_symb_expr(expr_path)
    if total_reads == 0:
        print(f"Warning: total reads is zero in {expr_path}; RPKM will be zero.")

    peaks = parse_bed_seq(bed_peaks_file)
    inpeaks = parse_bed_seq(bed_inpeaks_file)
    outpeaks = parse_bed_seq(bed_outpeaks_file)

    ensg_lengths = parse_annotation_lengths(ann_file) if ann_file else {}

    ensg_records = defaultdict(lambda: {'peaks': [], 'inpeaks': [], 'outpeaks': []})
    for r in peaks:
        ensg_records[r['ensg']]['peaks'].append(r)
    for r in inpeaks:
        ensg_records[r['ensg']]['inpeaks'].append(r)
    for r in outpeaks:
        ensg_records[r['ensg']]['outpeaks'].append(r)

    symbol_data = defaultdict(lambda: {'peaks': [], 'inpeaks': [], 'outpeaks': [], 'ensgs': []})
    for ensg, parts in ensg_records.items():
        sym = ensg2symb.get(ensg, ensg)
        symbol_data[sym]['ensgs'].append(ensg)
        symbol_data[sym]['peaks'].extend(parts['peaks'])
        symbol_data[sym]['inpeaks'].extend(parts['inpeaks'])
        symbol_data[sym]['outpeaks'].extend(parts['outpeaks'])

    for sym in expr.keys():
        _ = symbol_data[sym]

    sorted_kmers = sorted(weights.items(), key=lambda kv: kv[1], reverse=True)
    top_kmers = [k for k, w in sorted_kmers[:topk]]
    anti_kmers = [k for k, w in sorted_kmers[-topk:]]

    def counts_for_records(records, kmers_list):
        per_k_count = defaultdict(int)
        per_k_possible = defaultdict(int)
        for r in records:
            seq = r['seq']
            L = len(seq)
            for k in set(len(km) for km in kmers_list):
                per_k_possible[k] += max(0, L - k + 1)
            for km in kmers_list:
                per_k_count[len(km), km] += sliding_count(seq, km)
        per_klen_count = defaultdict(int)
        for (klen, km), c in per_k_count.items():
            per_klen_count[klen] += c
        total_count = sum(per_klen_count.values())
        return total_count, dict(per_klen_count), dict(per_k_possible)

    out_rows = []
    for sym, data in tqdm(sorted(symbol_data.items())):
        gene_expr = expr.get(sym, 0.0)
        # length from annotation file
        gene_len = sum(ensg_lengths.get(e, 0) for e in data['ensgs']) if ann_file else sum(r['end']-r['start'] for r in data['peaks']+data['inpeaks']+data['outpeaks'])
        rpkm = gene_expr * 1e9 / (gene_len * total_reads) if gene_len > 0 and total_reads > 0 else 0.0
        has_peak = 1 if len(data['peaks']) > 0 else 0

        peak_top_cnt = peak_top_norm = peak_anti_cnt = peak_anti_norm = 0.0
        if has_peak:
            if top_kmers:
                top_cnt, top_by_len, top_possible = counts_for_records(data['peaks'], top_kmers)
                peak_top_cnt = top_cnt
                peak_top_norm = sum(top_by_len[k]/top_possible[k] for k in top_by_len if top_possible[k] > 0)
            if anti_kmers:
                anti_cnt, anti_by_len, anti_possible = counts_for_records(data['peaks'], anti_kmers)
                peak_anti_cnt = anti_cnt
                peak_anti_norm = sum(anti_by_len[k]/anti_possible[k] for k in anti_by_len if anti_possible[k] > 0)

        outside_records = data['inpeaks'] if has_peak else data['outpeaks']
        outside_top_cnt = outside_top_norm = outside_anti_cnt = outside_anti_norm = 0.0
        if outside_records:
            if top_kmers:
                top_cnt_o, top_by_len_o, top_possible_o = counts_for_records(outside_records, top_kmers)
                outside_top_cnt = top_cnt_o
                outside_top_norm = sum(top_by_len_o[k]/top_possible_o[k] for k in top_by_len_o if top_possible_o[k] > 0)
            if anti_kmers:
                anti_cnt_o, anti_by_len_o, anti_possible_o = counts_for_records(outside_records, anti_kmers)
                outside_anti_cnt = anti_cnt_o
                outside_anti_norm = sum(anti_by_len_o[k]/anti_possible_o[k] for k in anti_by_len_o if anti_possible_o[k] > 0)

        out_rows.append({
            'symbol': sym,
            'expr_count': gene_expr,
            'gene_length': gene_len,
            'RPKM': rpkm,
            'has_peak': has_peak,
            'peak_top_count': peak_top_cnt,
            'peak_top_norm': peak_top_norm,
            'peak_anti_count': peak_anti_cnt,
            'peak_anti_norm': peak_anti_norm,
            'outside_top_count': outside_top_cnt,
            'outside_top_norm': outside_top_norm,
            'outside_anti_count': outside_anti_cnt,
            'outside_anti_norm': outside_anti_norm,
        })

    out_path = out_prefix or f"features_{protein}.tsv"
    with open(out_path, 'w') as fh:
        writer = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()), delimiter='\t')
        writer.writeheader()
        for r in out_rows:
            writer.writerow(r)
    print(f"Wrote {len(out_rows)} rows to {out_path}")

# ---------------------- CLI ----------------------
if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--protein', required=True)
    p.add_argument('--weights', required=True)
    p.add_argument('--ensg', required=True)
    p.add_argument('--expr', required=True)
    p.add_argument('--bed_peaks', required=True)
    p.add_argument('--bed_inpeaks', required=True)
    p.add_argument('--bed_outpeaks', required=True)
    p.add_argument('--ann', required=False, help='BED annotation file to get transcript lengths')
    p.add_argument('--topk', type=int, default=10)
    p.add_argument('--out', help='output TSV')
    args = p.parse_args()

    with open(args.weights) as f:
        all_weights = json.load(f)

    if args.protein not in all_weights:
        print(f"Protein {args.protein} not found in weights.json.")
    else:
        process_protein(
            args.protein,
            all_weights[args.protein],
            args.ensg,
            args.expr,
            args.bed_peaks,
            args.bed_inpeaks,
            args.bed_outpeaks,
            ann_file=args.ann,
            topk=args.topk,
            out_prefix=args.out
        )
