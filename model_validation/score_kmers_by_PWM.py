import numpy as np
import pandas as pd
from io import StringIO
import json

alphabet = {n: i for i, n in enumerate('ACGT')}
def get_json_weights(filepath):
    with open('K562_singleprot_linreg_weights.json', 'rt') as handle:
        linreg = json.load(handle)
        lr_df = pd.DataFrame(linreg)
    return lr_df


def parse_motif_file(filepath):
    with open(filepath, 'r') as f:
        lines = f.read().strip().split('\n')
    motifs = {}
    i = 0
    while i < len(lines):
        line = lines[i].strip()
        if not line:
            i += 1
            continue
            
        if line.startswith('>'):
            parts = line[1:].split()
            motif_id = parts[0]
            length = int(parts[1])
            i += 1 
            pwm_rows = []
            while i < len(lines) and not lines[i].startswith('>'):
                row_line = lines[i].strip()
                if row_line:
                    pwm_rows.append(row_line)
                i += 1
            if not pwm_rows:
                pwm_df = pd.DataFrame(columns=['A', 'C', 'G', 'T'])
            else:
                pwm_text = '\n'.join(pwm_rows)
                pwm_df = pd.read_csv(
                    StringIO(pwm_text),
                    sep=r'\s+',
                    header=None,
                    names=['A', 'C', 'G', 'T'],
                    dtype=float
                )
            motifs[motif_id] = {
                "length": length,
                "PWM": pwm_df
            }
        else:
            i += 1
    return motifs


def one_hot_encode(seq):
    idx = [alphabet[n] for n in seq]
    return np.eye(4)[idx].T


def compute_expected_kmer_counts(pwm_array, kmers, k):
    L = pwm_array.shape[1]
    n_positions = L - k + 1
    windows = np.lib.stride_tricks.sliding_window_view(
        pwm_array, (4, k)
    ).reshape(n_positions, 4, k)
    probs = windows[:, None, :, :] * kmers[None, :, :, :]
    base_probs = probs.sum(axis=2)
    window_probs = np.prod(base_probs, axis=2)
    expected_counts = window_probs.mean(axis=0)
    return expected_counts


lr_df = get_json_weights("K562_singleprot_linreg_weights.json")
pwm_mapping = pd.read_table("ATTRACT.gene2pwmfile.txt")

PWMs = parse_motif_file("pwm.txt")
results = {}
    
for protein in tqdm(lr_df.columns.values):
    protein_results = []
    motifs = pwm_mapping[pwm_mapping["gene"] == protein].pwm_id.values
    for motif in motifs:
        pwm_df = PWMs[motif]["PWM"]
        pwm_array = pwm_df.values.T
        L = pwm_array.shape[1]
        if L < 5:
            continue

        k3_kmers = [k for k in lr_df.index if len(k) == 3]
        k5_kmers = [k for k in lr_df.index if len(k) == 5]
        k3_encoded = np.stack([one_hot_encode(k) for k in k3_kmers])  # (N3, 4, 3)
        k5_encoded = np.stack([one_hot_encode(k) for k in k5_kmers])  # (N5, 4, 5)
        expected_3 = compute_expected_kmer_counts(pwm_array, k3_encoded, 3)
        expected_5 = compute_expected_kmer_counts(pwm_array, k5_encoded, 5)
        weights_3 = lr_df.loc[k3_kmers, protein].values
        weights_5 = lr_df.loc[k5_kmers, protein].values
        weighted_3 = expected_3 #* weights_3
        weighted_5 = expected_5 #* weights_5
        
        top_3k, top_5k = 5, 50
        top_3_idx = np.argsort(weighted_3)[-top_3k:][::-1]
        bottom_3_idx = np.argsort(weighted_3)[:top_3k]
        top_5_idx = np.argsort(weighted_5)[-top_5k:][::-1]
        bottom_5_idx = np.argsort(weighted_5)[:top_5k]


        result_entry = {
            'motif_id': motif,
            'pwm_shape': pwm_df.shape,
            'top_3mers': [(k3_kmers[i], float(weighted_3[i])) for i in top_3_idx],
            'bottom_3mers': [(k3_kmers[i], float(weighted_3[i])) for i in bottom_3_idx],
            'top_5mers': [(k5_kmers[i], float(weighted_5[i])) for i in top_5_idx],
            'bottom_5mers': [(k5_kmers[i], float(weighted_5[i])) for i in bottom_5_idx],
        }
        protein_results.append(result_entry)
    if protein_results:
        results[protein] = protein_results

with open("PWM_scoring_top50.json", 'w') as fout:
    json.dump(results, fp=fout)
