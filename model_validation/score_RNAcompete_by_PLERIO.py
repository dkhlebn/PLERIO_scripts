# rnacompete external valid
import json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def get_7mer_score_from_kmers(seq7, weights_dict, k):
    if k == 3:
        kmers = [seq7[i:i+3] for i in range(5)]
    elif k == 5:
        kmers = [seq7[i:i+5] for i in range(3)]
    scores = [weights_dict.get(kmer, 0.0) for kmer in kmers]
    return np.mean(scores)


# load PLERIO weights and RNA compete Z-scores
proteins = np.load("R_26_rnacomp.npz", allow_pickle=True)["protein_names"]
rnacomp7mers = np.load("../R_RNAcompete.npz", allow_pickle=True)["features"]
rnacomp7mers = np.array([km.replace('U', 'T') for km in rnacomp7mers])
mtx = np.load("R_26_rnacomp.npz", allow_pickle=True)["matrix"]
rnacomp = pd.DataFrame(mtx, index=proteins, columns=rnacomp7mers)

with open("K562_singleprot_linreg_weights.json", "r") as f:
    model_weights = pd.DataFrame(json.load(f))
rnacomp.index = rnacomp.index.astype(str)
model_weights.columns = model_weights.columns.astype(str)


valid_7mers = [mer for mer in rnacomp.columns if len(mer) == 7 and set(mer).issubset({'A','C','G','T'})]
results = {}
weights = {}
for protein in model_weights.columns:
    if protein not in rnacomp.index:
        continue
    zscores = rnacomp.loc[protein, valid_7mers]
    weights_3 = model_weights[protein][model_weights.index.str.len() == 3].to_dict()
    weights_5 = model_weights[protein][model_weights.index.str.len() == 5].to_dict()
    preds_3 = [get_7mer_score_from_kmers(mer, weights_3, k=3) for mer in valid_7mers]
    preds_5 = [get_7mer_score_from_kmers(mer, weights_5, k=5) for mer in valid_7mers]
    targets = zscores.values
    mask = ~(np.isnan(preds_3) | np.isnan(preds_5) | np.isnan(targets))
    preds_3 = np.array(preds_3)[mask]
    preds_5 = np.array(preds_5)[mask]
    targets = targets[mask]
    rho3, p3 = spearmanr(preds_3, targets)
    rho5, p5 = spearmanr(preds_5, targets)
    rhoboth, pb = spearmanr(preds_3 + preds_5, targets)

    results[protein] = {
        "n_7mers": int(len(targets)),
        "spearman_3mer": float(rho3),
        "spearman_5mer": float(rho5),
        "spearman_both": float(rhoboth),
        "pval_both": float(pb),
        "pval_3mer": float(p3),
        "pval_5mer": float(p5)
    }
    weights[protein] = {
        "preds_3": preds_3,
        "preds_5": preds_5,
        "preds_both": preds_3 + preds_5,
        "targets": targets}

with open("rnacomp_validation.json", "w") as f:
    json.dump(results, f)
