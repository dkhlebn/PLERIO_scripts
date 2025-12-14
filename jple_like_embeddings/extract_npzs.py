import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import scipy.spatial.distance as spd
from itertools import combinations

def get_eucl_dist_df(matrix):
    distances = []
    for i, j in combinations(range(matrix.shape[0]), 2):
        dist = spd.cosine(matrix[i, :], matrix[j, :])
        distances.append((i, j, dist))
    return pd.DataFrame(distances, columns=["col1_num", "col2_num", "distance"])


eclip = np.load("svd_eclip.npz")["singular_values"]
rnacomp = np.load("svd_rnacomp.npz")["singular_values"]

(
    pd.DataFrame(zip(range(1, len(eclip) + 1), eclip, rnacomp))
    .rename(columns={0:"SVnumber", 1:"eCLIP_SV", 2:"RNAcompete_SV"})
    .to_csv("svd_data.csv", index=False)
)

inner_crds_rnacomp = np.load("svd_26_rnacompete.npz")["W_latent"]
inner_crds_eclip = np.load("svd_26_eclip.npz")["W_latent"]

eclip_ds = get_eucl_dist_df(inner_crds_eclip)
rnacomp_ds = get_eucl_dist_df(inner_crds_rnacomp)

df = eclip_ds.merge(rnacomp_ds, on=["col1_num", "col2_num"], suffixes=["_eCLIP", "_RNAcompete"])

df.to_csv("latent_space.csv", index=False)

eclip_jple_doms = np.load("svd_article_domains_eclip.npz")["W_latent"]
eclip_more_doms = np.load("svd_more_domains_eclip.npz")["W_latent"]

doms_basic = get_eucl_dist_df(eclip_jple_doms)
doms_basic["domains"] = "JPLE_list"
doms_xtend = get_eucl_dist_df(eclip_more_doms)
doms_xtend["domains"] = "Extended"

pd.concat([doms_basic.iloc[:, -2:], doms_xtend.iloc[:, -2:]]).to_csv("domain_comp.csv", index=False)
