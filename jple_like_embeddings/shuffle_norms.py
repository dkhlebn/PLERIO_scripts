import numpy as np
import pandas as pd


def simulate_svd_variance(p_filename, r_filename, n_sims=1000, max_components=50, random_seed=42):
    P = np.load(p_filename)["matrix"]
    R = np.load(r_filename)["matrix"]
    R_fro_norm = np.linalg.norm(R, 'fro')
    
    all_cum_pct = []
    rng = np.random.default_rng(seed=random_seed)
    
    for _ in tqdm(range(n_sims), desc="Running simulations"):
        R_rand = rng.standard_normal(size=R.shape)
        R_rand *= R_fro_norm / np.linalg.norm(R_rand, 'fro')
        PR = np.concatenate([P, R_rand], axis=1).astype(np.float64)
        
        U, Sigma, Vt = np.linalg.svd(PR, full_matrices=False)
        rna_variance = np.sum(Vt[:, P.shape[1]:] ** 2, axis=1) * (Sigma ** 2)
        num_components = min(max_components, PR.shape[0])
        selected_idx = np.argsort(-rna_variance)[:num_components]

        sigma_sel = Sigma[selected_idx]
        sort_order = np.argsort(-sigma_sel)
        sigma_sel = sigma_sel[sort_order]
        total_norm_sq = np.sum(Sigma ** 2)
        cum_pct = np.cumsum(sigma_sel ** 2) / total_norm_sq * 100
        all_cum_pct.append(cum_pct)
    
    records = []
    for sim_idx, cum_pct in enumerate(all_cum_pct):
        for k, pct in enumerate(cum_pct, start=1):
            records.append({
                "Simulation": sim_idx,
                "SV_Number": k,
                "Cumulative_Pct_Norm_Explained": pct
            })
    
    return pd.DataFrame(records)

print(
    np.linalg.norm(np.load("R_26_eclip.npz")["matrix"], 'fro'),
    np.linalg.norm(np.load("R_26_rnacomp.npz")["matrix"], 'fro'),
)
df_eCLIP = simulate_svd_variance("P_26_elip.npz", "R_26_eclip.npz")
df_RNAcompete = simulate_svd_variance("P_26_rnacomp.npz", "R_26_rnacomp.npz")
df_eCLIP["experiment"] = "eCLIP"
df_RNAcompete["experiment"] = "RNAcompete"
df = df_eCLIP.merge(df_RNAcompete, on=["Simulation", "SV_Number"])
df_long = df.melt(
    id_vars=["Simulation", "SV_Number"],
    value_vars=["Cumulative_Pct_Norm_Explained_x", "Cumulative_Pct_Norm_Explained_y"],
    var_name="experiment_col",
    value_name="Cumulative_Pct_Norm_Explained"
)

df_long["experiment"] = df_long["experiment_col"].map({
    "Cumulative_Pct_Norm_Explained_x": "eCLIP",
    "Cumulative_Pct_Norm_Explained_y": "RNAcompete"
})
df_long = df_long.drop(columns=["experiment_col"])
df_long.to_csv("simd_long.csv", index=False)
