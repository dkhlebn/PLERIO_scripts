#!/usr/bin/env python3
import numpy as np
import argparse
import os

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument('--pr_matrix', required=True)
    parser.add_argument('--r_matrix', required=True) 
    parser.add_argument('--p_matrix', required=True)
    parser.add_argument('--output_dir', default='./svd_results')
    args = parser.parse_args()
    
    # Load matrices
    PR = np.load(args.pr_matrix)[list(np.load(args.pr_matrix).keys())[0]]
    R = np.load(args.r_matrix)[list(np.load(args.r_matrix).keys())[0]]
    P = np.load(args.p_matrix)[list(np.load(args.p_matrix).keys())[0]]
    
    # Perform SVD
    U, Sigma, Vt = np.linalg.svd(PR.astype(np.float64), full_matrices=False)
    
    # Select components based on RNA variance
    num_components = min(50, int(PR.shape[0] * 0.5))  # Fixed component selection
    rna_variance = np.sum(Vt[:, R.shape[1]:] ** 2, axis=1) * Sigma ** 2
    selected_idx = np.argsort(-rna_variance)[:num_components]
    
    # Create latent representations
    W = U[:, selected_idx] * Sigma[selected_idx]
    Vt_p = Vt[selected_idx, :P.shape[1]]
    Vt_r = Vt[selected_idx, P.shape[1]:]
    
    print(f"Selected {num_components} components")
    
    # Save results
    os.makedirs(args.output_dir, exist_ok=True)
    np.savez(f"{args.output_dir}/svd_results.npz",
             W_latent=W, Vt_p=Vt_p, Vt_r=Vt_r,
             selected_indices=selected_idx, singular_values=Sigma)