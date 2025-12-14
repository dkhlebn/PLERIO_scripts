#!/usr/bin/env python3
import numpy as np
import sys

if len(sys.argv) != 4:
    print("Usage: python merge_matrices.py <p_matrix.npz> <r_matrix.npz> <output.npz>")
    sys.exit(1)

# Load data
p_data = np.load(sys.argv[1], allow_pickle=True)
r_data = np.load(sys.argv[2], allow_pickle=True)

p_matrix = p_data.get('P_matrix', p_data['matrix'])
r_matrix = r_data['matrix']
p_proteins = p_data['proteins'].tolist()
r_proteins = r_data['proteins'].tolist()

# Find common proteins
common = sorted(set(p_proteins) & set(r_proteins))
print(f"Common: {len(common)}")

if not common:
    print("No common proteins")
    sys.exit(1)

# Filter matrices
p_filtered = np.array([p_matrix[p_proteins.index(p)] for p in common])
r_filtered = np.array([r_matrix[r_proteins.index(p)] for p in common])

# Merge and save
np.savez(sys.argv[3],
         PR_matrix=np.hstack([p_filtered, r_filtered]).astype(np.float32),
         proteins=np.array(common))