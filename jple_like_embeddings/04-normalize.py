#!/usr/bin/env python3
import numpy as np
import sys

if len(sys.argv) != 3:
    print("Usage: python normalize.py <input.npz> <output.npz>")
    sys.exit(1)

data = np.load(sys.argv[1], allow_pickle=True)
matrix = data['matrix']

# Normalize rows
row_norms = np.linalg.norm(matrix, axis=1, keepdims=True)
row_norms[row_norms == 0] = 1
matrix = matrix / row_norms

# Center columns
matrix = matrix - np.mean(matrix, axis=0)

# Remove zero-variance columns
nonzero_cols = np.var(matrix, axis=0) > 0
matrix = matrix[:, nonzero_cols]

# Save output
output = {'matrix': matrix, 'proteins': data['proteins']}
if 'kmers' in data.files:
    output['kmers'] = data['kmers'][nonzero_cols]
elif 'patterns' in data.files:
    output['patterns'] = data['patterns'][nonzero_cols]

np.savez(sys.argv[2], **output)