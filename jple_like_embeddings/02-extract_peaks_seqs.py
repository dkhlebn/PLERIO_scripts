#!/usr/bin/env python3
import pandas as pd, subprocess, argparse
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument('--genome', required=True)
parser.add_argument('--input-dir', required=True)
parser.add_argument('--output-dir', required=True)
args = parser.parse_args()

Path(args.output_dir).mkdir(parents=True, exist_ok=True)

for cell in ["HepG2", "K562"]:
    (Path(args.output_dir) / cell).mkdir(exist_ok=True)
    for peak in (Path(args.input_dir) / cell).glob("*.narrowPeak"):
        df = pd.read_csv(peak, sep='\t', header=None, 
                        names=['chr','start','end','name','score','strand',
                               'fold_change','neg_log10_pval','summit','extra'])
        bed = df[['chr','start','end','name','score','strand']].to_csv(sep='\t', header=False, index=False)
        res = subprocess.run(['bedtools','getfasta','-fi',args.genome,'-s','-bed','-'], 
                           input=bed, text=True, capture_output=True)
        
        out_lines = []
        fasta = res.stdout.strip().split('\n')
        for i in range(0, len(fasta), 2):
            if i+1 < len(fasta):
                peak_row = df.iloc[i//2]
                out_lines.extend([f">{peak.stem}|{fasta[i][1:]}|fc={peak_row['fold_change']:.4f}|pval={peak_row['neg_log10_pval']:.4f}",
                                fasta[i+1]])
        
        with open(Path(args.output_dir) / cell / f"{peak.stem}.fasta", 'w') as f:
            f.write('\n'.join(out_lines))