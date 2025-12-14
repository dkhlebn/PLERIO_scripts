#!/usr/bin/env python3
import requests
import subprocess
import tempfile
import os
import sys
from typing import List, Dict, Any

ENCODE_API = "https://www.encodeproject.org"

def _fetch_json(path: str) -> Dict[str, Any]:
    url = path if path.startswith("http") else (ENCODE_API + path)
    r = requests.get(url, headers={"accept": "application/json"})
    if r.status_code != 200:
        raise RuntimeError(f"Failed to fetch {url}")
    return r.json()

def _accession_is_experiment(acc: str) -> bool:
    return acc.upper().startswith("ENCSR")

def _accession_is_file(acc: str) -> bool:
    return acc.upper().startswith("ENCFF")

def _download_url_from_file_entry(f: Dict[str, Any]) -> str:
    if f.get("href"):
        return ENCODE_API + f["href"]
    acc = f.get("accession")
    fname = f.get("filename", acc)
    return f"{ENCODE_API}/files/{acc}/@@download/{fname}"

def _looks_like_bam_alignments(f: Dict[str, Any]) -> bool:
    if f.get("file_format", "").lower() != "bam":
        return False
    if f.get("assembly") not in (None, "GRCh38", "hg38"):
        return False
    ot = f.get("output_type", "").lower()
    return "align" in ot or f.get("filename", "").lower().endswith(".bam")

def find_experiment_bams(acc: str) -> List[str]:
    acc = acc.strip()
    if _accession_is_experiment(acc):
        exp_acc = acc
    elif _accession_is_file(acc):
        fjson = _fetch_json(f"/files/{acc}/?format=json")
        ds = fjson.get("dataset")
        if isinstance(ds, str):
            exp_acc = ds.rstrip("/").split("/")[-1]
        else:
            raise RuntimeError(f"Cannot resolve experiment for {acc}")
    else:
        raise ValueError("Invalid ENCODE accession")
    exp_json = _fetch_json(f"/experiments/{exp_acc}/?format=json")
    bam_links = []
    for f in exp_json.get("files", []):
        if _looks_like_bam_alignments(f):
            bam_links.append(_download_url_from_file_entry(f))
    return bam_links

id2info = {}
with open("title2encid.tsv") as f:
    for line in f:
        prot, enid, cell = line.strip().split("\t")
        id2info[enid] = (prot, cell)

if len(sys.argv) != 2:
    print("Usage: count_reads_array.py <line_number>", file=sys.stderr)
    sys.exit(1)

line_number = int(sys.argv[1])
with open("ENC_IDS.txt") as f:
    eid = f.readlines()[line_number - 1].strip()

prot, cell = id2info[eid]
tag = f"{prot}.{cell}"

bam_links = find_experiment_bams(eid)
total_reads = 0

with tempfile.TemporaryDirectory() as tmpdir:
    for i, url in enumerate(bam_links, 1):
        bam_path = os.path.join(tmpdir, f"rep{i}.bam")
        subprocess.run(["wget", "-q", "-O", bam_path, url], check=True)
        res = subprocess.run(["samtools", "view", "-c", bam_path],
                             capture_output=True, text=True, check=True)
        total_reads += int(res.stdout.strip())
        os.remove(bam_path)

out_dir = "results"
os.makedirs(out_dir, exist_ok=True)
with open(os.path.join(out_dir, f"{line_number}.txt"), "w") as out:
    out.write(f"{tag}\t{total_reads}\n")

