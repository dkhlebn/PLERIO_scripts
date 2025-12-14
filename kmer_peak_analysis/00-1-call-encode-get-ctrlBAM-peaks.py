import requests
import os
import subprocess
from typing import List, Dict, Any
from tqdm.auto import tqdm

ENCODE_API = "https://www.encodeproject.org"
HEADERS = {"accept": "application/json"}

def _fetch_json(path: str) -> Dict[str, Any]:
    url = path if path.startswith("http") else (ENCODE_API + path)
    r = requests.get(url, headers=HEADERS)
    if r.status_code != 200:
        raise RuntimeError(f"Failed to fetch {url} (status {r.status_code})")
    return r.json()

def _accession_is_file(acc: str) -> bool:
    return acc.upper().startswith("ENCFF")

def _accession_is_experiment(acc: str) -> bool:
    return acc.upper().startswith("ENCSR")

def _download_url_from_file_entry(f: Dict[str, Any]) -> str:
    href = f.get("href")
    if href:
        return ENCODE_API + href
    acc = f.get("accession")
    if acc:
        fname = f.get("filename") or acc
        return f"{ENCODE_API}/files/{acc}/@@download/{fname}"
    raise RuntimeError("Cannot determine download URL for file entry")

def _looks_like_narrowpeak(f: Dict[str, Any]) -> bool:
    if f.get("file_format", "").lower() != "bed":
        return False
    if f.get("assembly") not in (None, "GRCh38", "hg38", "GRCh38 (patches)"):
        return False
    for key in ("file_type", "output_type", "file_format", "filename", "href"):
        val = f.get(key)
        if isinstance(val, str) and "narrowpeak" in val.lower():
            return True
    filename = f.get("filename","")
    if filename.lower().endswith(".narrowPeak") or filename.lower().endswith(".narrowpeak"):
        return True
    if f.get("output_type","").lower() == "peaks":
        return True
    return False

def _looks_like_bam_alignments(f: Dict[str, Any]) -> bool:
    if f.get("file_format", "").lower() != "bam":
        return False
    if f.get("assembly") not in (None, "GRCh38", "hg38"):
        return False
    ot = f.get("output_type","").lower()
    if "align" in ot or ot == "alignments" or "alignment" in ot:
        return True
    if isinstance(f.get("filename",""), str) and f["filename"].lower().endswith(".bam"):
        return True
    return True  # permissive fallback for bam if format is bam and assembly matches

def find_files_for_encode_id(acc: str) -> Dict[str, Any]:
    acc = acc.strip()
    if _accession_is_experiment(acc):
        exp_acc = acc
    elif _accession_is_file(acc):
        file_json = _fetch_json(f"/files/{acc}/?format=json")
        ds = file_json.get("dataset")
        if isinstance(ds, str) and "/experiments/" in ds:
            exp_acc = ds.rstrip("/").split("/")[-1]
        elif isinstance(ds, list) and ds:
            first = ds[0]
            if isinstance(first, str) and "/experiments/" in first:
                exp_acc = first.rstrip("/").split("/")[-1]
            elif isinstance(first, dict) and "accession" in first:
                exp_acc = first["accession"]
            else:
                raise RuntimeError(f"Cannot parse dataset field for file {acc}: {ds}")
        else:
            if file_json.get("related_datasets"):
                rd = file_json["related_datasets"]
                if isinstance(rd, list) and rd:
                    first = rd[0]
                    if isinstance(first, str) and "/experiments/" in first:
                        exp_acc = first.rstrip("/").split("/")[-1]
                    else:
                        raise RuntimeError(f"Cannot resolve experiment for file {acc}, related_datasets present but unparsable")
                else:
                    raise RuntimeError(f"Cannot resolve experiment for file {acc} (no dataset)")
            else:
                raise RuntimeError(f"Cannot resolve experiment for file {acc} (no dataset field)")
    else:
        raise ValueError("Accession must start with ENCSR or ENCFF")

    exp_json = _fetch_json(f"/experiments/{exp_acc}/?format=json")

    narrow_links: List[str] = []
    for f in exp_json.get("files", []):
        try:
            if _looks_like_narrowpeak(f) and f.get("assembly") in (None, "GRCh38", "hg38"):
                narrow_links.append(_download_url_from_file_entry(f))
        except Exception:
            pass

    control_ids: List[str] = []
    for key in ("possible_controls", "controls", "related_controls"):
        if key in exp_json and isinstance(exp_json[key], list):
            for item in exp_json[key]:
                if isinstance(item, dict) and item.get("accession"):
                    control_ids.append(item["accession"])
                elif isinstance(item, str) and "/experiments/" in item:
                    control_ids.append(item.rstrip("/").split("/")[-1])
            if control_ids:
                break

    if not control_ids:
        for f in exp_json.get("files", []):
            if f.get("is_control") or f.get("controlled_by") or "control" in (f.get("status", "") or "").lower():
                pass

    control_bam_links: List[str] = []
    for c in control_ids:
        try:
            cexp = _fetch_json(f"/experiments/{c}/?format=json")
        except RuntimeError:
            continue
        for f in cexp.get("files", []):
            try:
                if _looks_like_bam_alignments(f) and f.get("assembly") in (None, "GRCh38", "hg38"):
                    control_bam_links.append(_download_url_from_file_entry(f))
            except Exception:
                pass

    return {
        "input": acc,
        "experiment": exp_acc,
        "narrowPeak_files": narrow_links,
        "control_ids": control_ids,
        "control_bam_files": control_bam_links
    }



id2info = {}   # encid -> (protein, cell)
with open("title2encid.tsv", 'r') as f:
    for line in f:
        prot, enid, cell = line.strip().split('\t')
        id2info[enid] = (prot, cell)


with open("ENC_IDS.txt", 'r') as f:
    for line in tqdm(f):
        eid = line.strip()
        fetched = find_files_for_encode_id(eid)

        prot, cell = id2info[eid]
        tag = f"{prot}.{cell}"      # <<< filenames will include cell line

        bam_links = fetched["control_bam_files"]
        if len(bam_links) == 1:
            out_path = f"/mnt/scratch/users/dkhlebn/RPI_ML/ctrl_BAM/{tag}.ctrl.bam"
            subprocess.run(["wget", "-q", "-O", out_path, bam_links[0]])
        else:
            for i, link in enumerate(bam_links, start=1):
                out_path = f"/mnt/scratch/users/dkhlebn/RPI_ML/ctrl_BAM/{tag}.ctrl.{i}.bam"
                subprocess.run(["wget", "-q", "-O", out_path, link])

        peak_links = fetched["narrowPeak_files"]
        for i, link in enumerate(peak_links, start=1):
            out_path = f"/mnt/scratch/users/dkhlebn/RPI_ML/narrow_peaks/{tag}.peaks.{i}.bed.gz"
            subprocess.run(["wget", "-q", "-O", out_path, link])
