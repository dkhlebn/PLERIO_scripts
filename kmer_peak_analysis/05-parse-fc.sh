#!/usr/bin/env bash
set -euo pipefail

IN_DIR="/mnt/scratch/users/dkhlebn/RPI_ML/ctrl_featCnt"
OUT_DIR="/mnt/scratch/users/dkhlebn/RPI_ML/ctrl_featCnt_parsed"
MAP="./ensg2symb.txt"

mkdir -p "$OUT_DIR"

if [[ ! -f "$MAP" ]]; then
  echo "ERROR: mapping file not found: $MAP" >&2
  exit 2
fi

for f in "$IN_DIR"/*cnts.txt; do
    [[ -e "$f" ]] || { echo "No featureCounts files found in $IN_DIR"; exit 0; }

    base=$(basename "$f" .cnts.txt)
    out="${OUT_DIR}/${base}.symb.txt"

    echo "Processing $base ..."

    awk -v MAP="$MAP" '
    BEGIN {
        FS = OFS = "\t"
        while ((getline < MAP) > 0) {
            if ($0 ~ /^[[:space:]]*$/) continue
            key = $1
            val = $2
            sub(/\r$/, "", key)
            sub(/\r$/, "", val)
            if (key == "" || val == "") continue
            map_exact[key] = val
            key_nover = key
            sub(/\.[0-9]+$/, "", key_nover)
            if (!(key_nover in map_nov)) map_nov[key_nover] = val
        }
        close(MAP)
    }

    /^#/ { next }
    $1 == "Geneid" { next }

    {
        gid = $1
        sub(/\r$/, "", gid)

        count = $NF
        sub(/\r$/, "", count)

        if (count !~ /^[0-9]+$/) next

        if (count != 0) {
            sym = ""
            if (gid in map_exact) {
                sym = map_exact[gid]
            } else {
                gid_nover = gid
                sub(/\.[0-9]+$/, "", gid_nover)
                if (gid_nover in map_nov) sym = map_nov[gid_nover]
            }

            if (sym == "") {
                gid_nover = gid
                sub(/\.[0-9]+$/, "", gid_nover)
                sym = gid_nover
            }

            print sym, count
        }
    }' "$f" \
    | awk -F'\t' '{sum[$1] += $2} END {for (gene in sum) print gene "\t" sum[gene]}' \
    | sort -k2 -n > "$out"

    echo "  Wrote $out"
done
