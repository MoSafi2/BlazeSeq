#!/usr/bin/env bash
set -euo pipefail
x=${1:-.pixi/workflows}
mkdir -p "$x"
fetch_bam() {
    local file="$x/$1.bam" url=$2 hash=$3
    if [[ ! -e $file ]]; then
        curl -fsSL --retry 2 -o "$file.part" "$url"
        echo "$hash  $file.part" | sha256sum -c -
        mv "$file.part" "$file"
    else
        echo "$hash  $file" | sha256sum -c -
    fi
}
fetch_bam atac https://www.encodeproject.org/files/ENCFF852RRY/@@download/ENCFF852RRY.bam \
    899f473a2599246e030e98b02a20cf4be13115addf979b546b12cab6b2ffd49c
fetch_bam rna https://www.encodeproject.org/files/ENCFF461CDH/@@download/ENCFF461CDH.bam \
    da74d200406fc9d328bdae60aa00c1688c926c2954e09a6563f188a9dd31c910
fetch_bam ont https://ont-open-data.s3.amazonaws.com/pgx_as_2025.07/analysis/cohort_2/output/NA07348/NA07348.haplotagged.bam \
    b1a414b94ce5b71bec920f533e8bc5ff0ab82333ff6ee51187dc0ef566b72ba0
