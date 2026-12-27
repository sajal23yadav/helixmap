#!/usr/bin/env bash
# Downloads the public data (about 230 MB). usage: scripts/get_data.sh <data dir>
set -euo pipefail
D=$1; mkdir -p "$D/ref"; G=https://raw.githubusercontent.com
for s in ERR044595 ERR064912; do for e in 1 2; do curl -fL -o "$D/${s}_$e.fq.gz" $G/nf-core/test-datasets/bacass/${s}_1M_$e.fastq.gz; done; done
for f in n315.fasta n315.gb; do curl -fL -o "$D/ref/$f" $G/staphopia/staphopia-ap/master/data/variants/$f; done
curl -fL -o "$D/abricate_ncbi.fa" $G/tseemann/abricate/master/db/ncbi/sequences
