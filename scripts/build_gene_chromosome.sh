#!/usr/bin/env bash
# Rebuilds src/single_cell_omics_mcp/resources/gene_chromosome.tsv.gz (Ensembl gene id -> chromosome)
# from the GENCODE human release 44 basic annotation (GRCh38). GENCODE data are open access.
# Expected SHA-256 of the downloaded GTF:
#   3e52f82c63f8fd860bf632ccde10441c05751f4c342ad08c0a98e9e2700171a5
set -euo pipefail
URL=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.basic.annotation.gtf.gz
TMP=$(mktemp -d)
curl -sS -L --fail -o "$TMP/gencode.gtf.gz" "$URL"
gunzip -c "$TMP/gencode.gtf.gz" \
  | awk -F'\t' '$3=="gene"{match($9,/gene_id "[^"]+"/); g=substr($9,RSTART+9,RLENGTH-10); sub(/\..*/,"",g); print g"\t"$1}' \
  | sort -u | gzip -9 -n > src/single_cell_omics_mcp/resources/gene_chromosome.tsv.gz
rm -rf "$TMP"
