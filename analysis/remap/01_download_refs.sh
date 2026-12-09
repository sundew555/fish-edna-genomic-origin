#!/bin/bash
# Step 1: download nuclear assemblies + mitogenomes from NCBI into $DATA_ROOT/ref/raw
set -euo pipefail
source "$(dirname "$0")/config.sh"
OUT="$DATA_ROOT/ref/raw"; mkdir -p "$OUT"; cd "$OUT"

# accession  assembly_name (NCBI FTP directory naming)
ASSEMBLIES=(
  "GCF_018340385.1 ASM1834038v1"                    # common carp (RefSeq, incl. NC_001606.1)
  "GCF_019924925.1 HZGC01"                          # grass carp RefSeq (old analysis used GCF: NC_067220..)
  "GCA_019924925.1 HZGC01"                          # grass carp GenBank (downloaded only for comparison)
  "GCA_049864055.1 ASM4986405v1"                    # black carp
)
for a in "${ASSEMBLIES[@]}"; do
  set -- $a; acc=$1; name=$2
  p1=${acc:0:3}; p2=${acc:4:3}; p3=${acc:7:3}; p4=${acc:10:3}
  base="https://ftp.ncbi.nlm.nih.gov/genomes/all/$p1/$p2/$p3/$p4/${acc}_${name}"
  f="${acc}_${name}_genomic.fna.gz"
  [ -s "$f" ] || curl -fsSL --retry 5 -o "$f" "$base/$f"
  curl -fsSL --retry 5 -o "${acc}_md5checksums.txt" "$base/md5checksums.txt"
  want=$(grep "/$f\$" "${acc}_md5checksums.txt" | cut -d' ' -f1)
  got=$(md5sum "$f" | cut -d' ' -f1)
  [ "$want" = "$got" ] && echo "md5 OK $f" || { echo "md5 MISMATCH $f"; exit 1; }
done

# mitogenomes (RefSeq) via E-utilities
for mt in NC_001606.1 NC_010288.1 NC_011141.1; do
  [ -s "$mt.fasta" ] || curl -fsSL --retry 5 -o "$mt.fasta" \
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=$mt&rettype=fasta&retmode=text"
  [ -s "$mt.gb" ] || curl -fsSL --retry 5 -o "$mt.gb" \
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=$mt&rettype=gb&retmode=text"
  sleep 1
done
ls -la
