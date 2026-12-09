# Reproducing the paper

How the pipeline was run for the manuscript "Ribosomal DNA arrays rival the mitogenome in fish
environmental DNA from closed rearing waters: a chromosome-resolved shotgun analysis". Five species
were analysed with the chromosome references:

| Code | Species | Assembly | Mitogenome | Reference used |
|---|---|---|---|---|
| CC | common carp, *Cyprinus carpio* | GCF_018340385.1 | NC_001606.1 (already in the assembly) | 50 chromosomes + MT (default selection) |
| CI | grass carp, *Ctenopharyngodon idella* | GCF_019924925.1 | NC_010288.1 | 24 chromosomes + 6 unplaced scaffolds + MT (`-u`) |
| MP | black carp, *Mylopharyngodon piceus* | GCA_049864055.1 | NC_011141.1 | 24 chromosomes + MT (default selection) |
| JY | crucian carp, *Carassius auratus* | GCF_003368295.1 | NC_002079.1 | 50 chromosomes + MT (default selection) |
| PP | rosy bitterling, *Rhodeus ocellatus* | unpublished (see below) | MW007386.1 | 24 chromosomes of haplotype 1 + MT |

`reference_lists/{CC,CI,MP}.txt` list the exact sequences, in order. They give the same
references as the selections above, and can be passed to `prepare_reference.sh -l`.

The rosy bitterling reference is a haplotype-resolved chromosome-level assembly from our
laboratory (PacBio HiFi and Hi-C; haplotype 1, 919.8 Mb). It is not yet public and will be
released with its genome paper; until then it is available from the corresponding author on
reasonable request. Its bin counts are included below.

## Reads

BioProject PRJNA1548795 (SRA Study SRP748279):

| Code | BioSample | SRA run |
|---|---|---|
| CC | SAMN64363936 | SRR41315950 |
| MP | SAMN64363937 | SRR41315949 |
| CI | SAMN64363938 | SRR41315948 |
| JY | SAMN64369646 | SRR41317576 |
| PP | SAMN64369647 | SRR41317575 |

Paired-end 150 bp, sequenced on DNBSEQ-T7 from libraries with Illumina TruSeq adapters
(`adapter_check.sh` reports TruSeq, not MGI, adapters), so trimming used
`adapters/TruSeq3-PE.fa`. JY and PP were sequenced about 12-13 times more deeply (5.1 and
5.9 x 10^8 clean reads) for the down-sampling analysis; their reads were trimmed and mapped in
chunks with the same tools and settings as `trim_and_map.sh`, and the chunk alignments merged.
The reads are released on publication; reviewers have access through the journal.

Further libraries used in the paper:

| Library | Reference | Reads |
|---|---|---|
| gibel carp (*Carassius gibelio*) tank water | crucian carp GCF_003368295.1 + NC_002079.1 | BioProject PRJNA1548795, SAMN65963798, SRR42177356 |
| zebrafish tank water | GCF_049306965.1 (GRCz12tu) | BioProject PRJNA1552358, SAMN64507670, SRR41474710 |
| zebrafish skin tissue | GCF_049306965.1 (GRCz12tu) | BioProject PRJNA1552358, SAMN64507664, SRR41474709 |

The public metagenomes are listed with their project and run accessions in Table S5
(`figures/make_tables_s4_s5_s7.py`).

## Commands

```bash
for x in "CC GCF_018340385.1 NC_001606.1" "CI GCF_019924925.1 NC_010288.1" "MP GCA_049864055.1 NC_011141.1"; do
  set -- $x
  bash scripts/fetch_reference.sh -a $2 -m $3 -o refs/$1
  bash scripts/prepare_reference.sh -g refs/$1/genome.fna.gz -m refs/$1/mito.fasta \
       -l paper/reference_lists/$1.txt -o out/refs/$1 -t 16
done
bash scripts/fetch_reference.sh -a GCF_003368295.1 -m NC_002079.1 -o refs/JY
bash scripts/prepare_reference.sh -g refs/JY/genome.fna.gz -m refs/JY/mito.fasta -o out/refs/JY -t 16
```

`run_all.sh` reuses a reference that already exists in `OUT/refs/<reference>`, so the
references built above with `-l` are the ones used below. (Without `-l`, the default selection
gives the CC and MP references, and `-u` the CI reference.)

Sample sheet `paper.tsv`, with the raw reads from SRA (for example from `fasterq-dump --split-files`):

```
sample	r1	r2	reference	genome	mito_fasta	mito_genbank	gff	adapters
CC	reads/SRR41315950_1.fastq.gz	reads/SRR41315950_2.fastq.gz	CC	refs/CC/genome.fna.gz	refs/CC/mito.fasta	refs/CC/mito.gb	refs/CC/genomic.gff.gz	adapters/TruSeq3-PE.fa
CI	reads/SRR41315948_1.fastq.gz	reads/SRR41315948_2.fastq.gz	CI	refs/CI/genome.fna.gz	refs/CI/mito.fasta	refs/CI/mito.gb	refs/CI/genomic.gff.gz	adapters/TruSeq3-PE.fa
MP	reads/SRR41315949_1.fastq.gz	reads/SRR41315949_2.fastq.gz	MP	refs/MP/genome.fna.gz	refs/MP/mito.fasta	refs/MP/mito.gb	-	adapters/TruSeq3-PE.fa
JY	reads/SRR41317576_1.fastq.gz	reads/SRR41317576_2.fastq.gz	JY	refs/JY/genome.fna.gz	refs/JY/mito.fasta	refs/JY/mito.gb	refs/JY/genomic.gff.gz	adapters/TruSeq3-PE.fa
```

(The black carp assembly GCA_049864055.1 has no NCBI annotation, hence no GFF.)

Mitochondrial gene counts in the paper come from a separate mitogenome-only alignment (`-M`),
with the paired clean reads of every sample aligned as two sets of single-end reads:

```bash
bash run_all.sh -i paper.tsv -o out -t 16 -M
python3 scripts/compare_samples.py out/comparison.tsv out/*/*.summary.tsv
```

## 1-kb bin counts

`bin_counts/<code>.bin_counts_1kb.tsv.gz` hold the read counts of every 1-kb bin of the
assembled chromosomes and the mitogenome, as used for all bin-level results of the paper:

| Column | Content |
|---|---|
| `sequence` | sequence ID in the assembly |
| `chromosome` | chromosome number (`MT`, mitogenome) |
| `type` | `chromosome` or `mito` |
| `start`, `end` | 0-based, half-open bin coordinates |
| `reads` | alignments overlapping the bin (`bedtools coverage -counts`; a read spanning two bins counts in both) |

The mean nuclear bin count (3.63, 0.57, 0.41, 266.6 and 579.8 reads for CC, CI, MP, JY and PP)
is the unit of bin-level read density (BRD) in the paper. Pipeline runs give the same counts in
`out/<code>/<code>.bin_counts.tsv` (whole reference, no header).

## Down-sampling (effect of sequencing depth)

`scripts/bam_to_reads.py` turns an alignment into a compact per-alignment table (bins overlapped,
and a hash of the read name so that mates are kept or dropped together); `--check` confirms that
it reproduces the pipeline's bin counts. `scripts/depth_metrics.py` down-samples these tables to a
series of depths (1, 2, 5, 10, 20, 44, 100, 200 and 400 million clean reads, five random draws
each), recomputes the metrics of the paper at each depth and compares them with the full-depth
result. Mitochondrial gene counts come from the mitogenome-only alignment, as above.

```bash
for s in CC CI MP JY PP; do
  python3 scripts/bam_to_reads.py out/$s/$s.mapped.bam out/refs/$s depth/$s.npz --check out/$s/$s.bin_counts.tsv
  python3 scripts/bam_to_reads.py out/$s/$s.mito.bam out/refs/$s depth/$s.mito.npz
done
# SAMPLE = name:reads.npz:REF_DIR:clean_reads:mito.gb[:mito_reads.npz]
python3 scripts/depth_metrics.py -o depth/out --reps 5 \
  CC:depth/CC.npz:out/refs/CC:40259363:refs/CC/mito.gb:depth/CC.mito.npz \
  CI:depth/CI.npz:out/refs/CI:44409572:refs/CI/mito.gb:depth/CI.mito.npz \
  MP:depth/MP.npz:out/refs/MP:44209533:refs/MP/mito.gb:depth/MP.mito.npz \
  JY:depth/JY.npz:out/refs/JY:512174023:refs/JY/mito.gb:depth/JY.mito.npz \
  PP:depth/PP.npz:out/refs/PP:592096005:refs/PP/mito.gb:depth/PP.mito.npz
```

Clean reads are paired and unpaired reads after trimming, counted individually. Down-sampling
the mapped reads is equivalent to down-sampling the clean reads before mapping, because Bowtie2
maps every pair independently; depths above the full depth of a sample are skipped. Outputs:
`depth_metrics_all.tsv` (every draw), `depth_metrics_summary.tsv` (mean and SD per depth),
`depth_mito_genes.tsv` and `README_metrics.txt` (metric definitions).

### Mitochondrial gene coordinates

All per-gene counts use the coordinates of the NCBI GenBank records listed above. An earlier
version of the analysis used MitoAnnotator coordinates; for CC that annotation is rotated by
928 bp relative to RefSeq NC_001606.1 (a different start position on the circular sequence), so
per-gene counts quoted from it are not directly comparable.

## Checks against the published results

All with the tool versions in `environment.yml`:

- The MP reference built with `prepare_reference.sh` (default selection, and with `-l`) is
  byte-identical to the reference used in the paper, and so are its 1-kb bins.
- The default selection reproduces the CC sequence list exactly, and `-u` the CI list.
- `bin_counts.sh` applied to the paper's MP alignment reproduces the paper's 1-kb bin counts
  byte for byte.
- `summarize.py` gives, for MP, a Pearson correlation of r = 0.93 between chromosome length and
  reads, as reported.
- End to end from the raw MP reads (22,548,578 pairs): `trim_and_map.sh` followed by
  `bin_counts.sh` reproduces the paper's trimming statistics, Bowtie2 alignment summary
  (0.71 % overall alignment rate), `flagstat` and 1-kb bin counts exactly (bin counts byte for
  byte). The run took about 20 min with 10 threads on an Apple M-series machine.
- `bam_to_reads.py --check` reproduces the bin counts of all five samples.

## Not included

Figures and the qPCR analyses of the paper are not part of this repository; the qPCR primers
and copy numbers are in the paper's Tables S2 and S3.
