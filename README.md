# fish-edna-genomic-origin

Where in the genome does fish eDNA come from? This pipeline maps shotgun (metagenomic)
sequencing reads of an eDNA sample to a chromosome-level reference genome of the target fish
plus its mitogenome, counts reads in fixed-width bins (1 kb by default) and summarises how the
reads are distributed: mitochondrial versus nuclear, per chromosome, per bin, per mitochondrial
gene, and which nuclear bins are hotspots (and which annotated genes, e.g. rDNA arrays, they
overlap).

It contains the complete bioinformatic analysis of the accompanying manuscript (see
[Citation](#citation)); `paper/README.md` shows how to reproduce the paper's numbers. It works for
any species with a chromosome-level assembly and any paired-end shotgun library.

## What you get per sample

| File | Content |
|---|---|
| `SAMPLE.mapped.bam(.bai)` | mapped reads, coordinate-sorted |
| `SAMPLE.flagstat`, `SAMPLE.bowtie2.log`, `SAMPLE.trimmomatic.log` | trimming and mapping statistics |
| `SAMPLE.bin_counts.tsv` | reads per bin for the whole reference (sequence, start, end, reads) |
| `SAMPLE.per_sequence.tsv` | per chromosome / scaffold / mitogenome: length, reads, reads per Mb |
| `SAMPLE.top_bins.tsv` | the 30 bins with most reads, with overlapping genes if a GFF is given |
| `SAMPLE.hotspots.tsv` | nuclear bins with > 1,000 reads, with overlapping genes and biotypes |
| `SAMPLE.read_classes.tsv` | nuclear bins per read-count class (0-50, 50-100, 100-500, 500-1000, >=1000) |
| `SAMPLE.bin_frequency.tsv` | number of nuclear bins with each read count (for frequency plots) |
| `SAMPLE.mito_genes.tsv` | reads per mitochondrial gene (13 CDS, 2 rRNA, 22 tRNA, control region) |
| `SAMPLE.summary.tsv` | key numbers: mapping rate, mito vs. nuclear read density, bin distribution, chromosome length vs. reads correlation, top mitochondrial genes |

and `comparison.tsv`, all sample summaries side by side.

## Installation

Linux or macOS with conda (or mamba):

```bash
git clone https://github.com/sundew555/fish-edna-genomic-origin.git
cd fish-edna-genomic-origin
conda env create -f environment.yml
conda activate fish-edna-origin
bash test/run_test.sh          # synthetic end-to-end test, about a minute
```

Tools used: Trimmomatic 0.39, Bowtie2 2.5, samtools, bedtools, Python 3 with pandas, numpy and
scipy, and the NCBI Datasets CLI for downloading references. Versions tested are pinned in
`environment.yml`.

## Quick start

1. Download the reference (genome FASTA, GFF3 annotation, mitogenome FASTA and GenBank):

   ```bash
   bash scripts/fetch_reference.sh -a GCF_018340385.1 -m NC_001606.1 -o refs/common_carp
   ```

2. Check which adapters the library carries:

   ```bash
   bash scripts/adapter_check.sh reads/S1_R1.fastq.gz reads/S1_R2.fastq.gz
   ```

3. Write a tab-separated sample sheet (`-` for an optional column; relative paths are relative to
   the sheet; samples with the same `reference` name share one reference and index):

   ```
   sample	r1	r2	reference	genome	mito_fasta	mito_genbank	gff	adapters
   S1	reads/S1_R1.fastq.gz	reads/S1_R2.fastq.gz	common_carp	refs/common_carp/genome.fna.gz	refs/common_carp/mito.fasta	refs/common_carp/mito.gb	refs/common_carp/genomic.gff.gz	adapters/TruSeq3-PE.fa
   S2	reads/S2_R1.fastq.gz	reads/S2_R2.fastq.gz	common_carp	refs/common_carp/genome.fna.gz	refs/common_carp/mito.fasta	refs/common_carp/mito.gb	refs/common_carp/genomic.gff.gz	-
   ```

   An `adapters` value of `-` means `adapters/TruSeq3-PE.fa`.

4. Run everything:

   ```bash
   bash run_all.sh -i samples.tsv -o out -t 16
   ```

   Options: `-b` bin size in bp (default 1000); `-u` keep unplaced scaffolds in the reference;
   `-M` count mitochondrial genes on a separate mitogenome-only alignment; `-p` align those reads
   as pairs. Steps whose output already exists are skipped, so an interrupted run can be resumed
   with the same command.

## The steps one by one

`run_all.sh` only chains these scripts; each one can be run on its own (`-h` prints its usage).

| Script | What it does |
|---|---|
| `scripts/fetch_reference.sh -a ASM -m MT -o DIR` | NCBI assembly (`genome.fna.gz`, `genomic.gff.gz`) via `datasets`; mitogenome (`mito.fasta`, `mito.gb`) via E-utilities |
| `scripts/adapter_check.sh R1 R2` | counts TruSeq and MGI adapter starts in the first 1M reads and suggests an adapter file |
| `scripts/prepare_reference.sh -g genome -m mito.fasta -o REF` | selects sequences, writes `ref.fa`, `seq_info.tsv` (id, label, type, length), `bins.bed`, `bin_size.txt` and the Bowtie2 index `REF/index/ref` |
| `scripts/trim_and_map.sh -s S -1 R1 -2 R2 -r REF -o OUT` | Trimmomatic, Bowtie2, sort, flagstat, mapped-only BAM; `-a` adapter file, `-x` reads already trimmed, `-d` delete trimmed FASTQ afterwards |
| `scripts/bin_counts.sh REF BAM OUT.tsv` | reads per bin (`bedtools coverage -counts`) |
| `scripts/mito_align.sh -s S -m mito.fasta -o OUT` | optional mitogenome-only alignment (`run_all.sh -M`) |
| `scripts/mito_genes.py --bam BAM --genbank mito.gb -o OUT.tsv` | reads per mitochondrial feature from the GenBank annotation |
| `scripts/summarize.py --sample S --ref REF --bins BINS --outdir DIR ...` | all per-sample tables and `summary.tsv` |
| `scripts/compare_samples.py OUT.tsv S1.summary.tsv S2.summary.tsv ...` | side-by-side table |
| `scripts/bam_to_reads.py BAM REF OUT.npz` | compact per-alignment table for down-sampling; `--check BINS` confirms it reproduces the bin counts |
| `scripts/depth_metrics.py -o DIR NAME:npz:REF:clean_reads:mito.gb[:mito.npz] ...` | down-samples to a series of depths and recomputes the read-density metrics (see `paper/README.md`) |

`summarize.py` thresholds can be changed: `--top` (number of top bins), `--hotspot` (reads per
bin), `--classes` (class edges), `--top-exclude-unplaced`.

## Method details

- **Reference.** `prepare_reference.sh` classifies each sequence from its NCBI FASTA header:
  "chromosome X" / "linkage group X" = chromosome (label X), mitochondrion = mitogenome (label MT),
  everything else = unplaced. The default reference is all chromosomes in assembly order followed
  by the mitogenome. `-u` adds the unplaced scaffolds; `-l ids.txt` takes an explicit list instead
  (in the given order). The mitogenome FASTA is appended only if the assembly does not already
  contain that accession. Headers in `ref.fa` are reduced to the accession.
- **Bins.** Consecutive non-overlapping windows from position 0 of each sequence; the last bin of
  a sequence is shorter. Bin labels in the outputs are `<chromosome>_bin<k>` with k starting at 1.
- **Trimming.** Trimmomatic PE, `ILLUMINACLIP:<adapters>:2:30:10 LEADING:3 TRAILING:3
  SLIDINGWINDOW:4:15 MINLEN:36`.
- **Mapping.** Bowtie2 default settings (end-to-end, `--sensitive`) with the surviving pairs
  (`-1/-2`) and the reads whose mate was removed (`-U`). Unmapped reads are counted in
  `flagstat` and then dropped from the BAM.
- **Counting.** `bedtools coverage -counts`: the number of alignments overlapping each bin. Each
  mate of a pair counts separately, and a read crossing a bin boundary counts in both bins.
  Mitochondrial genes are counted the same way (`samtools view -c contig:start-end`), so a read
  overlapping two adjacent genes counts for both.
- **Summary.** Read density per chromosome and of the mitogenome (reads per Mb) and their ratio;
  share of nuclear bins with no reads and with < 100 reads; nuclear hotspots; Pearson and
  Spearman correlation between chromosome length and reads.

## Practical notes

- **Adapters.** DNBSEQ (MGI) instruments also sequence libraries built with Illumina TruSeq
  adapters, so the sequencing platform does not tell you which adapter file to use. Run
  `adapter_check.sh` and pass the suggested file in the `adapters` column. With the wrong file
  adapter read-through is not removed and the mapping rate of short eDNA fragments drops.
- **No MAPQ filter.** All aligned reads are kept. A read with several equally good hits is
  counted once, at the position Bowtie2 reports (chosen at random among the best hits). Repeats
  and multi-copy loci such as rDNA arrays therefore receive their share of reads instead of
  being lost, but the reads of a multi-copy family are spread over its copies. To restrict the
  analysis to uniquely placed reads, filter the BAM (e.g. `samtools view -b -q 10`) and rerun
  `bin_counts.sh` and `summarize.py`.
- **Mitochondrial reads: whole-genome alignment vs. `-M`.** By default mitochondrial genes are
  counted on the mitogenome of the whole-genome alignment, where reads compete between the
  mitogenome and nuclear sequences. Reads that match nuclear mitochondrial insertions (NUMTs)
  equally well may be placed in the nucleus. With `-M` the trimmed reads are aligned again to the
  mitogenome alone (`--sensitive`), which counts every read that resembles mitochondrial DNA,
  including NUMT-derived reads, so per-gene counts are somewhat higher. The relative ranking of
  genes is usually the same. Use one approach consistently across samples.
- **Mitochondrial gene annotation.** `mito_genes.py` needs a GenBank record with the same
  coordinates as the mitogenome in the BAM. Use the RefSeq FASTA and GenBank of the same accession
  (as `fetch_reference.sh` downloads them). If you annotate with another tool (e.g. MitoAnnotator),
  check that its sequence starts at the same position.
- **Reference choice.** Use a chromosome-level assembly of the target species. With a
  scaffold-level assembly, all sequences are classified as unplaced and the chromosome-level
  statistics are not computed. Unplaced scaffolds are excluded by default: they often contain
  collapsed repeats and rDNA copies that would absorb reads and appear as hotspots. Keep them
  (`-u`) if a large part of the assembly is unplaced, or if you need to know how many reads fall
  there. Reads of closely related species present in the same water body can map to the
  reference; for mixed communities consider mapping to all candidate genomes at once.
- **Runtime and memory.** For a 0.9 Gb genome the Bowtie2 index is about 1.2 GB on disk and takes
  roughly an hour to build with 8 threads; budget a few GB of RAM per Gb of genome. Genomes larger
  than 4 Gb need a large index (`.bt2l`), which bowtie2-build creates automatically. Trimming plus
  mapping of 22 million read pairs took about 20 min with 10 threads on a recent desktop CPU
  (expect up to an hour on older hardware); `samtools sort` uses up
  to about 5 GB. Trimmed reads
  (in `OUT/SAMPLE/clean/`) take about as much space as the raw reads; delete them with `-d` if
  you do not need `-M`. Low mapping rates (well below 1 %) are normal for environmental samples,
  most of whose DNA is not from the target fish.

## Test

`bash test/run_test.sh [WORK_DIR]` builds a synthetic genome (3 chromosomes, 1 unplaced scaffold,
mitogenome, GFF3) and 20,000 read pairs with planted mitochondrial and rRNA-gene enrichment and
adapter read-through, runs the whole pipeline and the down-sampling scripts and checks the
outputs.

## Repository layout

| Folder | Content |
|---|---|
| `run_all.sh`, `scripts/` | the pipeline described above (plus `trim_map_chunked.sh`, a resumable chunked version of trimming and mapping for libraries of several hundred million reads) |
| `analysis/` | the analyses of the paper beyond the pipeline (see below) |
| `figures/` | scripts that draw Figures 1-7 and S1-S4 and write Tables S1-S6 |
| `results/` | the result tables written by `analysis/` and used by `figures/` |
| `paper/` | read accessions, reference lists, the 1-kb bin counts of the seven tank libraries and how to reproduce the paper |
| `test/` | synthetic end-to-end test |

## Analyses of the paper

`analysis/config.sh` sets the data root (`DATA_ROOT`, default `~/work/edna_revision_2612`) and the
folders of the gibel carp and zebrafish libraries (`CC60_DIR`, `ZF_DIR`). Long steps are resumable
(products written to `.tmp` and renamed, `DONE` markers; `RESUME_all.sh` restarts everything that
is unfinished). Scripts named `*mac*` run a step on a second machine over SSH (`MAC=user@host`).
Comments inside the scripts are in Chinese.

| Scripts | Purpose |
|---|---|
| `00_refs.sh`, `remap/`, `10_local_cc60_bowtie2.sh`, `11_mac_small_libs.sh`, `13_local_crucian.sh`, `14_local_pp.sh` | references and mapping of all tank libraries with the pipeline settings |
| `02_bam_mapq_bins.sh`, `07_mapq_summary.py` | bin counts at MAPQ tiers |
| `04_qpcr_stats.py` | qPCR copies vs. read counts on locus means |
| `05_zero_inflation.py` | sensitivity to bin size and empty bins |
| `06_kraken_subsample.sh`, `10_kraken_summary.py` | taxonomic composition (Kraken2, core_nt) |
| `08_hot_bin_identity.sh`, `19_polyG_check.sh` | mismatch profile and G/C homopolymers of reads in dense bins |
| `26_mito_low_coverage.py` | low-coverage stretches of the mitogenome: genes, mismatch rate of their reads, GC content (`results/mito_low_coverage.txt`) |
| `annot_v2/` | annotation of the dense nuclear regions beyond 1-kb bins: coverage peaks, species repeat libraries, Rfam, a feature library and reference-free read clustering (see `analysis/annot_v2/README.md`) |
| `16_competitive.sh` | competitive mapping to four cyprinid genomes |
| `11_rdna_unit.sh`, `11b_rdna_unit_raw.sh`, `20_rdna_mini_summary.py` | assembly-independent 45S rDNA quantification (one rDNA unit plus the mitogenome) |
| `09_crucian_replicate.py` | crucian carp vs. gibel carp library |
| `27_carassius_mito_consensus.sh` | sensitivity of the mitogenome depth of the two *Carassius* libraries to the reference: consensus mitogenome reconstructed from each library's reads (`results/carassius_mito_consensus.tsv`) |
| `28_carassius_mito_identity.py` | consensus mitogenomes of the crucian carp and gibel carp libraries against the complete *Carassius* mitogenomes of GenBank (`results/carassius_mito_identity.tsv`) |
| `29_gibel_own_genome.sh` | gibel carp library mapped to the gibel carp assembly GCF_023724105.1 on two machines (chunked, resumable); used for Figures 1-5 and Table 1 |
| `30_export_bin_counts.py` | 1-kb bin counts of a library in the format of `paper/bin_counts` (gibel carp on its own assembly `GC`, zebrafish tank water `ZF`) |
| `12_mac_zebrafish.sh`, `mac_zf_remote.sh`, `mac_zf_rdna.sh`, `17_zebrafish_water_vs_skin.py`, `18_zebrafish_gc.py` | zebrafish tank water vs. skin tissue |
| `15_mac_public_salmon.sh`, `mac_public_salmon_remote.sh`, `21_build_rdna_mini.sh`, `22_map_mini.sh`, `23_mini_summary.py`, `24_mini_per_run.py`, `mac_pub_deep.sh`, `mac_pub_rdna.sh`, `mac_post.sh`, `pub_deep_runs.tsv`, `25_public_per_sample.py` | public shotgun metagenomes of fish-rearing waters: species-specific ITS and mitogenome references, mapping, per-sample ratios |

## Figures and tables

`figures/species_data.py` holds the shared style (Arial, at least 7 pt at the printed width of 178 mm, 0.5-pt lines, Okabe-Ito colours;
600-dpi PNG plus vector PDF) and reads the bin counts in `paper/bin_counts/`.

| Figure | Script | Input besides the bin counts |
|---|---|---|
| 1 genome-wide landscape (seven libraries) | `fig1_landscape.py` | `results/above_mito_function.tsv`, `results/zebrafish_windows_1Mb.tsv` |
| 2 concentration (with Poisson expectation), chromosomes, mitogenome | `fig2_scale.py` | none |
| 3 mitogenome coverage and gene density | `fig3_mitogenome.py` | mitogenome-only alignments (`rebuild_figdata.sh`) |
| 4 bins denser than the mitogenome | `fig3_hotspots.py` | `results/above_mito_function.tsv` |
| 5 qPCR and sequencing depth | `fig5_validation.py` | qPCR table, `results/depth_metrics_summary.tsv` |
| 6-7 rDNA unit, public metagenomes | `fig6_fig7_rdna_public.py` | `results/` |
| S1-S2 ideograms | `figS_ideograms.py` | none |
| S3 mitochondrial genes | `figS_mito_genes.py` | mitogenome-only alignments (values in `results/mito_gene_density.tsv`) |
| S4 thirty densest bins (two pages: a-d, e-g) | `figS_top_bins.py` (run twice: `... OUT_a.png CC CI MP JY`, `... OUT_b.png GC PP ZF`) | `results/top30_annotation.tsv`, `results/top30_function.tsv` |
| S5 bin-free check of the annotation | `analysis/annot_v2/stages234_report.py` | `results/annot_v2/`, `results/above_mito_summary.tsv` |

`fig1_brd_distribution.py`, `fig3_top_bins.py`, `fig4_mito_genes.py`, `fig4_mito_qpcr.py`, `fig5_qpcr.py` and `fig_depth.py`
hold the drawing functions shared by these scripts. Tables S1-S7 are written by `make_table_s*.py` and `make_tables_s4_s5_s7.py`.

The bin classes in `results/above_mito_function.tsv` and `results/top30_function.tsv` include 11 corrections found by the
bin-free check (`results/bin_class_revisions.tsv`, applied with `analysis/annot_v2/apply_bin_revisions.py`): four black
carp bins in a 45S rDNA array on chromosome 1 and seven crucian carp bins of an 852-bp satellite on chromosome 46.
`fig_above_mito_classes.py` summarises read shares by class (`results/above_mito_summary.tsv`; before the corrections:
`results/above_mito_summary_first_annotation.tsv`). The summary tables of the check are in `results/annot_v2/`.

See [`paper/README.md`](paper/README.md) for the assemblies, sequence lists, read accessions,
options, the down-sampling analysis and the checks against the published results.

## Citation

If you use this pipeline, please cite the accompanying manuscript:

> Ribosomal DNA arrays rival the mitogenome in fish environmental DNA from closed rearing waters:
> a chromosome-resolved shotgun analysis. (in review)

## License

MIT, see [LICENSE](LICENSE).
