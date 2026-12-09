# annot_v2: annotation of the dense nuclear regions beyond 1-kb bins

Four stages that check the bin annotation of the paper with independent methods. Products go to
`~/work/edna_revision_2612/annot_v2/` (`A` below); tools are taken from the conda environments named at the top
of each script (`repeatmod`, `repeatmasker`, `genannot`, `barrnap09`, `blast_env`, `edna_remap`, `comp`), and
stage 4 needs `python-igraph` (a separate venv). Every step is resumable (`.tmp` then rename, `DONE` markers).

| Stage | Scripts | What it does |
|---|---|---|
| 1 | `call_peaks.py`, `peak_annotation.py`, `stage1_report.py` | coverage peaks (T = 20/50/100 x the mean nuclear coverage) in place of bins; barrnap, tRNAscan-SE, TRF, RepeatMasker (Dfam Cyprinidae + Danio), blastn to 45S units; class and purity per peak |
| 2 | `run_repeatmodeler.sh`, `run_classifier.sh`, `build_full_units.py`, `stage2_rfam.sh`, `stage2_annotation.py` | species repeat library (RepeatModeler rounds 1-4 + RepeatClassifier), full 45S units with the intergenic spacer, Rfam (cmscan), re-annotation of the peaks |
| 3 | `stage3_trim.sh`, `stage3_features.py` | feature library (45S unit, family representatives, mitogenome, single-copy fragments); reads per family, 45S depth by segment, leakage check |
| 4 | `stage4_cluster.py`, `stage4_louvain.py`, `stage4_annotate.py` | reference-free graph clustering of 10^6 fish reads (mmseqs2, 90 % identity over 55 %, Louvain), two replicate samples, annotation of the clusters |
| 2-4 | `run_stages.sh`, `stages234_report.py` | runs stages 2-4 in order once the libraries exist; summary figure |

Order of commands (CODE = CC, CI, MP, JY, PP):

```
call_peaks.py CODE BAM BIN_COUNTS.tsv.gz A/peaks/CODE 8
peak_annotation.py CODE REF.fa A/peaks/CODE BIN_COUNTS.tsv.gz above_mito_function.tsv A/rdna45_units.fa 8
stage1_report.py A/peaks above_mito_summary.tsv A/stage1
run_repeatmodeler.sh CODE REF.fa A/repeatlib/CODE 5     # stopped after round 4, see below
run_classifier.sh CODE A/repeatlib/CODE 5
build_full_units.py RDNA_DIR A/stage2/rdna45_full_units.fa A/stage2/rdna45_full_units.tsv
stage2_rfam.sh A/peaks/CODE/annot/loci.fa RFAM_DIR A/stage2/CODE/annot/rfam.tblout 4
stage3_trim.sh CODE A/stage3/clean ADAPTERS.fa 3 NAME:R1:R2 ...
stage4_cluster.py CODE BAM 1000000 A/stage4/CODE 8
stage4_louvain.py A/stage4/CODE/rep1 A/stage4/CODE/rep2
run_stages.sh
stages234_report.py A A/stages234_summary.png [above_mito_summary.tsv]   # Figure S5 with the corrected bins
apply_bin_revisions.py bin_class_revisions.tsv above_mito_function.tsv top30_function.tsv   # corrections, Table S6e
```

Notes. The species libraries use the families of RepeatModeler rounds 1-4 (RepeatScout on 40 Mb, RECON on
3, 9 and 27 Mb): after a restart, `-recoverDir` resampled round 5 at 243 Mb instead of 81 Mb. The single-copy
fragments of stage 3 did not pass (CV 0.95-3.8; reads drawn in from elsewhere), so copy numbers use the mean
nuclear coverage of the genome alignment, as in the paper. RepeatExplorer2 was not available; stage 4
implements its graph clustering with the same thresholds.
