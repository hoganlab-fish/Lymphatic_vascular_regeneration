# Code

Scripts for read QC, alignment and the reference genome are in `code/scripts/`.

## Versions and reference

| Step | Tool | Version |
|---|---|---|
| Read QC | FastQC | 0.13.0 |
| Read QC summary | MultiQC | 1.35 |
| Alignment and counting | `cellranger count` | 10.1 |

Reads were aligned to GRCz11 with the Ensembl 102 annotation (`DR_GRCz11.102_scRNAseq`). The samples are `MUT-GEX` (transplant) and `WT-GEX` (control).

## Scripts

| Script | Purpose |
|---|---|
| `0.fastqc_multiqc.slurm` | FastQC on the raw FASTQs, combined into one MultiQC report |
| `1.run_cellranger_rna_relpaths.slurm` | `cellranger count` for each sample (array job) |
| `mkref_reporter.slurm` | Builds the reference with the eGFP and mCherry reporters added |
| `snapgene_extract.py` | Makes the reporter FASTA and GTF from the SnapGene map |
| `report_index.py` | Collects the HTML reports into one index page |
| `slurm_common.sh`, `stages.tsv` | Helper functions and stage table used by the scripts |


## Reporter sequences

`data/reporters/` holds the reporter sequences:

- `egfp_mcherry.fa` and `egfp_mcherry.gtf`: the eGFP (720 bp) and mCherry (711 bp) contigs, each annotated as one gene from start to stop codon.
- `ZED_E1b_-70prox1a.dna`: the SnapGene map of the transgene. The `-70prox1a` enhancer and an E1b minimal promoter drive EGFP, followed by an SV40 poly(A) signal, between Tol2 arms.
- `constructs/`: files made from the map by `snapgene_extract.py`.

To remake the constructs files (Biopython 1.77 or later, run from the repository root):

```bash
python code/scripts/snapgene_extract.py data/reporters/ZED_E1b_-70prox1a.dna \
    -o data/reporters/constructs -p REPORTER_ \
    -g "EGFP=EGFP..SV40 poly(A) signal" --trim --pad5 100 --pad3 100
```

## Reference genome

`mkref_reporter.slurm` makes a reporter version of it by appending the reporter FASTA and GTF to the base genome and running `cellranger mkref`. The reporter reference is not the one used for these data, which has no reporter contigs. Submit it from `code/scripts/`.
