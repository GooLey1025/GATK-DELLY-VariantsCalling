# GATK-DELLY-VariantsCalling

This repository provides a Nextflow (DSL2) pipeline for joint variant discovery, genotyping, filtering, and imputation across a cohort of rice whole-genome sequencing samples aligned to a linear reference genome.

## Overview

Given a directory of per-sample BAM/BAI files and a reference FASTA, the workflow performs comprehensive variant calling and genotyping:

### SNP/INDEL Calling (GATK4 Best Practices)

- Per-sample GVCF generation (HaplotypeCaller, GVCF mode)
- GenomicsDBImport + GenotypeGVCFs for cohort joint genotyping per interval/contig
- Merge per-interval VCFs into a genome-wide callset
- Split into SNP and INDEL sets and apply cohort filters (MAF / missing rate)
- Normalize, sort, assign consistent variant IDs, and reorder samples using a provided sample order list

### Structural Variant (SV) Calling and Cohort Genotyping (Delly)

- Per-sample SV discovery (delly call) to generate SV site BCFs
- Merge cohort SV sites into a unified site set (delly merge)
- Re-genotype each sample against the unified SV site set (delly call -v)
- Merge cohort SV genotypes into a single multi-sample BCF
- Optional post-processing with either Delly germline filtering or a PASS-only track, followed by the same cohort filters/normalization/ID assignment/sample ordering

### Cross-Type Imputation (Beagle)

- Concatenate SNP + INDEL + SV into a combined VCF
- Run Beagle to impute missing genotypes
- Split the imputed callset back into SNP/INDEL/SV using ID prefixes
- Reheader to match original metadata and normalize to biallelic records

## Output Structure

All intermediate and final outputs are published into structured subfolders under the configured output directory:

- `gatk_gvcf/` - Per-sample GVCF files
- `gatk_snp/` - SNP variant callsets
- `gatk_indel/` - INDEL variant callsets
- `delly_sv/` - Per-sample SV discovery results
- `delly_geno/` - SV genotyping results
- `merged_geno/` - Merged genotype files
- Imputation outputs - Beagle imputed variants by type


## Requirements

The following software must be installed and available in the **system environment ($PATH)** before running the pipeline:
- nextflow
- java
- gatk
- delly
- bcftools
- samtools
- vcftools
- bgzip
- tabix

**Note**: The executable names are case-sensitive and must exactly match those listed above. Beagle is specified via the `--beagle` parameter (JAR file path) and does not need to be in PATH.

## Configuration

All parameters can be provided either via the command line or a Nextflow configuration file.

### Input Parameters

| Parameter | Description | Required/Default |
|-----------|-------------|------------------|
| `--bam_glob` | BAM file glob pattern (e.g., `705rice_bam/*.realn.bam`, `/path/to/*.bam`). Must include directory path and file pattern. Corresponding `.bai` index files must exist | Yes |
| `--ref` | Reference genome FASTA file path | Yes |
| `--outdir` | Output directory for all results | Yes |
| `--project_name` | Project name used for output file naming | Yes |
| `--beagle` | Path to Beagle JAR file (e.g., `beagle.29Oct24.c8e.jar`) | Yes |
| `--vcf_norm_path` | Path to `vcf_norm` script | `./scripts/vcf_norm` |
| `--vcf_natural_sort_path` | Path to `vcf_natural_sort.sh` script | `./scripts/vcf_natural_sort.sh` |
| `--assign_id_path` | Path to `assign_id.sh` script | `./scripts/assign_id.sh` |
| `--order_list_path` | Path to sample order list file (one sample ID per line), determines sample order in output VCFs | `705rice_order.list` |
| `--gatk_call_switch` | Enable/disable GATK SNP/INDEL calling | `true` |
| `--delly_sv_call_switch` | Enable/disable DELLY SV calling | `true` |
| `--maf` | Minimum allele frequency threshold for filtering | `0.05` |
| `--max_missing` | Maximum missing data rate threshold for filtering | `0.5` |

## Command Example

### Basic Usage

Run the complete pipeline with default parameters:

```bash
nextflow run main.nf \
    --bam_glob "705rice_bam/*.realn.bam" \
    --ref Nip.Chr.fa \
    --outdir 705rice_var_call \
    --project_name 705rice \
    --beagle /path/to/beagle.29Oct24.c8e.jar \
    --order_list_path 705rice_order.list
```

### Run Only GATK Calling (Skip SV Calling)

```bash
nextflow run main.nf \
    --bam_glob "705rice_bam/*.realn.bam" \
    --ref Nip.Chr.fa \
    --outdir 705rice_linear \
    --project_name 705rice_linear \
    --beagle /path/to/beagle.29Oct24.c8e.jar \
    --delly_sv_call_switch false \
    --order_list_path 705rice_order.list
```

### Run Only SV Calling (Skip GATK Calling)

```bash
nextflow run main.nf \
    --bam_glob "705rice_bam/*.realn.bam" \
    --ref Nip.Chr.fa \
    --outdir 705rice_linear \
    --project_name 705rice_linear \
    --beagle /path/to/beagle.29Oct24.c8e.jar \
    --gatk_call_switch false \
    --order_list_path 705rice_order.list
```

### Resume Execution

If the pipeline fails or is interrupted, resume from the last successful step:

```bash
nextflow run main.nf -resume [previous parameters...]
```