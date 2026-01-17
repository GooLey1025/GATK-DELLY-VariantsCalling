#!/usr/bin/env nextflow
nextflow.enable.dsl=2

params.bam_glob = '705rice_bam/*.realn.bam'  // BAM file glob pattern, e.g., "705rice_bam/*.realn.bam" or "/path/to/*.bam"
params.ref = 'Nip.Chr.fa'
params.outdir = '705rice_linear'
params.project_name = '705rice_linear'
params.beagle = '/data/home/gulei/softwares/beagle.29Oct24.c8e.jar'
params.vcf_norm_path = './scripts/vcf_norm'
params.vcf_natural_sort_path = './scripts/vcf_natural_sort.sh'
params.assign_id_path = './scripts/assign_id.sh'
params.gatk_call_switch = true
params.delly_sv_call_switch = true
params.maf = "0.05"
params.max_missing = "0.5"
params.order_list_path = '705rice_order.list'

params.vcf_natural_sort = file(params.vcf_natural_sort_path).toAbsolutePath() // convert relative path to absolute path
params.vcf_norm = file(params.vcf_norm_path).toAbsolutePath() // convert relative path to absolute path
params.assign_id = file(params.assign_id_path).toAbsolutePath() // convert relative path to absolute path
params.order_list = file(params.order_list_path).toAbsolutePath() // convert relative path to absolute path

include { gatk_prepare_reference; gatk_haplotype_caller; gatk_index_gvcf; gatk_create_gvcf_map; gatk_extract_intervals; gatk_genomicsdb_import; gatk_genotype_gvcf; gatk_merge_vcfs; gatk_select_snp; gatk_snp_postprocess; gatk_select_indel; gatk_indel_postprocess } from './modules/gatk4'
include { delly_sv_call; delly_merge_sites; delly_sv_genotype; bcftools_merge_genotype; delly_germline_filter; no_germline_filter_impute } from './modules/delly'

workflow {
    ref_ch = Channel.value( file(params.ref) )
    
    // Read BAM files using specified glob pattern
    bam_files = Channel.fromPath(params.bam_glob)
        .map { file ->
            // Extract sample ID by removing common suffixes
            def sample_id = file.baseName
            // Remove common suffixes if present
            sample_id = sample_id.replaceAll(/\.realn$/, '')
            sample_id = sample_id.replaceAll(/\.bam$/, '')
            def bai_file = file.parent.resolve("${file.name}.bai")
            tuple(sample_id, file, bai_file)
        }
    
    if (params.gatk_call_switch) {
        // GATK4 workflow - prepare reference (create index and dict)
        gatk_ref_prepared = gatk_prepare_reference(ref_ch)
        gatk_ref_path_ch = gatk_ref_prepared.ref
        
        gatk_haplotype_caller(bam_files, gatk_ref_path_ch)
        
        // Index GVCF files (required by GenomicsDBImport)
        gatk_index_gvcf(gatk_haplotype_caller.out)
        
        gvcf_collected = gatk_index_gvcf.out
            .map { sample_id, gvcf_file, idx_file -> gvcf_file }
            .collect()
        gvcf_map_ch = gatk_create_gvcf_map(gvcf_collected)
        
        // Extract only sample_id and gvcf_file from the 3-element tuple for gatk_extract_intervals
        gvcf_for_intervals = gatk_index_gvcf.out
            .map { sample_id, gvcf_file, idx_file -> tuple(sample_id, gvcf_file) }
            .first()
        intervals_list_ch = gatk_extract_intervals(gvcf_for_intervals)
        intervals_ch = intervals_list_ch.splitText() | map { it.trim() } | filter { it }
        
        project_name_ch = Channel.value(params.project_name)
        gatk_genomicsdb_import(intervals_ch, gvcf_map_ch, project_name_ch)

        // Use reference files prepared by gatk_prepare_reference (dict and fai already exist)
        // Build paths for dict and fai files based on reference path
        // These files are created by gatk_prepare_reference in the same directory
        ref_dict_fai_ch = gatk_ref_path_ch
            .map { ref_path ->
                def ref_file = file(ref_path)
                def ref_base = ref_file.getName().replaceAll(/\.[^.]*$/, '')
                def ref_dir = ref_file.getParent()
                // Files created by gatk_prepare_reference in the reference directory
                def dict_file = file("${ref_dir}/${ref_base}.dict")
                def fai_file = file("${ref_file}.fai")
                tuple(ref_file, dict_file, fai_file)
            }
        

        // Combine all inputs for gatk_genotype_gvcf
        // Format: tuple(val(interval), path(workspace_path), val(project_name), path(ref_path), path(ref_dict), path(ref_fai))
        ch_for_genotype = gatk_genomicsdb_import.out.workspace_tuple
            .combine(project_name_ch)
            .combine(ref_dict_fai_ch)
            .map { interval, workspace_path, proj_name, ref_file, dict_file, fai_file ->
                tuple(interval, workspace_path, proj_name, ref_file, dict_file, fai_file)
            }
        gatk_genotype_gvcf(ch_for_genotype)
        
        vcf_collected = gatk_genotype_gvcf.out.collect()
        gatk_merge_vcfs(vcf_collected)
        
        // SNP workflow
        gatk_select_snp(gatk_merge_vcfs.out, gatk_ref_path_ch)
        gatk_snp_postprocess(gatk_select_snp.out)
        
        // INDEL workflow
        gatk_select_indel(gatk_merge_vcfs.out, gatk_ref_path_ch)
        gatk_indel_postprocess(gatk_select_indel.out)
    }
    
    if (params.delly_sv_call_switch) {
        // Delly workflow
        delly_sv_call(bam_files, ref_ch)
        delly_sites_collected = delly_sv_call.out
            .map { sample_id, bcf_file -> bcf_file }
            .collect()
        delly_merge_sites(delly_sites_collected)
        delly_sv_genotype(bam_files, delly_merge_sites.out, ref_ch)
        delly_genotype_collected = delly_sv_genotype.out
            .map { sample_id, bcf_file -> bcf_file }
            .collect()
        bcftools_merge_genotype(delly_genotype_collected)
        delly_germline_filter(bcftools_merge_genotype.out.bcf, bcftools_merge_genotype.out.index)
        no_germline_filter_impute(bcftools_merge_genotype.out.bcf, bcftools_merge_genotype.out.index)
    }
    if (params.gatk_call_switch && params.delly_sv_call_switch) {
        beagle_concat_vcfs(gatk_snp_postprocess.out.snp_vcf, gatk_snp_postprocess.out.snp_vcf_index, gatk_indel_postprocess.out.indel_vcf, gatk_indel_postprocess.out.indel_vcf_index, delly_germline_filter.out.sv_vcf, delly_germline_filter.out.sv_vcf_index)
        beagle_impute(beagle_concat_vcfs.out.concat_vcf)
        beagle_split_variants(beagle_impute.out.impute_vcf, gatk_snp_postprocess.out.snp_vcf, gatk_indel_postprocess.out.indel_vcf, delly_germline_filter.out.sv_vcf)
        beagle_postprocess_snp(beagle_split_variants.out.snp_tmp_vcf, gatk_snp_postprocess.out.snp_vcf)
        beagle_postprocess_indel(beagle_split_variants.out.indel_tmp_vcf, gatk_indel_postprocess.out.indel_vcf)
        beagle_postprocess_sv(beagle_split_variants.out.sv_tmp_vcf, delly_germline_filter.out.sv_vcf)
    }
}


process beagle_concat_vcfs {
    publishDir params.outdir, mode: 'copy', pattern: "*.vcf"
    tag "${params.max_missing}_${params.maf}"
    input:
    path snp_vcf
    path snp_vcf_index
    path indel_vcf
    path indel_vcf_index
    path sv_vcf
    path sv_vcf_index

    output:
    path "all.${params.max_missing}_${params.maf}.vcf", emit: concat_vcf

    script:
    """
    bcftools concat -a ${snp_vcf} ${indel_vcf} ${sv_vcf} -o all.${params.max_missing}_${params.maf}.vcf
    """
}

process beagle_impute {
    publishDir params.outdir, mode: 'copy', pattern: "*.vcf.gz"
    tag "${params.max_missing}_${params.maf}"

    cpus 64
    memory '300 GB'

    input:
    path concat_vcf

    output:
    path "all.${params.max_missing}_${params.maf}.impute.vcf.gz", emit: impute_vcf

    script:
    """
    mkdir -p ./beagle_TMP
    java -Xmx${task.memory.toGiga()}g -Djava.io.tmpdir=./beagle_TMP \\
        -jar ${params.beagle} \\
        gt=${concat_vcf} \\
        out=./all.${params.max_missing}_${params.maf}.impute
    """
}

process beagle_split_variants {
    publishDir params.outdir, mode: 'copy', pattern: "*.tmp.vcf"
    tag "${params.max_missing}_${params.maf}"
    input:
    path impute_vcf
    path snp_vcf
    path indel_vcf
    path sv_vcf

    output:
    path "${params.project_name}.snp.impute.tmp.vcf", emit: snp_tmp_vcf
    path "${params.project_name}.indel.impute.tmp.vcf", emit: indel_tmp_vcf
    path "${params.project_name}.sv.impute.tmp.vcf", emit: sv_tmp_vcf

    script:
    """
    bcftools view -i 'ID ~ "^SNP-"' ${impute_vcf} -o ${params.project_name}.snp.impute.tmp.vcf
    bcftools view -i 'ID ~ "^INDEL-"' ${impute_vcf} -o ${params.project_name}.indel.impute.tmp.vcf
    bcftools view -i 'ID ~ "^SV-"' ${impute_vcf} -o ${params.project_name}.sv.impute.tmp.vcf
    """
}

process beagle_postprocess_snp {
    publishDir params.outdir, mode: 'copy', pattern: "*.impute.vcf"
    tag "${params.max_missing}_${params.maf}"
    input:
    path snp_tmp_vcf
    path snp_vcf

    output:
    path "snp.${params.max_missing}_${params.maf}.impute.vcf", emit: snp_impute_vcf

    script:
    """
    bcftools view -h ${snp_vcf} > ${params.project_name}.snp.header
    bcftools reheader -h ${params.project_name}.snp.header ${snp_tmp_vcf} > ${params.project_name}.snp.${params.max_missing}_${params.maf}.impute.vcf
    bcftools norm -m -both ${params.project_name}.snp.${params.max_missing}_${params.maf}.impute.vcf -o ${params.project_name}.snp.${params.max_missing}_${params.maf}.impute.biallelic.vcf
    ${params.assign_id} SNP ${params.project_name}.snp.${params.max_missing}_${params.maf}.impute.biallelic.vcf > snp.${params.max_missing}_${params.maf}.impute.vcf
    """
}

process beagle_postprocess_indel {
    publishDir params.outdir, mode: 'copy', pattern: "*.impute.vcf"
    tag "${params.max_missing}_${params.maf}"
    input:
    path indel_tmp_vcf
    path indel_vcf

    output:
    path "indel.${params.max_missing}_${params.maf}.impute.vcf", emit: indel_impute_vcf

    script:
    """
    bcftools view -h ${indel_vcf} > ${params.project_name}.indel.header
    bcftools reheader -h ${params.project_name}.indel.header ${indel_tmp_vcf} > ${params.project_name}.indel.${params.max_missing}_${params.maf}.impute.vcf
    bcftools norm -m -both ${params.project_name}.indel.${params.max_missing}_${params.maf}.impute.vcf -o ${params.project_name}.indel.${params.max_missing}_${params.maf}.impute.biallelic.vcf
    ${params.assign_id} INDEL ${params.project_name}.indel.${params.max_missing}_${params.maf}.impute.biallelic.vcf > indel.${params.max_missing}_${params.maf}.impute.vcf
    """
}

process beagle_postprocess_sv {
    publishDir params.outdir, mode: 'copy', pattern: "*.impute.vcf"
    tag "${params.max_missing}_${params.maf}"
    input:
    path sv_tmp_vcf
    path sv_vcf

    output:
    path "sv.${params.max_missing}_${params.maf}.impute.vcf", emit: sv_impute_vcf

    script:
    """
    bcftools view -h ${sv_vcf} > ${params.project_name}.sv.header
    bcftools reheader -h ${params.project_name}.sv.header ${sv_tmp_vcf} > ${params.project_name}.sv.${params.max_missing}_${params.maf}.impute.vcf
    bcftools norm -m -both ${params.project_name}.sv.${params.max_missing}_${params.maf}.impute.vcf -o ${params.project_name}.sv.${params.max_missing}_${params.maf}.impute.biallelic.vcf
    ${params.assign_id} SV ${params.project_name}.sv.${params.max_missing}_${params.maf}.impute.biallelic.vcf > sv.${params.max_missing}_${params.maf}.impute.vcf
    """
}
