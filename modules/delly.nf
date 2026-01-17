process delly_sv_call {

    tag "${sample_id}"
    publishDir "${params.outdir}/delly_sv", mode: 'copy'

    cpus 8
    maxForks 10

    input:
    tuple val(sample_id),
        path(markdup_bam),
        path(markdup_bai)
    val ref_path

    output:
    tuple val(sample_id), path("${sample_id}.sites.bcf")

    script:
    """
    delly call -g ${ref_path} -o ${sample_id}.sites.bcf ${markdup_bam}
    """
}

process delly_merge_sites {

    publishDir "${params.outdir}/delly_merge", mode: 'copy'

    cpus 8
    memory '32 GB'

    input:
    path site_list

    output:
    path "sites.bcf"

    script:
    """
    delly merge -o sites.bcf ${site_list.join(' ')}
    """
}

process delly_sv_genotype {

    tag "${sample_id}"
    publishDir "${params.outdir}/delly_geno", mode: 'copy'

    cpus 8
    memory '16 GB'

    input:
    tuple val(sample_id),
        path(markdup_bam),
        path(markdup_bai)
    path merged_sites_bcf
    val ref_path

    output:
    tuple val(sample_id), path("${sample_id}.geno.bcf")

    script:
    """
    delly call -g ${ref_path} -v ${merged_sites_bcf} -o ${sample_id}.geno.bcf ${markdup_bam}
    bcftools index -f ${sample_id}.geno.bcf
    """
}

process bcftools_merge_genotype {

    publishDir "${params.outdir}/merged_geno", mode: 'copy'

    cpus 16
    memory '32 GB'

    input:
    path genotype_bcfs

    output:
    path "merged.genotype.bcf", emit: bcf
    path "merged.genotype.bcf.csi", emit: index

    script:
    """
    for bcf in ${genotype_bcfs}; do
        if [ ! -f "\${bcf}.csi" ] && [ ! -f "\${bcf%.*}.csi" ]; then
            bcftools index -f \${bcf}
        fi
    done
    
    bcftools merge -m id -O b -o merged.genotype.bcf ${genotype_bcfs.join(' ')}
    bcftools index -f merged.genotype.bcf
    """
}

process delly_germline_filter {

    publishDir "${params.outdir}/delly_germline", mode: 'copy'
    tag "max_missing: ${params.max_missing}, maf: ${params.maf}"
    cpus 4

    input:
    path merged_bcf
    path merged_bcf_index

    output:
    path "germline.sorted.vcf"
    path "${params.max_missing}_${params.maf}.filtered.germline.id.samples_sort.multiallelic.vcf.gz", emit: sv_vcf
    path "${params.max_missing}_${params.maf}.filtered.germline.id.samples_sort.multiallelic.vcf.gz.csi", emit: sv_vcf_index
    script:
    """
    delly filter -q 15 -a ${params.maf} -r 0.5 -p -f germline -o germline.bcf ${merged_bcf}
    bcftools view germline.bcf > germline.vcf
    ${params.vcf_natural_sort} germline.vcf germline.sorted.vcf
    vcftools --vcf germline.sorted.vcf --recode --recode-INFO-all --max-missing ${params.max_missing} --maf ${params.maf} --out germline.filter
    ${params.vcf_norm} germline.filter.recode.vcf ${params.max_missing}_${params.maf}.filtered.germline.vcf 
    ${params.assign_id} SV ${params.max_missing}_${params.maf}.filtered.germline.vcf > ${params.max_missing}_${params.maf}.filtered.germline.id.vcf
    bcftools view -S ${params.order_list} ${params.max_missing}_${params.maf}.filtered.germline.id.vcf -o ${params.max_missing}_${params.maf}.filtered.germline.id.samples_sort.vcf.gz
    bcftools norm --threads ${task.cpus} -m +any -W ${params.max_missing}_${params.maf}.filtered.germline.id.samples_sort.vcf.gz -o ${params.max_missing}_${params.maf}.filtered.germline.id.samples_sort.multiallelic.vcf.gz
    """
}

process no_germline_filter_impute {

    publishDir "${params.outdir}/delly_no_germline", mode: 'copy'
    tag "max_missing: ${params.max_missing}, maf: ${params.maf}"
    cpus 4
    memory '8 GB'

    input:
    path merged_bcf
    path merged_bcf_index

    output:
    path "merged.genotype.pass.sorted.vcf", emit: vcf
    path "${params.max_missing}_${params.maf}.filtered.merged.genotype.id.samples_sort.multiallelic.vcf.gz", emit: sv_vcf
    path "${params.max_missing}_${params.maf}.filtered.merged.genotype.id.samples_sort.multiallelic.vcf.gz.csi", emit: sv_vcf_index

    script:
    """
    bcftools view -f PASS ${merged_bcf} > merged.genotype.pass.vcf
    ${params.vcf_natural_sort} merged.genotype.pass.vcf merged.genotype.pass.sorted.vcf
    vcftools --vcf merged.genotype.pass.sorted.vcf --recode --recode-INFO-all --max-missing ${params.max_missing} --maf ${params.maf} --out ${params.max_missing}_${params.maf}.filter
    ${params.vcf_norm} ${params.max_missing}_${params.maf}.filter.recode.vcf ${params.max_missing}_${params.maf}.filtered.merged.genotype.vcf
    ${params.assign_id} SV ${params.max_missing}_${params.maf}.filtered.merged.genotype.vcf > ${params.max_missing}_${params.maf}.filtered.merged.genotype.id.vcf
    bcftools view --threads ${task.cpus} -W -S ${params.order_list} ${params.max_missing}_${params.maf}.filtered.merged.genotype.id.vcf -o ${params.max_missing}_${params.maf}.filtered.merged.genotype.id.samples_sort.vcf.gz
    bcftools norm --threads ${task.cpus} -m +any -W ${params.max_missing}_${params.maf}.filtered.merged.genotype.id.samples_sort.vcf.gz -o ${params.max_missing}_${params.maf}.filtered.merged.genotype.id.samples_sort.multiallelic.vcf.gz
    """
}
