process gatk_prepare_reference {

    tag "${ref_path.simpleName}"
    publishDir "${params.outdir}/gatk_ref_index", mode: 'copy'

    cpus 1
    memory '4 GB'

    input:
    val ref_path

    output:
    val ref_path, emit: ref

    script:
    """
    REF_DIR=\$(dirname ${ref_path})
    REF_NAME=\$(basename ${ref_path})
    REF_BASE=\${REF_NAME%.*}
    
    samtools faidx ${ref_path}
    
    if [ ! -f "\$REF_DIR/\${REF_BASE}.dict" ]; then
        gatk CreateSequenceDictionary \\
            -R ${ref_path} \\
            -O \$REF_DIR/\${REF_BASE}.dict
    fi
    """
}

process gatk_haplotype_caller {

    tag "${sample_id}"
    publishDir "${params.outdir}/gatk_gvcf", mode: 'copy'

    cpus 4
    memory '8 GB'
    maxForks 10

    input:
    tuple val(sample_id),
        path(realn_bam),
        path(realn_bai)
    val ref_path

    output:
    tuple val(sample_id), path("${sample_id}.gvcf.gz")

    script:
    """
    mkdir -p ./tmp
    gatk --java-options "-Xmx7g -Djava.io.tmpdir=./tmp" \\
        HaplotypeCaller \\
        -R ${ref_path} \\
        -I ${realn_bam} \\
        -ERC GVCF \\
        -O ${sample_id}.gvcf.gz
    """
}

process gatk_index_gvcf {

    tag "${sample_id}"
    publishDir "${params.outdir}/gatk_gvcf", mode: 'copy'

    cpus 1
    memory '2 GB'

    input:
    tuple val(sample_id), path(gvcf_file)

    output:
    tuple val(sample_id), path("${sample_id}.gvcf.gz"), path("${sample_id}.gvcf.gz.tbi")

    script:
    """
    mkdir -p ./tmp
    # Create index file for GVCF (required by GenomicsDBImport)
    # GATK IndexFeatureFile creates .tbi (Tabix index) file
    gatk --java-options "-Xmx1g -Djava.io.tmpdir=./tmp" \\
        IndexFeatureFile \\
        -I ${gvcf_file}
    """
}

process gatk_create_gvcf_map {

    publishDir "${params.outdir}/gatk_gvcf", mode: 'copy'

    cpus 1
    memory '1 GB'

    input:
    path gvcf_files

    output:
    path "gvcf.map"

    script:
    def gvcf_dir_abs = file("${params.outdir}/gatk_gvcf").toAbsolutePath()
    """
    GVCF_DIR="${gvcf_dir_abs}"
    if [ -d "\$GVCF_DIR" ] && [ "\$(ls -A \$GVCF_DIR/*.gvcf.gz 2>/dev/null | wc -l)" -gt 0 ]; then
        ls \$GVCF_DIR/*.gvcf.gz | awk -F"/" '{split(\$NF,a,"."); print a[1]"\\t"\$0}' > gvcf.map
    else
        echo "Warning: GVCF directory \$GVCF_DIR not found or empty, using input files" >&2
        for gvcf in ${gvcf_files}; do
            if [ -f "\$gvcf" ]; then
                GVCF_NAME=\$(basename \$gvcf)
                sample=\$(basename \$GVCF_NAME .gvcf.gz)
                GVCF_ABS=\$(readlink -f \$gvcf || realpath \$gvcf || echo \$gvcf)
                echo -e "\${sample}\t\${GVCF_ABS}"
            fi
        done > gvcf.map
    fi
    """
}

process gatk_extract_intervals {

    publishDir "${params.outdir}/gatk_intervals", mode: 'copy'

    cpus 1
    memory '1 GB'

    input:
    tuple val(sample_id), path(gvcf_file)

    output:
    path "intervals.list"

    script:
    """
    bcftools view -h ${gvcf_file} | grep "^##contig" | awk -F'[=,>]' '{print \$3 ":1-" \$5}' | sort -V > intervals.list
    """
}

process gatk_genomicsdb_import {
    tag "${interval}"

    cpus 10

    input:
        val interval
        path gvcf_map
        val project_name

    output:
        path "genomeDB_${project_name}_${interval.replaceAll(/[^a-zA-Z0-9:_-]/, '_')}.done", emit: done
        tuple val(interval), path("genomeDB_${project_name}/${interval.split(':')[0].replaceAll(/[^a-zA-Z0-9_-]/, '_')}"), emit: workspace_tuple

    script:
    def chr_name = interval.split(":")[0].replaceAll(/[^a-zA-Z0-9_-]/, '_')
    def workspace_path = "genomeDB_${project_name}/${chr_name}"
    """
    mkdir -p ./tmp
    mkdir -p genomeDB_${project_name}
    if [ -d "${workspace_path}" ]; then
        rm -rf "${workspace_path}"
    fi
    gatk --java-options "-Xmx30g -Djava.io.tmpdir=./tmp" \\
        GenomicsDBImport \\
        --sample-name-map ${gvcf_map} \\
        --genomicsdb-workspace-path ${workspace_path} \\
        --reader-threads 20 \\
        -L ${interval} \\
        --batch-size 50 \\
        --tmp-dir ./tmp
    touch genomeDB_${project_name}_${interval.replaceAll(/[^a-zA-Z0-9:_-]/, '_')}.done
    """
}

process gatk_prepare_dict {

    tag "${ref_path.simpleName}"
    publishDir "${params.outdir}/gatk_dict", mode: 'copy'

    cpus 1
    memory '4 GB'

    input:
    path ref_path

    output:
    path ref_path, emit: ref
    path "*.dict", emit: dict
    path "*.fa.fai", emit: fai

    script:
    """
    samtools faidx ${ref_path}
    gatk CreateSequenceDictionary -R ${ref_path} -O ${ref_path.baseName}.dict
    """
}

process gatk_genotype_gvcf {

    tag "${interval}"
    publishDir "${params.outdir}/gatk_genotype", mode: 'copy'

    cpus 40
    maxForks 4

    input:
    tuple val(interval), path(workspace_path), val(project_name), file(ref_path), file(ref_dict), file(ref_fai)

    output:
    path "${project_name}_${interval}.raw.vcf.gz"

    script:
    """
    mkdir -p ./tmp
    WORKSPACE_DIR=\$(readlink -f ${workspace_path} || realpath ${workspace_path} || echo ${workspace_path})
    if [ ! -d "\${WORKSPACE_DIR}" ]; then
        echo "Error: GenomicsDB workspace directory not found: \${WORKSPACE_DIR}" >&2
        exit 1
    fi
    gatk --java-options "-Xmx40g -Djava.io.tmpdir=./tmp" \\
        GenotypeGVCFs \\
        -R ${ref_path} \\
        -V gendb://\${WORKSPACE_DIR} \\
        -O ${project_name}_${interval}.raw.vcf.gz
    """
}

process gatk_merge_vcfs {

    publishDir "${params.outdir}/gatk_merge", mode: 'copy'

    cpus 8
    memory '100 GB'

    input:
    path vcf_files

    output:
    path "merge_raw.vcf"

    script:
    def sorted_vcf = vcf_files.sort { a, b ->
        def pa = (a =~ /(\D*)(\d+)/)[0]
        def pb = (b =~ /(\D*)(\d+)/)[0]
        pa[2] as int <=> pb[2] as int
    }

    def vcf_list_str = sorted_vcf.collect { "-I ${it}"}.join(' ')

    """
    mkdir -p ./tmp
    gatk --java-options "-Xmx100g -Djava.io.tmpdir=./tmp" \\
        MergeVcfs \\
        ${vcf_list_str} \\
        -O merge_raw.vcf
    """
}

process gatk_select_snp {

    publishDir "${params.outdir}/gatk_snp", mode: 'copy'

    cpus 4
    memory '10 GB'

    input:
    path merged_vcf
    val ref_path

    output:
    path "raw.snp.vcf"

    script:
    """
    mkdir -p ./tmp
    gatk --java-options "-Xmx10g -Djava.io.tmpdir=./tmp" \\
        SelectVariants \\
        -R ${ref_path} \\
        -V ${merged_vcf} \\
        --select-type SNP \\
        -O raw.snp.vcf
    """
}


process gatk_snp_postprocess {

    publishDir "${params.outdir}/gatk_snp", mode: 'copy'
    tag "max_missing: ${params.max_missing}, maf: ${params.maf}"
    cpus 24

    input:
    path raw_snp_vcf

    output:
    path "${params.max_missing}_${params.maf}.filtered.snp.id.samples_sort.vcf.gz", emit: snp_vcf
    path "${params.max_missing}_${params.maf}.filtered.snp.id.samples_sort.vcf.gz.csi", emit: snp_vcf_index

    script:
    """
    vcftools --vcf ${raw_snp_vcf} \\
        --recode --recode-INFO-all \\
        --max-missing ${params.max_missing} \\
        --maf ${params.maf} \\
        --out ${params.max_missing}_${params.maf}.filtered.snp
    ${params.vcf_norm} ${params.max_missing}_${params.maf}.filtered.snp.recode.vcf ${params.max_missing}_${params.maf}.filtered.snp.vcf
    ${params.vcf_natural_sort} ${params.max_missing}_${params.maf}.filtered.snp.vcf ${params.max_missing}_${params.maf}.filtered.snp.sorted.vcf
    ${params.assign_id} SNP ${params.max_missing}_${params.maf}.filtered.snp.sorted.vcf > ${params.max_missing}_${params.maf}.filtered.snp.id.vcf
    bcftools view --threads ${task.cpus} -W -S ${params.order_list} ${params.max_missing}_${params.maf}.filtered.snp.id.vcf -o ${params.max_missing}_${params.maf}.filtered.snp.id.samples_sort.vcf.gz
    """
}

process gatk_select_indel {

    publishDir "${params.outdir}/gatk_indel", mode: 'copy'

    cpus 4

    input:
    path merged_vcf
    val ref_path

    output:
    path "raw.indel.vcf"

    script:
    """
    mkdir -p ./tmp
    gatk --java-options "-Xmx10g -Djava.io.tmpdir=./tmp" \\
        SelectVariants \\
        -R ${ref_path} \\
        -V ${merged_vcf} \\
        --select-type INDEL \\
        -O raw.indel.vcf
    """
}


process gatk_indel_postprocess {

    publishDir "${params.outdir}/gatk_indel", mode: 'copy'
    tag "max_missing: ${params.max_missing}, maf: ${params.maf}"
    cpus 24
    memory '50 GB'

    input:
    path raw_indel_vcf

    output:
    path "${params.max_missing}_${params.maf}.filtered.indel.id.samples_sort.vcf.gz", emit: indel_vcf
    path "${params.max_missing}_${params.maf}.filtered.indel.id.samples_sort.vcf.gz.csi", emit: indel_vcf_index

    script:
    """
    vcftools --vcf ${raw_indel_vcf} \\
        --recode --recode-INFO-all \\
        --max-missing ${params.max_missing} \\
        --maf ${params.maf} \\
        --out ${params.max_missing}_${params.maf}.filtered.indel
    ${params.vcf_norm} ${params.max_missing}_${params.maf}.filtered.indel.recode.vcf ${params.max_missing}_${params.maf}.filtered.indel.vcf
    ${params.vcf_natural_sort} ${params.max_missing}_${params.maf}.filtered.indel.vcf ${params.max_missing}_${params.maf}.filtered.indel.sorted.vcf
    ${params.assign_id} INDEL ${params.max_missing}_${params.maf}.filtered.indel.sorted.vcf > ${params.max_missing}_${params.maf}.filtered.indel.id.vcf
    bcftools view --threads ${task.cpus} -W -S ${params.order_list} ${params.max_missing}_${params.maf}.filtered.indel.id.vcf -o ${params.max_missing}_${params.maf}.filtered.indel.id.samples_sort.vcf.gz
    """
}


