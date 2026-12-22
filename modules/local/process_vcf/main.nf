process PROCESS_VCF {
    label 'process_single'
    tag "${meta.id}"

    // Using artic as it has both bcftools and pysam required here
    //  May look into a different container later
    // process_gvcf.py is from https://github.com/jts/ncov2019-artic-nf/blob/master/bin/process_gvcf.py with some small updates
    //  Notably adding in the genotype format as 1 for variants to work with newer bcftools, a slight qual filter, and tsv output to table later
    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/artic:1.11.1--pyhdfd78af_0' :
        'biocontainers/artic:1.11.1--pyhdfd78af_0' }"

    input:
    tuple val(meta), path(vcf), path(bam), path(bai)
    path reference

    output:
    tuple val(meta), path("${prefix}.consensus.norm.vcf.gz"), path("${prefix}.consensus.norm.vcf.gz.tbi"), emit: consensus_vcf
    tuple val(meta), path("${prefix}.consensus.tsv"), emit: variants_tsv
    path "versions.yml", emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def args = task.ext.args ?: ''
    """
    # Process the VCF
    process_vcf.py \\
        $args \\
        -c ${prefix}.consensus.vcf \\
        -v ${prefix}.variants.vcf \\
        -t ${prefix}.consensus.tsv \\
        $vcf \\
        $bam

    # Normalize variant records into canonical VCF representation
    bcftools norm \\
        -f $reference \\
        ${prefix}.consensus.vcf \\
        > ${prefix}.consensus.norm.vcf

    # Final combined VCF for reporting
    bgzip -f ${prefix}.consensus.norm.vcf
    tabix -p vcf ${prefix}.consensus.norm.vcf.gz

    # Versions #
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version 2>&1 | head -n1 | sed 's/^.*bcftools //; s/ .*\$//')
        python: \$(python --version | sed 's/Python //g')
        process_vcf: 0.3.0
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}.consensus.norm.vcf.gz
    touch ${meta.id}.consensus.norm.vcf.gz.tbi

    touch ${meta.id}.variants.vcf

    touch ${meta.id}.consensus.tsv

    # Versions #
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version 2>&1 | head -n1 | sed 's/^.*bcftools //; s/ .*\$//')
        python: \$(python --version | sed 's/Python //g')
        process_vcf: 0.3.0
    END_VERSIONS
    """
}
