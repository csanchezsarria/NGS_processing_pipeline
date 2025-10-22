# Rule for running HaplotypeCaller
rule haplotype_caller:
    input:
        bam = "{dir}/NGS_process/alignment/{sample}.sorted.bam", # BAM files
        bai = "{dir}/NGS_process/alignment/{sample}.sorted.bam.bai", # BAM index file
        ref = "resources/v81.fasta", # Reference genome
        genome_dict = "resources/v81.dict" # Reference genome dictionary
        #bam  = rules.bam_index.output, # BAM files
        #bai  = rules.bam_index.output, # BAM index file
        #ref  = rules.genome_reference.output, # Reference genome
        #genome_dict = rules.genome_ref_dict.output # Reference genome dictionary
    output:
        gvcf = "{dir}/NGS_process/HaplotypeCaller/{chrom}/{sample}_{chrom}.g.vcf.gz" # GVCFs per sample and chrom
    log:
        "{dir}/NGS_process/logs/HaplotypeCaller/{chrom}/{sample}_{chrom}.log" # Log file
    params:
        extra = get_HaplotypeCaller_params(), # Function sourced from commom.smk: Get the HaplotypeCaller parameters
        intervals = lambda wildcards: f"{wildcards.chrom}" # Intervals (chromosome)
    threads:
        config['GATK']['HaplotypeCaller']['threads'] # Number of threads
    resources:
        mem_mb = config['GATK']['HaplotypeCaller']['mem'] # Memory allocation
    wrapper:
        "v7.5.0/bio/gatk/haplotypecaller"

# Rule for running CombineGVCFs
rule combine_gvcfs:
    input:
        gvcfs = get_sample_gvcfs, # Function sourced from commom.smk: Get the list of GVCF files
        ref = rules.genome_reference.output # Reference genome
    output:
        gvcf = "{dir}/NGS_process/CombineGVCFs/{sample}.g.vcf.gz" # GVCF per sample
    log:
        "{dir}/NGS_process/logs/CombineGVCFs/{sample}.log" # Log file
    params:
        extra = get_CombineGVCFs_params() # Function sourced from commom.smk: Get the CombineGVCFs parameters
    resources:
        mem_mb = config['GATK']['CombineGVCFs']['mem'] # Memory allocation
    wrapper:
        "v7.5.0/bio/gatk/combinegvcfs"

# Rule for running GenomicsDBImport
rule genomics_db_import:
    input:
        gvcfs = get_gvcfs_DB, # GVCFs list
        ref = rules.genome_reference.output # Reference genome
    output:
        db = directory("{dir}/NGS_process/GenomicsDB/{chrom}")
    log:
        "{dir}/NGS_process/logs/GenomicsDB/{chrom}.log"
    params:
        intervals = lambda wildcards: "{interval}".format(interval = wildcards.chrom), # Intervals per chromosome
        extra = get_GenomicsDBImport_params(),
    threads:
        config['bcftools']['threads'] # Number of threads
    resources:
        mem_mb = config["GATK"]["GenomicsDBImport"]["mem"] # Memory allocation
    wrapper:
        "v7.5.0/bio/gatk/genomicsdbimport"

# Rule for running GenotypeGVCFs
rule genotype_gvcfs:
    input:
        genomicsdb = rules.genomics_db_import.output, # Genomic database
        ref = rules.genome_reference.output # Reference genome
    output:
        vcf = "{dir}/NGS_process/GenotypeGVCFs/{chrom}/{interval_i}-{interval_e}.vcf.gz" # Interval VCFs
    log:
        "{dir}/NGS_process/logs/GenotypeGVCFs/{chrom}/{interval_i}-{interval_e}.log" # Log file
    params:
        extra = get_GenotypeGVCFs_params(), # Function sourced from commom.smk: Get the GenotypeGVCFs parameters
        intervals = lambda wildcards: "{chrom}:{interval_i}-{interval_e}".format(
            chrom = wildcards.chrom,
            interval_i = wildcards.interval_i,
            interval_e = wildcards.interval_e
        ) # Intervals (chromosome and range)
    resources:
        mem_mb = config['GATK']['GenotypeGVCFs']['mem'], # Memory allocation
        tmpdir = lambda wildcards: get_tmp(wildcards) # Function sourced from commom.smk: Get the temporary directory
    wrapper:
        "v7.5.0/bio/gatk/genotypegvcfs"

# Rule to concatenate internal sVCFs using bcftools
rule concat_raw_vcf:
    input:
        calls = get_raw_vcfs, # Function sourced from commom.smk: List of interval VCFs
        fai = rules.genome_ref_fai.output # Reference genome index
    output:
        vcf = "{dir}/NGS_process/VCF/{prefix}.raw.vcf.gz" # Raw VCF
    log:
        "{dir}/NGS_process/logs/concat_raw_vcf/{prefix}.log" # Log file
    params:
        uncompressed_bcf = False, # No bcf, only vcf format
        extra = "-Oz" # Compressed format
    threads:
        config['bcftools']['threads'] # Number of threads
    resources:
        mem_mb = config['bcftools']['mem'] # Memory allocation
    wrapper:
        "v7.5.0/bio/bcftools/concat"

# Rule to generate an index for the raw VCF
rule index_raw_vcf:
    input:
        vcf = rules.concat_raw_vcf.output # Raw VCF
    output:
        index = "{dir}/NGS_process/VCF/{prefix}.raw.vcf.gz.tbi" # Raw VCF index
    log:
        "{dir}/NGS_process/logs/index_raw_vcf/{prefix}.log" # Log file
    params:
        "-p vcf"
    wrapper:
        "v7.5.0/bio/tabix/index"