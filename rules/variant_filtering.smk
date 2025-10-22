# Rule for selecting variants using GATK SelectVariants
rule select_variants:
    input:
        vcf = rules.concat_raw_vcf.output, # VCF from bcftools_concat
        index = rules.index_raw_vcf.output, # VCF index
        ref = rules.genome_reference.output.fasta # Reference genome
    output:
        vcf = "{dir}/NGS_process/VCF/{prefix}.biallelic.vcf.gz" # Biallelic VCF
    log:
        "{dir}/NGS_process/logs/select_variants/{prefix}.log" # Log file
    params:
        extra = get_SelectVariants_params() # Function sourced from commom.smk: Get the SelectVariants parameters
    resources:
        mem_mb = config['GATK']['SelectVariants']['mem'] # Memory in MB
    wrapper:
        "v7.5.0/bio/gatk/selectvariants"

# Rule for filtering variants using GATK VariantFiltration
rule variant_filtering:
    input:
        vcf = rules.select_variants.output, # VCF from select_variants
        ref = rules.genome_reference.output.fasta # Reference genome
    output:
        vcf = "{dir}/NGS_process/VCF/{prefix}.hardfiltered.vcf.gz" # Hard-filtered VCF
    log:
        "{dir}/NGS_process/logs/variant_filtering/{prefix}.log" # Log file
    params:
        filters = config["GATK"]["VariantFiltering"]["filters"] # Filters sourced directly from config
    resources:
        mem_mb = config['GATK']['VariantFiltering']['mem'] # Memory in MB
    wrapper:
        "v7.5.0/bio/gatk/variantfiltration"

# Rule for MAF & missingness filtering using VCFtools
rule maf_filtering:
    input:
        vcf = rules.variant_filtering.output.vcf  # "{dir}/NGS_process/VCF/{prefix}.hardfiltered.vcf.gz"
    output:
        vcf = "{dir}/NGS_process/VCF/{prefix}.maffiltered.vcf.gz",  # MAF-filtered VCF
        tbi = "{dir}/NGS_process/VCF/{prefix}.maffiltered.vcf.gz.tbi"  # Index
    log:
        "{dir}/NGS_process/logs/maf_filtering/{prefix}.log"  # Log file
    params:
        maf = config['vcftools']['maf'],
        missingness = config['vcftools']['missingness']
    resources:
        mem_mb = config['vcftools']['mem']  # Memory in MB
    threads: config['vcftools']['threads']  # Number of threads
    conda:
        "../envs/vcftools.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname {log})"
        mkdir -p "$(dirname {output.vcf})"

        vcftools \
          --gzvcf {input.vcf} \
          --max-missing {params.missingness} \
          --maf {params.maf} \
          --recode \
          --recode-INFO-all \
          --stdout 2> {log} \
        | bgzip -@ {threads} 2>> {log} > {output.vcf}

        tabix -p vcf {output.vcf} >> {log} 2>&1
        """