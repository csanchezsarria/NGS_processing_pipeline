# Rule for compute the read depth at each position per sample
rule bam_depth:
    input:
        bams = rules.align_reads.output # Sorted BAM
    output:
        "{dir}/NGS_process/bam_depth/{sample}.bam_depth.txt" # Text file with depth stats
    log:
        "{dir}/NGS_process/logs/bam_depth/{sample}.bam_depth.log" # Log files
    params:
        extra = "" # Optional additional parameters as string
    wrapper:
        "v7.5.0/bio/samtools/depth"

# Rule to generate depth statistics and plots per sample
rule bam_depth_sample:
    input:
        rules.bam_depth.output # Text files with depth stats
    output:
        csv = "{dir}/NGS_process/bam_report/{sample}.bam_depth.csv", # CSVs with BAM depth stats per sample
        pdf = "{dir}/NGS_process/bam_report/{sample}.bam_depth.pdf" # Plots of BAM depth stats per sample
    log:
        "{dir}/NGS_process/logs/bam_report/{sample}.bam_depth.log" # Log file
    conda:
        "../envs/r_depth.yaml" # Conda enviroment
    script:
        "../scripts/bam_depth_sample.R" # R script

# Rule to generate depth statistics and plots globally
rule bam_depth_global:
    input:
        get_depth_csvs # Function sourced from common.smk: Calls all CSVs files with depth stats
    output:
        csv = "{dir}/NGS_process/bam_report/{prefix}.bam_depth.csv", # CSVs with BAM depth stats globally
        pdf = "{dir}/NGS_process/bam_report/{prefix}.bam_depth.pdf" # Plots of BAM depth stats globally
    log:
        "{dir}/NGS_process/logs/bam_report/{prefix}.bam_depth.log" # Log files
    params:
        batch_size = config["BAM_plots"]["batch_size"],
        order_by   = config["BAM_plots"]["order_by"],
        decreasing = config["BAM_plots"]["decreasing"]
    conda:
        "../envs/r_depth.yaml" # Conda enviroment
    script:
        "../scripts/bam_depth_global.R" # R script

# Rule for VCF stats
rule vcf_stats:
    input:
        vcf = "{dir}/NGS_process/VCF/{prefix}.{vcf_type}.vcf.gz" # Call all the VCF files
    output:
        stats_dir = directory("{dir}/NGS_process/VCF_stats/{prefix}.{vcf_type}") # Output directory
    params:
        bcftools = config["bcftools"]["path"] # Path to the tool
    log:
        "{dir}/NGS_process/logs/VCF_stats/{prefix}.{vcf_type}.log" # Log file
    conda:
        "../envs/vcftools.yaml" # Conda enviroment
    shell:
        r"""
        mkdir -p {output.stats_dir}
        
        {params.bcftools} query -l {input.vcf} > {output.stats_dir}/{wildcards.prefix}.list.samples.txt
        {params.bcftools} stats {input.vcf} > {output.stats_dir}/{wildcards.prefix}.stats.txt

        vcftools --gzvcf {input.vcf} --freq2           --out {output.stats_dir}/{wildcards.prefix}
        vcftools --gzvcf {input.vcf} --site-quality    --out {output.stats_dir}/{wildcards.prefix}
        vcftools --gzvcf {input.vcf} --site-mean-depth --out {output.stats_dir}/{wildcards.prefix}
        vcftools --gzvcf {input.vcf} --depth           --out {output.stats_dir}/{wildcards.prefix}
        vcftools --gzvcf {input.vcf} --missing-site    --out {output.stats_dir}/{wildcards.prefix}
        vcftools --gzvcf {input.vcf} --missing-indv    --out {output.stats_dir}/{wildcards.prefix}
        vcftools --gzvcf {input.vcf} --hardy           --out {output.stats_dir}/{wildcards.prefix}
        vcftools --gzvcf {input.vcf} --het             --out {output.stats_dir}/{wildcards.prefix}
        """

# Rule to make summary of VCF stats
rule vcf_stats_summary:
    input:
        stats_dir = "{dir}/NGS_process/VCF_stats/{prefix}.{vcf_type}" # Directory with the stats files
    output:
        csv = "{dir}/NGS_process/VCF_stats/{prefix}.{vcf_type}.summary.csv" # Summary stats
    log:
        "{dir}/NGS_process/logs/VCF_stats/{prefix}.{vcf_type}.summary.log" # Log file
    conda:
        "../envs/vcftools.yaml" # Conda enviroment
    script:
        "../scripts/VCF_stats_summary.R" # R script

# Rule to generate plots from VCF stats using R
rule vcf_stats_plots:
    input:
        stats_dir = "{dir}/NGS_process/VCF_stats/{prefix}.{vcf_type}", # Directory with the stats files
        summary   = "{dir}/NGS_process/VCF_stats/{prefix}.{vcf_type}.summary.csv" # Summary stats
    output:
        pdf = "{dir}/NGS_process/VCF_stats/{prefix}.{vcf_type}.plots.pdf" # Plots
    params:
        script = "scripts/VCF_stats_visualizations.R", # R script
        maf = config["VCF_stats_plots"]["thresholds"]["maf"],
        qual = config["VCF_stats_plots"]["thresholds"]["qual"],
        min_depth = config["VCF_stats_plots"]["thresholds"]["min_depth"],
        max_depth = config["VCF_stats_plots"]["thresholds"]["max_depth"],
        missingness = config["VCF_stats_plots"]["thresholds"]["missingness"]
    log:
        "{dir}/NGS_process/logs/VCF_stats/{prefix}.{vcf_type}.plots.log" # Log files
    conda:
        "../envs/vcftools.yaml" # Conda enviroment
    shell:
        r"""
        mkdir -p $(dirname {output.pdf})
        Rscript {params.script} \
            --stats_dir {input.stats_dir} \
            --summary_csv {input.summary} \
            --prefix {wildcards.prefix} \
            --output {output.pdf} \
            --maf {params.maf} \
            --qual {params.qual} \
            --min_depth {params.min_depth} \
            --max_depth {params.max_depth} \
            --missingness {params.missingness} \
            > {log} 2>&1
        """