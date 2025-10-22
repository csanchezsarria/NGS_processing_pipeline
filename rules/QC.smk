# Rule to generate a fastQC report for fastq files after resync
rule fastQC:
    input:
        "{dir}/NGS_process/resync/{sample}_{group}.trim.sync.fastq" # All input fastq files
    output:
        html = "{dir}/NGS_process/fast_qc/{sample}_{group}.trim.sync_fastqc.html",
        zip  = "{dir}/NGS_process/fast_qc/{sample}_{group}.trim.sync_fastqc.zip"
    log:
        "{dir}/NGS_process/logs/fastqc/{sample}_{group}.log" # Log file
    threads:
        config["fastQC"]["threads"] # Number of threads
    resources:
        mem_mb = config["fastQC"]["mem"] # Memory allocation
    wrapper:
        "v7.5.0/bio/fastqc"

# Rule to make a multiQC
rule multiQC:
    input:
        expand(
            "{dir}/NGS_process/fast_qc/{sample}_{group}.trim.sync_fastqc.zip", 
            dir = DIR, sample = SAMPLES, group = ["R1", "R2"]
        ) # All fastQC outputs
    output:
        html = "{dir}/NGS_process/multiqc/multiqc_report.html",
        data = directory("{dir}/NGS_process/multiqc/multiqc_data")
    params:
        extra = "--quiet"
    log:
        "{dir}/NGS_process/logs/multiqc/multiqc.log" # Log file
    wrapper:
        "v7.5.0/bio/multiqc"

#rule multiQC:
#    input:
#        "{dir}/NGS_process/fast_qc/"
#    output:
#        directory("{dir}/NGS_process/multiqc/")
#    log:
#        "{dir}/NGS_process/logs/multiqc/multiqc.log" # Log file
#    conda:
#        "../envs/multiqc.yaml" # Conda enviroment
#    shell:
#        r"""
#        multiqc {input} -o {output} --force > {log} 2>&1
#        """