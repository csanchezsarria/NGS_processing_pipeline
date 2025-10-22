rule trimming:
    input:
        r1 = lambda w: get_sample_fastq(w)['r1'],
        r2 = lambda w: get_sample_fastq(w)['r2']
    output:
        R1 = "{dir}/NGS_process/trimming/{sample}_R1.trim.fastq", # fastq_r1 file after trimming
        R2 = "{dir}/NGS_process/trimming/{sample}_R2.trim.fastq" # fastq_r2 file after trimming
    params:
        path = config["gbs"]["path"],
        enzyme1 = config["gbs"]["gbstrim"]["enzyme1"],
        enzyme2 = config["gbs"]["gbstrim"]["enzyme2"],
        threads = config["gbs"]["gbstrim"]["threads"],
        minlength = config["gbs"]["gbstrim"]["minlength"]
    log:
        log1 = "{dir}/NGS_process/logs/trimming/{sample}_R1.trim.log", # Log file
        log2 = "{dir}/NGS_process/logs/trimming/{sample}_R2.trim.log" # Log file
    conda:
        "../envs/cutadapt.yaml" # Conda enviroment
    shell:
        """
        {params.path}/gbstrim.pl --enzyme1 {params.enzyme1} --enzyme2 {params.enzyme2} \
            --fastqfile {input.r1} --read R1 --outputfile {output.R1} \
            --verbose --threads {params.threads} --minlength {params.minlength} \
            --r1adapter GCTGTCTCTTATACACATCTCCGAG > {log.log1} 2>&1

        {params.path}/gbstrim.pl --enzyme1 {params.enzyme1} --enzyme2 {params.enzyme2} \
            --fastqfile {input.r2} --read R2 --outputfile {output.R2} \
            --verbose --threads {params.threads} --minlength {params.minlength} \
            --headcrop 6 --r2adapter GCTGTCTCTTATACACATCTCCGAG > {log.log2} 2>&1
        """

rule resync:
    input:
        r1_trim = rules.trimming.output.R1, # fastq_r1 file after trimming
        r2_trim = rules.trimming.output.R2 # fastq_r2 file after trimming
    output:
        R1 = "{dir}/NGS_process/resync/{sample}_R1.trim.sync.fastq",
        R2 = "{dir}/NGS_process/resync/{sample}_R2.trim.sync.fastq"
    params:
        path = config["resync"]["path"] # Path to the tool
    conda:
        "../envs/cutadapt.yaml" # Conda enviroment
    log:
        "{dir}/NGS_process/logs/resync/{sample}.resync.log" # Log file
    threads:
        config["resync"]["threads"] # Number of threads
    resources:
        mem_mb = config["resync"]["mem"] # Memory allocation
    shell:
        """
        {params.path}/resync.pl {input.r1_trim} {input.r2_trim} {output.R1} {output.R2} \
        > {log} 2>&1
        """
