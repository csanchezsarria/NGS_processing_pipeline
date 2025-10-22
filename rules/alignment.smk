# Rule for alingning reads using BWA
rule align_reads:
    input:
        reads = get_trimmed_reads, # Function sourced from commom.smk: Get the paths to trimmed reads
        idx = rules.genome_ref_index.output # BWA index
    output:
        "{dir}/NGS_process/alignment/{sample}.sorted.bam" # Sorted BAM
    log:
        "{dir}/NGS_process/logs/alignment/{sample}.alignment.log" # Log file
    params:
        index = lambda w, input: os.path.splitext(input.idx[0])[0], # BWA index base
        sorting = config['bwa']['sorting'], # Sorting method
        sort_order = config['bwa']['sort_order'], # Sort order
        extra = get_read_group # Function sourced from commom.smk: Get the read group string for alignment
    resources:
        tmpdir = get_tmp # Function sourced from commom.smk: Get the temporary directory
    threads: 
        config['bwa']['threads'] # Number of threads
    wrapper:
        "v7.5.0/bio/bwa/mem" # Wrapper

# Rule for indexing BAM files using samtools
rule bam_index:
    input:
        rules.align_reads.output # BAM file
    output:
        "{dir}/NGS_process/alignment/{sample}.sorted.bam.bai" # BAM index
    log:
        "{dir}/NGS_process/logs/alignment/{sample}.alignment_index.log" # Log file
    params:
        extra = "" # Optional additional parameters as string
    threads: 
        config['samtools']['threads'] # Number of threads
    wrapper:
        "v7.5.0/bio/samtools/index" # Wrapper