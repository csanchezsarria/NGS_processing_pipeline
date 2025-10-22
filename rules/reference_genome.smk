# Sourced from config
REF = config["Global"]["ref"]
REFERENCE = config["reference"]

# Rule for copy the reference genome to the workflow directory
rule genome_reference:
    input:
        fasta = REFERENCE[REF]["path"]
    output:
        fasta = f"resources/{REF}.fasta"
    shell:
        """
        cp {input.fasta} {output}
        """

# Rule to create the reference genome index (.fai)
rule genome_ref_fai:
    input:
        rules.genome_reference.output
    output:
        fai = f"resources/{REF}.fasta.fai"
    log:
        f"resources/logs/{REF}.fasta.fai.log"
    cache:
        config['samtools']['cache']
    wrapper:
        "v7.5.0/bio/samtools/faidx"

# Rule to create associated files to the reference genome (BWA index)
rule genome_ref_index:
    input:
        rules.genome_reference.output
    output:
        idx = multiext(f"resources/{REF}.fasta", ".amb", ".ann", ".bwt", ".pac", ".sa")
    log:
        f"resources/logs/{REF}.bwa_index.log"
    params:
        algorithm = config['bwa']['algorithm']
    wrapper:
        "v7.5.0/bio/bwa/index"

# Rule to create the genome reference dictionary
rule genome_ref_dict:
    input:
        rules.genome_reference.output
    output:
        dict = f"resources/{REF}.dict"
    log:
        f"resources/logs/{REF}.dict.log"
    params:
        extra = ""
    resources:
        mem_mb = config['picard']['mem']
    wrapper:
        "v7.5.0/bio/picard/createsequencedictionary"

# Rule to create the intervals (lista de cromosomas)
rule get_intervals:
    input:
        rules.genome_ref_index.output # Reference genome index
    output:
        intervals = f"resources/{REF}_intervals.txt" # Txt with the intervals
    params:
        l = config['GATK']['interval_length'] # Length of intervals
    run:
        with open(output.intervals, "w") as out:
            with open(input.fai, "r") as f:
                for line in f:
                    line = line.strip().split('\t')
                    chrom = line[0]
                    print(chrom, file = out)