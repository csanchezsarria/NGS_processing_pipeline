# Config file
configfile: "config/config.yaml"

# Include modular rules for different stages of the workflow
include: "rules/common.smk"
include: "rules/reference_genome.smk"
#include: "rules/demultiplexing.smk"
include: "rules/trimming.smk"
include: "rules/QC.smk"
include: "rules/alignment.smk"
include: "rules/variant_calling.smk"
include: "rules/variant_filtering.smk"
include: "rules/stats.smk"

# Rule all
rule all:
    input:
        # VCF stats plots
        expand(
            "{dir}/NGS_process/VCF_stats/{prefix}.{vcf_type}.plots.pdf",
            dir = DIR, prefix = PREFIX, vcf_type = ["raw", "biallelic", "hardfiltered", "maffiltered"]
        ),

        # BAM report final outputs
        expand(
            "{dir}/NGS_process/bam_report/{prefix}.bam_depth.{ext}",
            dir = DIR, prefix = PREFIX, ext = ["csv", "pdf"]
#        ),
#
#        # MultiQC final outputs
#        expand(
#            "{dir}/NGS_process/multiqc/multiqc_report.html",
#            dir = DIR
#        ),
#
#        expand(
#            "{dir}/NGS_process/multiqc/multiqc_data",
#            dir = DIR
        )