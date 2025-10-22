# ---------------------------------------------
# Common utilities and globals
# ---------------------------------------------
import os, re, glob
import pandas as pd
from snakemake.utils import min_version

min_version("8.0.0") # Minimum required version within your Snakefile
configfile: "config/config.yaml" # Load config file

# Define global variables from config
DIR = config["Global"]["dir"]
REF = config["Global"]["ref"]
PREFIX = config["Global"]["prefix"]
REFERENCE = config["reference"]

# Load samples from TSV
samples_df = pd.read_csv("config/samples.tsv", sep = "\t")
SAMPLES = samples_df["samples"].tolist()

# Sanity check: verify FASTQ files exist for all TSV samples
for s in SAMPLES:
    r1 = os.path.join(DIR, "fastq", f"{s}_R1_001.fastq.gz")
    r2 = os.path.join(DIR, "fastq", f"{s}_R2_001.fastq.gz")
    if not (os.path.exists(r1) and os.path.exists(r2)):
        print(f"Warning: FASTQs not found for sample {s}")

# Read intervals
intervals = pd.read_csv(f"resources/{REF}_intervals.txt", header = None)

# Wildcard constraints
wildcard_constraints:
    sample = "|".join(SAMPLES),
    chrom  = "|".join(intervals[0].tolist()),
    interval_i = r"\d+",
    interval_e = r"\d+"



# ---------------------------------------------
# Helpers in use
# ---------------------------------------------
# Get and return the temporary directory path under Global.dir/tmpdir
def get_tmp(wildcards):

    base_dir = config["Global"]["dir"]
    tmpdir = os.path.join(base_dir, "tmpdir")

    if not os.path.exists(tmpdir):
        os.makedirs(tmpdir, exist_ok = True)
    return tmpdir + "/"

# Create and return the intervals for genomic regions
def create_intervals(start, end, interval_size):

    ivals = []
    current = start
    
    while current < end:
        nxt = min(current + interval_size, end)
        ivals.append((current, nxt - 1))
        current = nxt
    if current != end:
        ivals.append((current, end))
    return ivals

# Get and return the paths to sample fastq files after demultiplexing, both paired- and single-end
def get_sample_fastq(wildcards):

    fastq_dir = os.path.join(DIR, "fastq")
    r1 = os.path.join(fastq_dir, f"{wildcards.sample}_R1_001.fastq.gz")
    r2 = os.path.join(fastq_dir, f"{wildcards.sample}_R2_001.fastq.gz")

    return {"r1": r1, "r2": r2}

# Get and return the paths to trimmed reads for the alignment
def get_trimmed_reads(wildcards):
    
    return expand(
        "{dir}/NGS_process/resync/{sample}_{group}.trim.sync.fastq",
        dir = DIR, sample = wildcards.sample, group = ["R1", "R2"]
    )

# Get and return the read group string for the alignment
def get_read_group(wildcards):

    return r"-R '@RG\tID:{s}\tSM:{s}\tPL:ILLUMINA'".format(s = wildcards.sample)

# Get and return the paths to GVCFs for a sample, split by intervals for CombineGVCFs step
def get_sample_gvcfs(wildcards):

    ivals = pd.read_csv(f"resources/{REF}_intervals.txt", header = None)

    return [
        "{dir}/NGS_process/HaplotypeCaller/{ival}/{sample}_{ival}.g.vcf.gz".format(
            dir = DIR, sample = wildcards.sample, ival = row[0]
        )
        for _, row in ivals.iterrows()
    ]

# Get and return the paths to GVCFs for the GenomicsDBImport step
def get_gvcfs_DB(_wildcards):
    
    return [
        f"{DIR}/NGS_process/CombineGVCFs/{s}.g.vcf.gz"
        for s in SAMPLES
    ]

# Get and return the paths to raw VCFs for each interval based on the reference genome
def get_raw_vcfs(wildcards):

    ref = config["Global"]["ref"]
    fai = "resources/{ref}.fasta.fai".format(ref = ref)

    with open(fai, "r") as fh:
        lines = fh.readlines()
    out = []

    for line in lines:
        chrom, length = line.strip().split("\t")[:2]
        length = int(length)
        ivals = create_intervals(1, length, int(config["GATK"]["interval_length"]))
        out.extend([
            "{dir}/NGS_process/GenotypeGVCFs/{chrom}/{i}-{e}.vcf.gz".format(
                dir = wildcards.dir, chrom = chrom, i = i0, e = i1
            )
            for (i0, i1) in ivals
        ])

    return out

# Get and return the list to depth csvs
def get_depth_csvs(wildcards):

    return expand(
        "{dir}/NGS_process/bam_report/{sample}.bam_depth.csv",
        dir = wildcards.dir, sample = SAMPLES
    )



# ---------------------------------------------
# Param builders
# ---------------------------------------------
# Get and returns the command-line parameters for HaplotypeCaller
def get_HaplotypeCaller_params():
    
    annot = " ".join(f"-G {p}" for p in config["GATK"]["HaplotypeCaller"]["G"])
    kmers = " ".join(f"-kmer-size {k}" for k in config["GATK"]["HaplotypeCaller"]["kmer-size"])
    extra = " ".join(config["GATK"]["HaplotypeCaller"]["extra"])
    minbq = f"--min-base-quality-score {config['GATK']['HaplotypeCaller']['min_base-qual']}"

    return " ".join([minbq, annot, kmers, extra]).strip()

# Get and returns the command-line parameters for GATK CombineGVCFs
def get_CombineGVCFs_params():

    return " ".join(f"-G {p}" for p in config["GATK"]["CombineGVCFs"]["G"])

# Get and returns the command-line parameters for GenomicsDBImport
def get_GenomicsDBImport_params():

    params = []
    exclude = {"threads", "mem"}
    
    for k, v in config['GATK']['GenomicsDBImport'].items():
        if k in exclude:
            continue  # skip threads and mem
        if isinstance(v, list):
            # If it's a list, each element is assumed to be a flag or option
            params.extend([str(opt) for opt in v])
        else:
            # Boolean handling: allow TRUE/FALSE -> flag/no-flag
            if str(v).lower() in {"true", "false"}:
                if str(v).lower() == "true":
                    params.append(f"--{k}")
            else:
                params.append(f"--{k} {v}")

    return " ".join(params).strip()

# Get and returns the command-line parameters for GenotypeGVCFs
def get_GenotypeGVCFs_params():

    params = []
    exclude = {"threads", "mem"}

    for k, v in config["GATK"]["GenotypeGVCFs"].items():
        if k in exclude:
            continue
        if isinstance(v, list):
            # If it's a list, assume each entry is a full flag/option
            params.extend([str(opt) for opt in v])
        else:
            # Handle booleans TRUE/FALSE -> flag/no-flag
            if str(v).lower() in {"true", "false"}:
                if str(v).lower() == "true":
                    params.append(f"--{k}")
            else:
                params.append(f"--{k} {v}")

    return " ".join(params).strip()

# Get and returns the command-line parameters for SelectVariants
def get_SelectVariants_params():
    
    params = []
    exclude = {"threads", "mem"}

    for k, v in config["GATK"]["SelectVariants"].items():
        if k in exclude:
            continue
        if isinstance(v, list):
            params.extend([str(opt) for opt in v])
        else:
            if str(v).lower() in {"true", "false"}:
                if str(v).lower() == "true":
                    params.append(f"--{k}")
            else:
                params.append(f"--{k} {v}")

    return " ".join(params).strip()

















# ---------------------------------------------------------------------------------------------
# Helper functions regarding demultiplexing rules
# Get and return the paths to fastq files, for both paired- and single-end
def get_demultiplex_fastqs(wildcards):
    
    fastqs = sequencing_units.loc[wildcards.plate, ['fq1','fq2']]
    if not pd.isna(fastqs.fq2):
        return {"r1": fastqs.fq1, "r2": fastqs.fq2}
    else:
        return {"r1": fastqs.fq1}

# Get and return the folder name of raw reads based on the fastq file path
def get_rawread_folder_name(wildcards):

    fastqs = sequencing_units.loc[wildcards.plate, ['fq1','fq2']]
    raw_read_folder = fastqs.fq1.split('/')[-2]
    return raw_read_folder

# Construct and return the command-line parameters for demultiplexing
def get_demultiplex_params(wildcards):

    fastqs = sequencing_units.loc[wildcards.plate, ['fq1','fq2']]
    if not pd.isna(fastqs.fq2):
        return "-1 {R1} -2 {R2}".format(R1 = fastqs.fq1, R2 = fastqs.fq2)
    else:
        return "-f {R1}".format(R1 = fastqs.fq1)
