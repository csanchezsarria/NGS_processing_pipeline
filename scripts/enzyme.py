from Bio import SeqIO
from Bio.Restriction import RestrictionBatch, Analysis, AllEnzymes
from collections import Counter
import gzip

def count_restriction_sites(fastq_file, enzymes):
    batch = RestrictionBatch(enzymes)
    enzyme_counts = Counter()

    with gzip.open(fastq_file, "rt") as handle:
        for record in SeqIO.parse(handle, "fastq"):
            seq = record.seq
            analysis = Analysis(batch, seq)
            for enzyme in batch:
                sites = analysis.full()[enzyme]
                if sites:
                    enzyme_counts[enzyme] += len(sites)

    return enzyme_counts

# Define the enzymes you want to check
enzymes = [AllEnzymes.get("ApeKI"),
           AllEnzymes.get("EcoRI"),
           AllEnzymes.get("BamHI"),
           AllEnzymes.get("HindIII"),
           AllEnzymes.get("PstI"),
           AllEnzymes.get("HaeIII"),
           AllEnzymes.get("MspI"),
           AllEnzymes.get("NotI"),
           AllEnzymes.get("TaqI"),
           AllEnzymes.get("SmaI"),
           AllEnzymes.get("XhoI")]

# Path to your specific FASTQ file
fastq_file = "/datas2/Cassava_NGS_2024/Cassava_ACWP_GBS_Malawi/UMGC-Boh-001-CHITALA-CW21-0002_S1_L002_R2_001.fastq.gz"

# Run the function and print results
enzyme_counts = count_restriction_sites(fastq_file, enzymes)
for enzyme, count in enzyme_counts.items():
    print(f"Enzyme: {enzyme}, Count: {count}")

