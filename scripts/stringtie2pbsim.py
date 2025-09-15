"""
Convert StringTie GTF (without annotation) + transcript FASTA
into a PBSim3 transcript table.
"""

import sys
from collections import defaultdict
from Bio import SeqIO

if len(sys.argv) != 4:
    print(f"Usage: {sys.argv[0]} <sample.gtf> <transcripts.fa> <output.tsv>")
    sys.exit(1)

gtf_file = sys.argv[1]
fasta_file = sys.argv[2]
out_file = sys.argv[3]

# Parse TPM values from GTF
tpm_values = {}
with open(gtf_file) as gtf:
    for line in gtf:
        if line.startswith("#"):
            continue
        fields = line.strip().split("\t")
        if len(fields) < 9 or fields[2] != "transcript":
            continue
        attrs = fields[8]
        tid = None
        tpm = 0.0
        for kv in attrs.strip().split(";"):
            kv = kv.strip()
            if kv.startswith("transcript_id"):
                tid = kv.split('"')[1]
            elif kv.startswith("TPM"):
                tpm = float(kv.split('"')[1])
        if tid:
            tpm_values[tid] = tpm

# Load transcript sequences
sequences = {rec.id: str(rec.seq) for rec in SeqIO.parse(fasta_file, "fasta")}

# Scale TPMs to integer counts (optional: total reads = 1e6)
total_reads = 1_000_000
sum_tpm = sum(tpm_values.values())
counts = {}
for tid, tpm in tpm_values.items():
    if sum_tpm > 0:
        counts[tid] = int(round(tpm / sum_tpm * total_reads))
    else:
        counts[tid] = 0

# Write PBSim3 table
with open(out_file, "w") as out:
    for tid, seq in sequences.items():
        sense = counts.get(tid, 0)
        antisense = 0
        out.write(f"{tid}\t{sense}\t{antisense}\t{seq}\n")

print(f"PBSim3 transcript table written to {out_file}")
