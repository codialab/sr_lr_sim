#!/usr/bin/env python3
import pysam
import sys

bam_in = sys.argv[1]       # input BAM
bam_out = sys.argv[2]      # output BAM
fai_file = sys.argv[3]     # reference .fai

# load contig lengths
contig_len = {}
with open(fai_file) as f:
    for line in f:
        fields = line.strip().split()
        contig_len[fields[0]] = int(fields[1])

# open BAM files
inbam = pysam.AlignmentFile(bam_in, "rb")
outbam = pysam.AlignmentFile(bam_out, "wb", template=inbam)

for read in inbam:
    if read.is_unmapped:
        continue
    ref = inbam.get_reference_name(read.reference_id)
    if ref not in contig_len:
        continue
    # compute reference end position
    end = read.reference_start + read.query_alignment_length
    if end <= contig_len[ref]:
        outbam.write(read)

inbam.close()
outbam.close()
