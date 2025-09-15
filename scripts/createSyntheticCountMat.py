# scripts/createSyntheticCountMat.py

import sys, os
import scReadSim.Utility as Utility
import scReadSim.GenerateSyntheticCount as GenerateSyntheticCount
import scReadSim.scRNA_GenerateBAM as scRNA_GenerateBAM
import pkg_resources
import pandas as pd
from scReadSim import GenerateSyntheticCount
from pathlib import Path

# Paths provided by Snakemake
gene_count = Path(snakemake.input.gene_count)
intergene_count = Path(snakemake.input.intergene_count)
louvain_out = Path(snakemake.output.louvain)
synthetic_gene_out = Path(snakemake.output.synthetic_countmat_gene)
synthetic_intergene_out = Path(snakemake.output.synthetic_countmat_intergene)

# Filenames expected by scReadSim
UMI_gene_count_mat_filename = "gene.countmatrix"
UMI_intergene_count_mat_filename = "intergene.countmatrix"

# Generate synthetic gene-by-cell count matrix
GenerateSyntheticCount.scRNA_GenerateSyntheticCount(
    count_mat_filename=UMI_gene_count_mat_filename,
    directory=str(gene_count.parent),
    outdirectory=str(synthetic_gene_out.parent),
)

# Generate synthetic intergene-by-cell count matrix
GenerateSyntheticCount.scRNA_GenerateSyntheticCount(
    count_mat_filename=UMI_intergene_count_mat_filename,
    directory=str(intergene_count.parent),
    outdirectory=str(synthetic_intergene_out.parent),
    celllabel_file=str(louvain_out),
)
