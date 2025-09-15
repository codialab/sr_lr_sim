# common imports
from os.path import basename
import os
import pandas as pd
import numpy as np
import logging

# set up logging
logging.basicConfig(filename='snakemake.log', encoding='utf-8', level=logging.INFO, format='%(levelname)s\t%(asctime)s\t%(message)s')

# required variables
SAMPLES       = config.get('samples')
ANNOT         = config.get('annotation')
CHROM_SIZES   = config.get('chromosome_sizes')
REFERENCE     = config.get('reference_genome')
SAMTOOLS_DIR  = config.get('samtools_dir')
BEDTOOLS_DIR  = config.get('bedtools_dir')
SEQTK_DIR     = config.get('seqtk_dir')
FGBIO_JARFILE = config.get('fgbio_jarfile')
MODEL         = config.get('pbsim_model')

METHOD        = config.get('pbsim_method', 'qshmm')

# directory variables 
## higher order directories
BASEDIR       = workflow.basedir
SHORT_READS   = config.get('short_reads', BASEDIR + '/short_reads')
LONG_READS    = config.get('long_reads', BASEDIR + '/long_reads')
DATA_DIR      = config.get('data', BASEDIR + "/data")
RESOURCE_DIR  = config.get('resource_dir', BASEDIR + '/resources')
SCRIPT_DIR    = config.get('scripts', BASEDIR + '/scripts')
REAL_DATA     = config.get('real_data', BASEDIR + '/real_data')

REFERENCE_DIR  = os.path.dirname(REFERENCE)
REFERENCE_NAME = os.path.splitext(os.path.basename(REFERENCE))[0]

