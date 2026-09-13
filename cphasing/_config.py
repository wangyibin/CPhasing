import platform
import pandas as pd

PQ_ENGINE = "pyarrow"
PQ_VERSION = "2.6"

CSV_ENGINE = "pyarrow"

## Datatype for PAFTable or PoreCTable
CHROM_COORD_DTYPE = "uint32"
READ_COORD_DTYPE = "uint32"
READ_LENGTH_DTYPE = "uint32"
MAPPING_QUALITY_DTYPE = "uint32"
PERCENTAGE_DTYPE = "float32"

## Datatype of HyperGraph order
HYPERGRAPH_ORDER_DTYPE = "int8"
HYPERGRAPH_COL_DTYPE = "int32"


DEFAULT_HIC_ALIGNER = "_chromap"

DEFAULT_PATTERN = "GATC"

DEFAULT_ALIGNER = "minimap2"
MAPPER_K = 19
MAPPER_W = 19

MAPQ1 = 1
MAPQ2 = 1
## Default parameters for CLI 
ALLELES_TRIM_LENGTH = 25_000
ALLELES_K = 59
ALLELES_W = 59

## HyperGraph construction
EDGE_LENGTH = "5m"
MAX_ORDER =50

## HyperPartition
HCR_LOWER = 0.01
HCR_UPPER = 1.5
MIN_CONTACTS = 25
MIN_CIS_WEIGHT = 20
MIN_WEIGHT = 2.0

# Internal compatibility switch for Pore-C contig filtering.  When enabled,
# filtering uses the support of the equivalent pairwise projection while
# clustering continues to use the native, high-order clique expansion.  Set
# this to False to restore the previous native Pore-C filtering behaviour.
POREC_PAIRWISE_FILTER_PROJECTION = True

INIT_RESOLUTION_1 = 1.0
INIT_RESOLUTION_2 = 1.0
MAX_RESOLUTION = 10.0

ALLELIC_FACTOR = 0
CROSS_ALLELIC_FACTOR = 0
ALLELIC_POSITIVE_FACTOR = 3.0
CLUSTER_METHOD = "louvain" # "leiden"

MIN_SCAFFOLD_LENGTH = 2e6 
MIN_LENGTH = 10_000

## Plot
COLORMAP = "redp1_r_half"
