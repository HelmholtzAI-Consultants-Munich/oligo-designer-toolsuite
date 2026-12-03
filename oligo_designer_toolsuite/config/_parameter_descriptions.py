############################################
# Parameter Descriptions
############################################


# general
N_JOBS = ""
DIR_OUTPUT = ""
WRITE_INTERMEDIATE_STEPS = ""
PROTOCOL = ""
SOURCE_DEFAULT_PARAMETERS = ""
NAME_DEFAULT_PARAMETERS = ""


# target oligo generation
OLIGO_GENERATION = ""
TARGETS = ""
TARGET_GENOME = ""
REFERENCE_GENOME = ""

OLIGO_LENGTH_MIN = ""
OLIGO_LENGTH_MAX = ""

L_OLIGO_SEQUENCE_LENGTH = ""
GAP_SEQUENCE_LENGTH = ""
R_OLIGO_SEQUENCE_LENGTH = ""

OLIGO_SPLIT_REGION = ""

LINKER_SEQUENCE = ""

ARM_LENGTH_MIN = ""
MIN_THYMINS = ""
U_DISTANCE = ""

# readout probes & primers oligo generation
SOURCE = ""

OLIGO_LENGTH = ""
BASE_PROBABILITIES = ""
INITIAL_NUM_SEQUENCES = ""

CODEBOOK = ""
CODEBOOK_FILE = ""
N_BITS = ""
N_BARCODE_ROUNDS = ""
N_PSEUDOCOLORS = ""
MIN_HAMMING_DIST = ""
HAMMING_WEIGHT = ""

READOUT_PROBE_TABLE = ""
READOUT_PROBE_TABLE_FILE = ""
INITIATOR_TABLE = ""
INITIATOR_TABLE_FILE = ""
CHANNELS_IDS = ""

FORWARD_PRIMER = ""
REVERSE_PRIMER = ""
SEQUENCE = ""


# oligo properties
ISOFORM_CONSENSUS = ""
TARGETED_EXONS = ""

MAX_LEN_SELFCOMPLEMENT = ""
MAX_LEN_COMPLEMENT = ""
HOMOPOLYMERIC_BASE_N = ""
PROHIBITED_SEQUENCES = ""
KMER_ABUNDANCE_THRESHOLD = ""

GC_CONTENT_MIN = ""
GC_CONTENT_MAX = ""
GC_CONTENT_OPT = ""

NUMBER_GC_GCCLAMP = ""
NUMBER_THREE_PRIME_BASE_GCCLAMP = ""

TM_MIN = ""
TM_MAX = ""
TM_OPT = ""
TM_DIF_MAX = ""
TM_PARAMETERS = ""
TM_NN_PARAMETERS = ""
TM_CHEM_CORRECTION_PARAMETERS = ""
TM_SALT_CORRECTION_PARAMETERS = ""

TEMPERATURE = ""
THRESHOLD_DELTA_G = ""

PADLOCK_ARMS_PROPERTIES = ""

# general filter parameters
ENABLED = ""
ACTION = ""
WEIGHT = ""

# property filters
PROPERTY_FILTERS = ""
HARD_MASKED_SEQUENCES_FILTER = ""
SOFT_MASKED_SEQUENCES_FILTER = ""
ISOFORM_CONSENSUS_FILTER = ""
TARGETED_EXONS_FILTER = ""
SELF_COMPLEMENTARITY_FILTER = ""
COMPLEMENT_REVERSE_PRIMER_FILTER = ""
HOMOPOLYMERIC_RUNS_FILTER = ""
PROHIBITED_SEQUENCES_FILTER = ""
GC_CONTENT_FILTER = ""
GC_CLAMP_FILTER = ""
TM_FILTER = ""
SECONDARY_STRUCTURE_FILTER = ""

# specificity filters
SPECIFICITY_FILTERS = ""

READ_LENGTH_BIAS_FILTER = ""
READ_LENGTH_BIAS = ""

SPECIFICITY_BLASTN_FILTER = ""
JUNCTION_REGION_SIZE = ""

CROSS_HYBRIDIZATION_BLASTN_FILTER = ""

HYBRIDIZATION_PROBES_BLASTN_FILTER = ""

VARIANT_FILTER = ""
REFERENCE_VARIANTS = ""

# efficiency filters
UNIFORM_DISTANCE_SCORE = ""
ISOFORM_CONSENSUS_SCORE = ""
TARGETED_EXONS_SCORE = ""
UTR_SCORE = ""
GC_CONTENT_SCORE = ""
TM_SCORE = ""


# set selection
PROBE_SET_SELECTION = ""
INDEPENDENT_SET_SELECTION = ""
N_SETS = ""
SET_SIZE_MIN = ""
SET_SIZE_OPT = ""
DISTANCE_BETWEEN_PROBES = ""
N_ATTEMPTS_GRAPH = ""
N_ATTEMPTS_CLIQUE_ENUM = ""
DIVERSIFICATION_FRACTION = ""
JACCARD_OPT = ""
JACCARD_STEP = ""

HOMOGENEOUS_PROPERTIES_SET_SELECTION = ""
SET_SIZE = ""
N_COMBINATIONS = ""
HOMOGENEOUS_PROPERTIES_WEIGHTS = ""


# BlastN specific parameters
BLASTN_SEARCH_PARAMETERS = ""
BLASTN_HIT_PARAMETERS = ""
BLASTN_COVERAGE = ""
BLASTN_MIN_ALIGNMENT_LENGTH = ""
BLASTN_QUERY_LOC = "Location on the query sequence in 1-based offsets (Format: start-stop)."
BLASTN_STRAND = "Query strand(s) to search against database/subject. Choice of both, minus, or plus."
BLASTN_TASK = "BLAST nucleotide search task."
BLASTN_EVALUE = (
    "Expectation value (E-value) threshold for retaining hits. BLAST default: 10; 1000 for blastn-short."
)
BLASTN_WORD_SIZE = "Seed size for the initial match. For dc-megablast, this counts matching nucleotides in a spaced seed; matches need not be consecutive. For other standard blastn tasks, this is the length of the initial exact match."
BLASTN_GAPOPEN = "Gap-opening cost. Supported values depend on the nucleotide reward and mismatch penalty."
BLASTN_GAPEXTEND = (
    "Gap-extension cost. Supported values depend on the nucleotide reward and mismatch penalty."
)
BLASTN_PENALTY = "Penalty for a nucleotide mismatch."
BLASTN_REWARD = "Reward for a nucleotide match."
BLASTN_NUM_DESCRIPTIONS = "Number of database sequences to show one-line descriptions for."
BLASTN_NUM_ALIGNMENTS = "Number of database sequences to show alignments for."
BLASTN_SORTHITS = "Hit sorting criterion: 0 = E-value, 1 = bit score, 2 = total score, 3 = percent identity, 4 = query coverage. Applies only to output formats 0-4."
BLASTN_SORTHSPS = "HSP sorting criterion: 0 = E-value, 1 = score, 2 = query start, 3 = percent identity, 4 = subject start. Applies only to output format 0."
BLASTN_DUST = "Filter query sequence with dust."
BLASTN_SOFT_MASKING = "Apply filtering locations as soft masks (i.e., only for finding initial matches)."
BLASTN_LCASE_MASKING = "Use lower case filtering in query and subject sequence(s)."
BLASTN_DB_SOFT_MASK = "Filtering algorithm ID to apply to the BLAST database as soft mask (i.e., only for finding initial matches)."
BLASTN_DB_HARD_MASK = "Filtering algorithm ID to apply to the BLAST database as hard mask (i.e., sequence is masked for all phases of search)."
BLASTN_PERC_IDENTITY = "Percent identity cutoff."
BLASTN_QCOV_HSP_PERC = "Minimum percentage of the query covered by each high-scoring segment pair (HSP)."
BLASTN_MAX_HSPS = "Maximum number of HSPs retained per query-subject pair, ranked by E-value. If omitted, all HSPs satisfying the E-value threshold are retained."
BLASTN_CULLING_LIMIT = "Discard a hit if its query range is contained within the ranges of at least this many higher-scoring hits. Cannot be combined with best_hit_overhang or best_hit_score_edge."
BLASTN_BEST_HIT_OVERHANG = (
    "Best Hit algorithm overhang value (recommended: 0.1). Cannot be combined with culling_limit."
)
BLASTN_BEST_HIT_SCORE_EDGE = (
    "Best Hit algorithm score edge value (recommended: 0.1). Cannot be combined with culling_limit."
)
BLASTN_SUBJECT_BESTHIT = "Retain the best HSP for each nonoverlapping query region within a subject sequence."
BLASTN_MAX_TARGET_SEQS = "Maximum number of matching subject sequences retained. Intended for output formats without separate description and alignment sections, such as tabular output. Cannot be combined with num_descriptions or num_alignments. Database order resolves ties."
BLASTN_TEMPLATE_TYPE = "Spaced-seed template type for dc-megablast: coding, optimal, or coding_and_optimal."
BLASTN_TEMPLATE_LENGTH = "Spaced-seed template length for dc-megablast: 16, 18, or 21 nucleotides."
BLASTN_DB_SIZE = "Effective size of the database."
BLASTN_SEARCHSP = "Effective length of the search space."
BLASTN_XDROP_UNGAP = "X-dropoff value (in bits) for ungapped extensions."
BLASTN_XDROP_GAP = "X-dropoff value (in bits) for preliminary gapped extensions."
BLASTN_XDROP_GAP_FINAL = "X-dropoff value (in bits) for final gapped alignment."
BLASTN_NO_GREEDY = "Use non-greedy dynamic programming for extension in megablast."
BLASTN_MIN_RAW_GAPPED_SCORE = "Minimum raw gapped score to keep an alignment in the preliminary gapped and trace-back stages. Normally set based upon expect value."
BLASTN_UNGAPPED = "Perform ungapped alignment only."
BLASTN_WINDOW_SIZE = "Window size for finding multiple seed hits. Set to 0 to use the one-hit algorithm."
BLASTN_OFF_DIAGONAL_RANGE = "Number of off-diagonals to search for the 2nd hit, use 0 to turn off."

# Melting Temperature Parameters
TM_NN_CHECK = ""
TM_NN_STRICT = ""
TM_NN_C_SEQ = ""
TM_NN_SHIFT = ""
TM_NN_SELFCOMP = ""
TM_NN_NN_TABLE = ""
TM_NN_TMM_TABLE = ""
TM_NN_IMM_TABLE = ""
TM_NN_DE_TABLE = ""
TM_NN_DNAC1 = ""
TM_NN_DNAC2 = ""
TM_NN_SALTCORR = ""
TM_NN_NA = ""
TM_NN_K = ""
TM_NN_TRIS = ""
TM_NN_MG = ""
TM_NN_DNTPS = ""
TM_CHEM_CORRECTION_DMSO = ""
TM_CHEM_CORRECTION_DMSOFACTOR = ""
TM_CHEM_CORRECTION_FMD = ""
TM_CHEM_CORRECTION_FMDFACTOR = ""
TM_CHEM_CORRECTION_FMDMETHOD = ""
TM_CHEM_CORRECTION_GC = ""
TM_CHEM_CORRECTION_ENABLED = ""
TM_SALT_CORRECTION_NA = ""
TM_SALT_CORRECTION_K = ""
TM_SALT_CORRECTION_TRIS = ""
TM_SALT_CORRECTION_MG = ""
TM_SALT_CORRECTION_DNTPS = ""
TM_SALT_CORRECTION_METHOD = ""
TM_SALT_CORRECTION_ENABLED = ""
