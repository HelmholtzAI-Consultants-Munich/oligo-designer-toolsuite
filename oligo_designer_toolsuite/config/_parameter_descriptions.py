############################################
# Parameter Descriptions
############################################


# general
N_JOBS = (
    "Number of tasks run at the same time on the computer. Use 1 for sequential processing. Larger "
    "values can shorten the run on computers with multiple CPU cores, but require more working memory "
    "(RAM); reduce this value if memory is limited."
)
DIR_OUTPUT = (
    "Folder in which the pipeline saves its results and any requested intermediate files. Provide a "
    "folder path, such as output/merfish_design. Use a separate folder for each design run to keep "
    "results distinguishable."
)
WRITE_INTERMEDIATE_STEPS = (
    "Whether to save candidate oligo sequences and associated information after intermediate design "
    "steps. Set to true to inspect which candidates remain after each step, or false to save less "
    "data and reduce file-writing time."
)
PROTOCOL = (
    "Name of the experimental method for which this configuration was prepared, such as MERFISH or "
    "Cycle-HCR. This records the intended protocol; use the corresponding design pipeline to run the "
    "experiment-specific workflow."
)
SOURCE_DEFAULT_PARAMETERS = (
    "Web address of the publication, protocol, or other resource on which the supplied default "
    "settings are based. This documents their origin; it does not download settings or change the "
    "design."
)
NAME_DEFAULT_PARAMETERS = (
    "Short name identifying the publication, protocol, or parameter set used for the defaults, for "
    "example the first author and publication year. This is descriptive information and does not "
    "change the design."
)


# target oligo generation
OLIGO_GENERATION = (
    "Settings for creating the initial candidate oligos before filtering and selection. Depending on "
    "the component, candidates are taken from the supplied target sequences or generated as random "
    "DNA sequences."
)
TARGETS = (
    "Path to a plain-text file containing the genes or other target regions to design probes for, "
    "with one identifier per line. Identifiers must match the region identifiers in the target FASTA "
    "files; gene symbols and database IDs are not automatically interchangeable."
)
TARGET_GENOME = (
    "List of FASTA files containing the sequences from which target-binding oligos will be designed, "
    "such as exons, transcripts, or exon-exon junctions. Prepare these files with the "
    "genomic_region_generator pipeline so their sequence headers contain the required region "
    "identifiers and annotations."
)
REFERENCE_GENOME = (
    "List of FASTA files containing sequences to search for unintended probe binding, such as an "
    "annotated transcriptome. Include the sequences relevant to your experiment: potential "
    "off-targets absent from these files cannot be detected. Prepare the required annotated headers "
    "with the genomic_region_generator pipeline."
)

OLIGO_LENGTH_MIN = (
    "Shortest candidate oligo to generate, in nucleotides (nt). Must not exceed oligo_length_max. Set "
    "both length limits to the same value to generate candidates of one fixed length."
)
OLIGO_LENGTH_MAX = (
    "Longest candidate oligo to generate, in nucleotides (nt). Must be at least oligo_length_min. Set "
    "both length limits to the same value to generate candidates of one fixed length."
)

L_OLIGO_SEQUENCE_LENGTH = (
    "Number of nucleotides (nt) in the left target-binding part of a split probe. Together with the "
    "gap and right-part lengths, this determines the span of the paired binding sites on the target."
)
GAP_SEQUENCE_LENGTH = (
    "Number of target nucleotides left between the binding sites of the left and right probe parts. "
    "These bases are not part of either target-binding arm. A value of 0 places the two binding sites "
    "directly next to each other."
)
R_OLIGO_SEQUENCE_LENGTH = (
    "Number of nucleotides (nt) in the right target-binding part of a split probe. This can differ "
    "from the left-part length if the protocol permits asymmetric probe pairs."
)

OLIGO_SPLIT_REGION = (
    "Minimum number of nucleotides required on each side of a junction that a candidate spans, such "
    "as an exon-exon junction. For example, 4 requires at least 4 target-matching bases on each side, "
    "rather than a candidate that barely crosses the junction."
)

LINKER_SEQUENCE = (
    "DNA sequence inserted between the probe components joined by this pipeline. It acts as a spacer, "
    "for example between a target-binding segment and a readout-binding segment, and becomes part of "
    "the final assembled oligo."
)

ARM_LENGTH_MIN = (
    "Shortest permitted length, in nucleotides (nt), of either target-binding arm of a padlock probe. "
    "Both arms must meet this limit when a ligation site is selected."
)
MIN_THYMINS = (
    "Minimum number of thymine (T) positions required in a detection oligo for replacement with "
    "uracil (U). Uracil-containing detection oligos can be removed enzymatically between imaging "
    "rounds; this setting controls how many replacement sites must be available."
)
U_DISTANCE = (
    "Preferred spacing, in nucleotides (nt), used when choosing thymine positions to replace with "
    "uracil in a detection oligo. The selection starts by looking at least this far beyond the "
    "previous replacement; available T positions and fallback selection can prevent exact spacing. "
    "This is not a guaranteed maximum distance between uracils."
)

# readout probes & primers oligo generation
SOURCE = (
    "How to obtain this component. Use 'load' to supply an existing file or sequence, or 'generate' "
    "to create it with the pipeline where generation is supported. Only settings for the selected "
    "mode are used; loading requires the corresponding file or sequence."
)

OLIGO_LENGTH = "Exact length, in nucleotides (nt), of each generated candidate oligo."
BASE_PROBABILITIES = (
    "Chance of choosing A, C, G, or T at each position when generating random DNA sequences. Give "
    "four values between 0 and 1 that sum to 1; for example, 0.25 for each base samples them equally. "
    "These are probabilities, not an exact base composition for every oligo; 0 excludes that base."
)
INITIAL_NUM_SEQUENCES = (
    "Number of random candidate sequences to generate before filtering. The final number will usually "
    "be smaller because unsuitable candidates are removed. Increasing this value can help when too "
    "few sequences survive, but increases memory use and run time."
)

CODEBOOK = (
    "Table assigning a distinct barcode to each gene or target region. Each barcode specifies which "
    "readout probes or initiators are assigned to that target. In a binary codebook, 1 indicates "
    "an assigned readout or initiator and 0 indicates its absence. The resulting signal pattern "
    "allows the target to be identified across imaging rounds and fluorescence channels."
)
CODEBOOK_FILE = (
    "Path to an existing codebook table in the format expected by this pipeline. Rows identify target "
    "regions and columns represent barcode bits, with entries 0 or 1. Target identifiers must match "
    "the design target inputs, and the bit columns must match the readout or initiator assignments; use the "
    "protocol-specific example table for column names and file format."
)
N_BITS = (
    "Number of positions in each binary barcode, corresponding to independently distinguishable "
    "readout signals. A bit can represent an imaging-round/channel combination, so the number of bits "
    "is not necessarily the number of imaging rounds. More bits can provide more distinct or "
    "better-separated barcodes."
)
N_BARCODE_ROUNDS = (
    "Number of barcode rounds in the seqFISH+ encoding scheme. Each target is assigned a pseudocolor "
    "in each barcode round, including the final checksum round used to check barcode consistency. A "
    "barcode round can contain multiple sequential imaging readouts."
)
N_PSEUDOCOLORS = (
    "Number of distinguishable pseudocolors available within each seqFISH+ barcode round. "
    "Pseudocolors are labels distinguished through sequential readouts within a fluorescence channel, "
    "rather than additional dye colors. More pseudocolors increase encoding capacity and the number "
    "of readout positions required."
)
MIN_HAMMING_DIST = (
    "Smallest allowed number of bit positions at which any two generated barcodes differ. For "
    "example, 0011 and 0101 differ at 2 positions. Larger distances make targets easier to "
    "distinguish when signals are missed or falsely detected, but leave fewer usable barcodes."
)
HAMMING_WEIGHT = (
    "Number of active bits (1 entries) in each generated barcode. For example, a weight of 2 assigns "
    "two expected readout signals per target. Must not exceed n_bits; a fixed weight gives every "
    "target the same number of active barcode positions."
)

READOUT_PROBE_TABLE = (
    "Settings for the table linking barcode bits to readout-probe identities, sequences, and "
    "fluorescence channels. These assignments connect the barcode design to the probes used during "
    "imaging; the required columns depend on the protocol."
)
READOUT_PROBE_TABLE_FILE = (
    "Path to an existing readout-probe table in the format required by this protocol. It must contain "
    "the probe identifiers and sequences, bit assignments, and channel information expected by the "
    "pipeline; split-readout protocols may require separate left and right entries. Use the "
    "protocol-specific example table as a template."
)
INITIATOR_TABLE = (
    "Settings for the table assigning HCR initiator sequences to readout signals. Initiators trigger "
    "hybridization chain reaction amplification and must be compatible with the HCR hairpins used in "
    "the experiment."
)
INITIATOR_TABLE_FILE = (
    "Path to an existing HCR initiator table in the format required by the pipeline. Its initiator "
    "identifiers, sequences, and barcode assignments must agree with the codebook and the HCR hairpin "
    "system used experimentally."
)
CHANNELS_IDS = (
    "Names of the fluorescence channels used for readout, for example ['Alexa488', 'Cy3b', "
    "'Alexa647']. These labels are used to assign probes to channels and must agree with any supplied "
    "readout tables. They identify channels; they do not simulate dye brightness or spectral overlap."
)

FORWARD_PRIMER = (
    "Settings for the forward PCR primer used to amplify the probe library. Supply an existing primer "
    "sequence or generate candidates where supported. The chosen sequence is used in assembling the "
    "library and in the applicable primer checks."
)
REVERSE_PRIMER = (
    "Settings for the reverse PCR primer used to amplify the probe library. Supply an existing primer "
    "sequence or generate one where supported. The reverse primer can also be used to screen "
    "forward-primer candidates for unwanted complementarity."
)
SEQUENCE = (
    "User-supplied DNA sequence for a loaded primer or oligo, written using A, C, G, and T in the "
    "orientation required by that component, normally 5' to 3'. Provide a sequence rather than a file "
    "path; added labels and modifications require explicit support from the pipeline."
)


# oligo properties
ISOFORM_CONSENSUS = (
    "Minimum percentage of the annotated transcript isoforms of a gene that contain the oligo target "
    "site. Enter a percentage from 0 to 100, not a fraction: 50 means at least half the annotated "
    "isoforms; 100 requires all of them. This measures annotation coverage, not transcript abundance."
)
TARGETED_EXONS = (
    "Exon identifiers to prioritize, for example ['1', '2', '3']; use identifiers present in the "
    "input annotations. In a filter, oligos outside the listed exons are removed. In a scoring "
    "setting, overlap with these exons is preferred without making it a mandatory requirement."
)

MAX_LEN_SELFCOMPLEMENT = (
    "Longest permitted complementary stretch within an oligo, in nucleotides (nt). Candidates "
    "exceeding this limit are removed because internal complementarity can promote folding, such as "
    "hairpins. Smaller limits are more restrictive; this sequence-based check is separate from the "
    "free-energy folding filter."
)
MAX_LEN_COMPLEMENT = (
    "Longest permitted complementary stretch, in nucleotides (nt), between the candidate oligo and "
    "the comparison sequence, such as the reverse primer. Candidates exceeding this limit are removed "
    "to reduce unwanted pairing or primer-dimer formation. Smaller limits reject more candidates."
)
HOMOPOLYMERIC_BASE_N = (
    "Run length at which consecutive copies of each listed nucleotide become prohibited. For example, "
    "{'A': 6} rejects AAAAAA and longer A runs, but allows five consecutive As. Unlisted bases have "
    "no run limit from this setting. The value is the first rejected length, not the longest accepted "
    "length."
)
PROHIBITED_SEQUENCES = (
    "Sequence motifs that must not occur in an oligo, for example ['TCT', 'CTC']. A candidate "
    "containing any listed motif is removed. Supply the nucleotide sequence of each motif; these "
    "entries are literal sequences, not pattern expressions."
)
KMER_ABUNDANCE_THRESHOLD = (
    "Maximum relative frequency allowed for short sequence motifs of each specified length. "
    "Abundances are calculated from the target FASTA files used to generate candidate probes "
    "(target_genome). A k-mer is a consecutive sequence of k bases. For example, {3: 0.05} "
    "prohibits 3-base motifs with an abundance above 5%; any candidate containing such a motif "
    "is removed. Values are fractions from 0 to 1, not percentages."
)

GC_CONTENT_MIN = (
    "Lower GC-content threshold, expressed as the percentage of oligo bases that are G or C (0-100). "
    "The current GC-content filter keeps values strictly above this threshold and below "
    "GC_content_max; an oligo exactly at the lower threshold is rejected."
)
GC_CONTENT_MAX = (
    "Upper GC-content threshold, expressed as the percentage of oligo bases that are G or C (0-100). "
    "The current GC-content filter keeps values strictly below this threshold and above "
    "GC_content_min; an oligo exactly at the upper threshold is rejected."
)
GC_CONTENT_OPT = (
    "Preferred percentage of G and C bases when ranking candidate oligos. Oligos closer to this value "
    "receive a better GC-content score. This is a preference, not an additional rejection threshold; "
    "choose it within the configured GC-content limits."
)

NUMBER_GC_GCCLAMP = (
    "Minimum combined number of G and C bases required in the 3' window defined by "
    "number_three_prime_base_GCclamp. For example, 1 with a 2-base window requires at least one of "
    "the final two bases to be G or C. Must not exceed the window length."
)
NUMBER_THREE_PRIME_BASE_GCCLAMP = (
    "Number of nucleotides at the 3' end of the oligo to inspect for a GC clamp. Within this window, "
    "at least number_GC_GCclamp bases must be G or C. The window must fit within the oligo sequence."
)

TM_MIN = (
    "Lower threshold for the predicted melting temperature (Tm), in degrees Celsius. Tm describes "
    "duplex stability under the specified sequence, concentration, and buffer assumptions. The "
    "current Tm filter keeps oligos strictly above this threshold and below Tm_max."
)
TM_MAX = (
    "Upper threshold for the predicted melting temperature (Tm), in degrees Celsius. Tm describes "
    "duplex stability under the specified sequence, concentration, and buffer assumptions. The "
    "current Tm filter keeps oligos strictly below this threshold and above Tm_min."
)
TM_OPT = (
    "Preferred predicted melting temperature (Tm), in degrees Celsius, when ranking candidates. "
    "Oligos closer to this value receive a better Tm score. Choose it within the configured Tm range. "
)
TM_DIF_MAX = (
    "Largest permitted absolute difference, in degrees Celsius, between the melting temperatures of "
    "paired binding arms. For example, 5 permits arms with Tm values no more than 5 degrees apart. "
    "Smaller values require more similar predicted binding strengths."
)
TM_PARAMETERS = (
    "Settings used to predict melting temperature (Tm): the temperature at which half the duplex "
    "population is dissociated under the assumed conditions. These include the thermodynamic model, "
    "strand concentrations, buffer ions, and optional chemical corrections. Use consistent conditions "
    "when comparing or filtering candidates. Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html"
)
TM_NN_PARAMETERS = (
    "Settings for the nearest-neighbor melting-temperature calculation. This predicts duplex "
    "stability from adjacent base pairs and accounts for the chosen thermodynamic data, strand "
    "concentrations, and salt model. The selected DNA/DNA tables describe a DNA duplex, even if the "
    "eventual experimental target is RNA. Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.Tm_NN"
)
TM_CHEM_CORRECTION_PARAMETERS = (
    "Optional adjustment of predicted melting temperature for DMSO and formamide in the buffer. "
    "Specify concentrations and the appropriate correction formula. These empirical corrections "
    "approximate the effect of the additives; they do not model every feature of the experimental "
    "hybridization conditions. Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.chem_correction"
)
TM_SALT_CORRECTION_PARAMETERS = (
    "Optional additional salt correction, separate from the salt correction already available inside "
    "the nearest-neighbor calculation. Check the selected methods to avoid counting the salt effect "
    "twice. Different methods return different kinds of correction terms and are not interchangeable "
    "as simple temperature offsets. Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.salt_correction"
)

FOLDING_TEMPERATURE = (
    "Temperature, in degrees Celsius, at which oligo folding and its free energy are predicted. Use "
    "the temperature relevant to the experimental step being assessed. This is an input to the "
    "folding calculation, not an oligo melting-temperature cutoff."
)
THRESHOLD_DELTA_G = (
    "Free-energy cutoff for predicted oligo secondary structure, in kcal/mol, evaluated at the "
    "specified temperature. Oligos with Gibbs free energy (delta G) at or below this cutoff are "
    "rejected; only higher values are kept. More negative values indicate more stable folding, so "
    "raising the cutoff makes this filter more restrictive."
)

PADLOCK_ARMS_PROPERTIES = (
    "Requirements for the two target-binding arms of a padlock probe, including minimum arm length "
    "and melting-temperature limits. These determine whether a candidate can be split into suitable "
    "arms around a ligation site."
)

# general filter parameters
ENABLED = (
    "Whether to apply this filter or correction. Set to true to use it or false to skip it. When "
    "disabled, its additional settings are not used in that step."
)
ACTION = (
    "How to handle oligos that meet this filter's rejection condition. Use 'filter' to remove them or "
    "'flag' to retain them with an annotation in the results. Flagging records a potential issue "
    "without excluding the sequence."
)
WEIGHT = (
    "Multiplier controlling how strongly this scoring component affects selection relative to the "
    "other scores. A larger positive value gives its preference or penalty more influence; 0 removes "
    "its contribution to the score. This changes ranking, not the mandatory filter thresholds."
)

# property filters
PROPERTY_FILTERS = (
    "Checks of the candidate sequence itself, such as GC content, melting temperature, repeated "
    "bases, and predicted folding. Candidates failing an enabled check are removed before final set "
    "selection; passing these checks does not by itself establish target specificity."
)
HARD_MASKED_SEQUENCES_FILTER = (
    "Remove candidates containing hard-masked bases, represented by N in the input sequences. Such "
    "positions usually mark unknown or deliberately excluded sequence. This avoids designing probes "
    "across positions without a specified base."
)
SOFT_MASKED_SEQUENCES_FILTER = (
    "Remove candidates overlapping lowercase bases in the input FASTA sequences. Lowercase commonly "
    "marks repeats or low-complexity regions. This filter uses existing masking annotations; it does "
    "not identify repeats independently."
)
ISOFORM_CONSENSUS_FILTER = (
    "Keep candidates whose target site is present in at least the specified percentage of a gene's "
    "annotated transcript isoforms. This helps select probes shared by multiple isoforms, based on "
    "the supplied annotation rather than measured expression."
)
TARGETED_EXONS_FILTER = (
    "Keep only candidates overlapping an exon in the supplied targeted_exons list. Use this when the "
    "experiment requires particular exons. Candidates targeting other exons are removed even if they "
    "otherwise pass the design criteria."
)
SELF_COMPLEMENTARITY_FILTER = (
    "Remove candidates whose self-complementary stretch exceeds the allowed length. This reduces "
    "sequence features that can promote unwanted folding, but is not a full prediction of hairpin "
    "stability under experimental conditions."
)
COMPLEMENT_REVERSE_PRIMER_FILTER = (
    "Remove candidate sequences with a complementary stretch to the supplied reverse primer that "
    "exceeds the allowed length. This reduces unwanted pairing between library components, including "
    "possible primer dimers."
)
HOMOPOLYMERIC_RUNS_FILTER = (
    "Remove candidates with long runs of one base, such as AAAAAA. For each listed base, the "
    "configured run length is the first length rejected; longer runs are also rejected. Bases absent "
    "from the threshold table are unrestricted by this filter."
)
PROHIBITED_SEQUENCES_FILTER = (
    "Remove candidates containing any listed forbidden motif. Where abundance-based motif detection "
    "is configured, overly frequent short motifs are added to the forbidden list before this check."
)
GC_CONTENT_FILTER = (
    "Keep candidates with GC content strictly between GC_content_min and GC_content_max. GC content "
    "is the percentage of bases that are G or C. Both boundary values are excluded by the current "
    "implementation."
)
GC_CLAMP_FILTER = (
    "Require a minimum number of G or C bases within the specified window at the oligo's 3' end. This "
    "is commonly used for primers to favor stable binding near the end from which DNA synthesis "
    "starts."
)
TM_FILTER = (
    "Keep candidates whose predicted melting temperature is strictly between Tm_min and Tm_max. The "
    "same concentration and buffer settings are used for these predictions; both boundary values are "
    "excluded by the current implementation."
)
SECONDARY_STRUCTURE_FILTER = (
    "Remove candidates predicted to fold too stably at the chosen temperature. Stability is assessed "
    "by Gibbs free energy (delta G), in kcal/mol: candidates at or below the configured cutoff are "
    "rejected because folding can compete with target binding."
)

# specificity filters
SPECIFICITY_FILTERS = (
    "Checks for sequence matches that could make a candidate bind or identify an unintended target. "
    "These can compare candidates with the reference sequences or with sequences elsewhere in the "
    "designed library. Detection depends on the supplied sequences and search settings."
)

READ_LENGTH_BIAS_FILTER = (
    "Remove probes for different target regions that share an identical sequence over the specified "
    "number of bases at their 5' ends. Such probes may be indistinguishable in short sequencing "
    "reads. This is an exact-prefix check, not a model of sequencing errors."
)
READ_LENGTH_BIAS = (
    "Number of nucleotides, counted from the probe's 5' end, to compare for exact matches between "
    "targets. For example, 20 checks whether probes for different regions have identical first 20 "
    "bases. Choose a length relevant to the part of the probe that will be read by sequencing."
)

SPECIFICITY_BLASTN_FILTER = (
    "Search the reference sequences with BLASTN and remove candidates with unintended matches that "
    "meet the configured hit criteria. Intended matches to the input target region are excluded where "
    "appropriate. Search sensitivity and the choice of reference sequences determine which potential "
    "off-targets can be found."
)
JUNCTION_REGION_SIZE = (
    "Size, in nucleotides, of the region around a probe ligation site or the junction between "
    "the binding sites of a left and right probe pair. A sequence match spanning this region "
    "counts as a potential off-target, even if it does not exceed the usual alignment-length "
    "or coverage cutoff. Such a match could support ligation or binding of both probes at an "
    "unintended target. Set to 0 to use only the usual cutoffs. This setting is independent "
    "of BLAST word_size."
)

CROSS_HYBRIDIZATION_BLASTN_FILTER = (
    "Compare candidate-associated sequences across the designed library using BLASTN and remove "
    "problematic candidates according to the filtering policy. This helps prevent sequences assigned "
    "to different targets from giving ambiguous or unintended readouts. It is not limited to oligos "
    "within one final set."
)

HYBRIDIZATION_PROBES_BLASTN_FILTER = (
    "Use BLASTN to check candidate sequences for matches in the hybridization-probe pool. "
    "Remove candidates with matches that meet the specified alignment-length or coverage "
    "criterion. The hybridization probes remain unchanged."
)

VARIANT_FILTER = (
    "Check whether probe binding sites overlap variants listed in the supplied VCF files, such as "
    "single-nucleotide substitutions or insertions/deletions. Depending on action, affected probes "
    "are removed or retained with a flag. Variants not present in the supplied files are not "
    "assessed."
)
REFERENCE_VARIANTS = (
    "Paths to variant files in Variant Call Format (VCF). Use files whose genome assembly and "
    "chromosome identifiers agree with the coordinates in the probe annotations. These files supply "
    "the known variants checked by the variant filter."
)

# efficiency filters
UNIFORM_DISTANCE_SCORE = (
    "Prefer probe sets whose binding sites are spread more evenly across the target region. This is a "
    "ranking preference in addition to the mandatory spacing constraint; it does not guarantee "
    "perfectly uniform coverage."
)
ISOFORM_CONSENSUS_SCORE = (
    "Prefer candidates whose binding site occurs in a larger percentage of the annotated transcript "
    "isoforms of a gene. This can favor probes shared across isoforms without imposing an additional "
    "hard rejection threshold."
)
TARGETED_EXONS_SCORE = (
    "Prefer candidates overlapping at least one of the specified exons. Candidates outside those "
    "exons can still be selected if they are otherwise suitable. Use the targeted-exon filter instead "
    "when overlap must be mandatory."
)
UTR_SCORE = (
    "Prefer candidates annotated as originating from a 5' or 3' untranslated region (UTR) when given "
    "a positive weight. UTRs are transcript regions outside the protein-coding sequence. This "
    "preference affects ranking rather than requiring every probe to target a UTR."
)
GC_CONTENT_SCORE = (
    "Prefer oligos whose percentage of G and C bases is closer to GC_content_opt. The weight controls "
    "this preference relative to other scoring criteria. Candidates must still pass any separately "
    "enabled GC-content filter."
)
TM_SCORE = (
    "Prefer oligos whose predicted melting temperature is closer to Tm_opt under the configured "
    "buffer and concentration assumptions. The weight controls this preference relative to other "
    "scoring criteria. Candidates must still pass any separately enabled Tm filter."
)


# set selection
PROBE_SET_SELECTION = (
    "Settings for choosing final groups of oligos from the candidates that survived filtering. These "
    "control the number of oligos, their spacing or shared properties, their ranking, and, where "
    "requested, diversity between alternative sets."
)
INDEPENDENT_SET_SELECTION = (
    "Generate independent oligo sets for each target region. Within each set, every pair of "
    "oligos must satisfy distance_between_probes: positive values require a gap, 0 allows "
    "adjacent binding sites without overlap, and negative values allow limited overlap. "
    "Candidate sets are ranked using the enabled scores, and alternative sets are selected "
    "according to the diversity settings."
)
N_SETS = (
    "Requested number of alternative oligo sets per target region. These are alternatives for the "
    "same target, not technical replicates or additional targets. Fewer sets may be available when "
    "size, spacing, or diversity constraints are restrictive."
)
SET_SIZE_MIN = (
    "Fewest oligos allowed in an acceptable set for one target region. If no suitable set of at least "
    "this size can be found, that target cannot receive an acceptable set and is reported as "
    "insufficient. Must not exceed set_size_opt."
)
SET_SIZE_OPT = (
    "Preferred number of oligos in a set for one target region. The selector can return smaller sets "
    "down to set_size_min when constraints prevent the preferred size. Increasing this value requires "
    "more compatible candidate binding sites."
)
DISTANCE_BETWEEN_PROBES = (
    "Spacing required between binding sites of probes in the same set, in nucleotides (nt). A "
    "positive value requires at least that many unbound bases between sites; 0 allows sites directly "
    "next to each other; a negative value permits overlap up to its absolute value, for example -5 "
    "allows up to 5 overlapping bases."
)
N_ATTEMPTS_GRAPH = (
    "Number of attempts to find suitable oligo sets for each target region. The first attempt "
    "uses all available candidates. Each later attempt temporarily excludes some candidates "
    "to find alternative sets. More attempts can produce a wider choice of sets but take longer."
)
N_ATTEMPTS_CLIQUE_ENUM = (
    "Maximum number of groups of mutually compatible oligos examined in each attempt. Within "
    "each group, all oligos satisfy the distance_between_probes requirement. These groups are "
    "used to build candidate sets. A higher limit explores more possibilities but takes longer."
)
DIVERSIFICATION_FRACTION = (
    "Fraction of candidate oligos temporarily excluded from each search attempt after the first. "
    "For example, 0.1 excludes 10% of candidates to encourage different oligo combinations. "
    "Candidates excluded in one attempt can be used again in another. Larger fractions can "
    "help find different sets but may leave too few oligos to form a set of the required size."
)
JACCARD_OPT = (
    "Preferred upper limit on similarity between alternative probe sets, from 0 to 1. Similarity is "
    "the number of shared oligos divided by the number of distinct oligos in either set; 0 means no "
    "shared oligos and 1 means identical sets. Lower values request more distinct alternatives; the "
    "limit may be relaxed using jaccard_step."
)
JACCARD_STEP = (
    "Amount added to the allowed Jaccard similarity when too few alternative sets satisfy the initial "
    "diversity limit. For example, 0.1 relaxes a limit of 0.5 to 0.6. Larger steps accept more "
    "overlap sooner; values are fractions, not percentages."
)

HOMOGENEOUS_PROPERTIES_SET_SELECTION = (
    "Choose a set whose members have similar values for selected properties, such as GC content and "
    "melting temperature. This minimizes variation within the set; it does not by itself require a "
    "particular mean GC content or melting temperature."
)
SET_SIZE = "Number of oligos required in the final selected set."
N_COMBINATIONS = (
    "Number of candidate oligo combinations to sample and compare when selecting a homogeneous set. "
    "More combinations can improve the result but increase run time. This is a search effort limit, "
    "not a request for that many output sets."
)
HOMOGENEOUS_PROPERTIES_WEIGHTS = (
    "Relative importance of variation in each property when choosing a homogeneous set, for example "
    "{'TmNN_oligo': 1.0, 'GC_content_oligo': 1.0}. A larger weight places more emphasis on making "
    "that property similar across members; 0 removes its contribution. Equal weights do not "
    "necessarily imply equal influence when properties have different numerical scales."
)


# BlastN specific parameters
BLASTN_SEARCH_PARAMETERS = (
    "Settings controlling how BLASTN searches for local sequence matches. The candidate is the query "
    "and the searched sequence is the subject. These options control which matches can be found and "
    "reported; the separate hit parameters determine which reported matches trigger filtering. "
    "Reference: https://www.ncbi.nlm.nih.gov/books/NBK279684/"
)
BLASTN_HIT_PARAMETERS = (
    "Criteria for deciding whether a sequence match reported by BLASTN counts as a potential "
    "off-target. Specify either an alignment-length cutoff in nucleotides or a coverage cutoff "
    "as a percentage of the candidate sequence length. A match must exceed the chosen cutoff. "
    "If junction-region checking is enabled, a match spanning the specified junction region"
    "counts as a potential off-target regardless of its alignment length or coverage. "
)
BLASTN_COVERAGE = (
    "Off-target alignment-length cutoff, expressed as a percentage of the full candidate length "
    "(0-100). A match counts as an off-target only if its alignment length exceeds this percentage. "
    "For example, for a 30-nt candidate at 50%, the alignment must be longer than 15 nucleotides. "
    "Alignment includes mismatches and gap positions, not just perfectly matching bases. "
    "Lower this value to make filtering more restrictive: shorter matches count as off-targets, "
    "so more candidates may be removed. Raise it to make filtering more permissive: longer matches "
    "are required, so more candidates may be retained. When junction-region checking is enabled, "
    "matches spanning that region count as off-targets regardless of this cutoff."
)
BLASTN_MIN_ALIGNMENT_LENGTH = (
    "Off-target alignment-length cutoff, in nucleotides. A match counts as an off-target only if "
    "its alignment length exceeds this value. For example, setting this value to 17 means that "
    "a match must be at least 18 nucleotides long to count as an off-target. Alignment length "
    "includes mismatches and gap positions, not just perfectly matching bases. Lower this value "
    "to make filtering more restrictive: shorter matches count as off-targets, so more candidates "
    "may be removed. Raise it to make filtering more permissive: longer matches are required, so "
    "more candidates may be retained. When junction-region checking is enabled, matches spanning "
    "that region count as off-targets regardless of this cutoff."
)
BLASTN_QUERY_LOC = (
    "Location on the query sequence in 1-based offsets (Format: start-stop). "
    "Reference: https://www.ncbi.nlm.nih.gov/books/NBK279684/"
)
BLASTN_STRAND = (
    "Query strand(s) to search against database/subject. Choice of both, minus, or plus. "
    "Reference: https://www.ncbi.nlm.nih.gov/books/NBK279684/"
)
BLASTN_TASK = "BLAST nucleotide search task. Reference: https://www.ncbi.nlm.nih.gov/books/NBK279684/"
BLASTN_EVALUE = (
    "Expectation value (E-value) threshold for retaining hits. BLAST default: 10; "
    "1000 for blastn-short. "
    "Reference: https://www.ncbi.nlm.nih.gov/IEB/ToolBox/CPP_DOC/doxyhtml/blast__args_8cpp_source.html"
)
BLASTN_WORD_SIZE = (
    "Seed size for the initial match. For dc-megablast, this counts matching nucleotides in a "
    "spaced seed; matches need not be consecutive. For other standard blastn tasks, this is "
    "the length of the initial exact match. "
    "Reference: https://www.ncbi.nlm.nih.gov/books/NBK279684/"
)
BLASTN_GAPOPEN = (
    "Gap-opening cost. Supported values depend on the nucleotide reward and mismatch penalty. "
    "Reference: https://www.ncbi.nlm.nih.gov/books/NBK279684/"
)
BLASTN_GAPEXTEND = (
    "Gap-extension cost. Supported values depend on the nucleotide reward and mismatch penalty. "
    "Reference: https://www.ncbi.nlm.nih.gov/books/NBK279684/"
)
BLASTN_PENALTY = "Penalty for a nucleotide mismatch. Reference: https://www.ncbi.nlm.nih.gov/books/NBK279684/"
BLASTN_REWARD = "Reward for a nucleotide match. Reference: https://www.ncbi.nlm.nih.gov/books/NBK279684/"
BLASTN_NUM_DESCRIPTIONS = (
    "Number of database sequences to show one-line descriptions for. "
    "Reference: https://www.ncbi.nlm.nih.gov/books/NBK279684/"
)
BLASTN_NUM_ALIGNMENTS = (
    "Number of database sequences to show alignments for. "
    "Reference: https://www.ncbi.nlm.nih.gov/books/NBK279684/"
)
BLASTN_SORTHITS = (
    "Hit sorting criterion: 0 = E-value, 1 = bit score, 2 = total score, "
    "3 = percent identity, 4 = query coverage. Applies only to output formats 0-4. "
    "Reference: https://www.ncbi.nlm.nih.gov/IEB/ToolBox/CPP_DOC/doxyhtml/blast__args_8cpp_source.html"
)
BLASTN_SORTHSPS = (
    "HSP sorting criterion: 0 = E-value, 1 = score, 2 = query start, "
    "3 = percent identity, 4 = subject start. Applies only to output format 0. "
    "Reference: https://www.ncbi.nlm.nih.gov/IEB/ToolBox/CPP_DOC/doxyhtml/blast__args_8cpp_source.html"
)
BLASTN_DUST = "Filter query sequence with dust. Reference: https://www.ncbi.nlm.nih.gov/books/NBK279684/"
BLASTN_SOFT_MASKING = (
    "Apply filtering locations as soft masks (i.e., only for finding initial matches). "
    "Reference: https://www.ncbi.nlm.nih.gov/books/NBK279684/"
)
BLASTN_LCASE_MASKING = (
    "Use lower case filtering in query and subject sequence(s). "
    "Reference: https://www.ncbi.nlm.nih.gov/books/NBK279684/"
)
BLASTN_DB_SOFT_MASK = (
    "Filtering algorithm ID to apply to the BLAST database as soft mask "
    "(i.e., only for finding initial matches). "
    "Reference: https://www.ncbi.nlm.nih.gov/books/NBK279684/"
)
BLASTN_DB_HARD_MASK = (
    "Filtering algorithm ID to apply to the BLAST database as hard mask "
    "(i.e., sequence is masked for all phases of search). "
    "Reference: https://www.ncbi.nlm.nih.gov/books/NBK279684/"
)
BLASTN_PERC_IDENTITY = "Percent identity cutoff. Reference: https://www.ncbi.nlm.nih.gov/books/NBK279684/"
BLASTN_QCOV_HSP_PERC = (
    "Minimum percentage of the query covered by each high-scoring segment pair (HSP). "
    "Reference: https://www.ncbi.nlm.nih.gov/IEB/ToolBox/CPP_DOC/doxyhtml/blast__args_8cpp_source.html"
)
BLASTN_MAX_HSPS = (
    "Maximum number of HSPs retained per query-subject pair, ranked by E-value. "
    "If omitted, all HSPs satisfying the E-value threshold are retained. "
    "Reference: https://www.ncbi.nlm.nih.gov/books/NBK279684/"
)
BLASTN_CULLING_LIMIT = (
    "Discard a hit if its query range is contained within the ranges of at least this many "
    "higher-scoring hits. Cannot be combined with best_hit_overhang or best_hit_score_edge. "
    "Reference: https://www.ncbi.nlm.nih.gov/IEB/ToolBox/CPP_DOC/doxyhtml/blast__args_8cpp_source.html"
)
BLASTN_BEST_HIT_OVERHANG = (
    "Best Hit algorithm overhang value (recommended: 0.1). Cannot be combined with culling_limit. "
    "Reference: https://www.ncbi.nlm.nih.gov/IEB/ToolBox/CPP_DOC/doxyhtml/blast__args_8cpp_source.html"
)
BLASTN_BEST_HIT_SCORE_EDGE = (
    "Best Hit algorithm score edge value (recommended: 0.1). Cannot be combined with culling_limit. "
    "Reference: https://www.ncbi.nlm.nih.gov/IEB/ToolBox/CPP_DOC/doxyhtml/blast__args_8cpp_source.html"
)
BLASTN_SUBJECT_BESTHIT = (
    "Retain the best HSP for each nonoverlapping query region within a subject sequence. "
    "Reference: https://www.ncbi.nlm.nih.gov/IEB/ToolBox/CPP_DOC/doxyhtml/blast__args_8cpp_source.html"
)
BLASTN_MAX_TARGET_SEQS = (
    "Maximum number of matching subject sequences retained. Intended for output formats without "
    "separate description and alignment sections, such as tabular output. Cannot be combined "
    "with num_descriptions or num_alignments. Database order resolves ties. "
    "Reference: https://www.ncbi.nlm.nih.gov/books/NBK279684/"
)
BLASTN_TEMPLATE_TYPE = (
    "Spaced-seed template type for dc-megablast: coding, optimal, or coding_and_optimal. "
    "Reference: https://www.ncbi.nlm.nih.gov/books/NBK279684/"
)
BLASTN_TEMPLATE_LENGTH = (
    "Spaced-seed template length for dc-megablast: 16, 18, or 21 nucleotides. "
    "Reference: https://www.ncbi.nlm.nih.gov/books/NBK279684/"
)
BLASTN_DB_SIZE = "Effective size of the database. Reference: https://www.ncbi.nlm.nih.gov/books/NBK279684/"
BLASTN_SEARCHSP = (
    "Effective length of the search space. Reference: https://www.ncbi.nlm.nih.gov/books/NBK279684/"
)
BLASTN_XDROP_UNGAP = (
    "X-dropoff value (in bits) for ungapped extensions. "
    "Reference: https://www.ncbi.nlm.nih.gov/books/NBK279684/"
)
BLASTN_XDROP_GAP = (
    "X-dropoff value (in bits) for preliminary gapped extensions. "
    "Reference: https://www.ncbi.nlm.nih.gov/books/NBK279684/"
)
BLASTN_XDROP_GAP_FINAL = (
    "X-dropoff value (in bits) for final gapped alignment. "
    "Reference: https://www.ncbi.nlm.nih.gov/books/NBK279684/"
)
BLASTN_NO_GREEDY = (
    "Use non-greedy dynamic programming for extension in megablast. "
    "Reference: https://www.ncbi.nlm.nih.gov/books/NBK279684/"
)
BLASTN_MIN_RAW_GAPPED_SCORE = (
    "Minimum raw gapped score to keep an alignment in the preliminary gapped and trace-back "
    "stages. Normally set based upon expect value. "
    "Reference: https://www.ncbi.nlm.nih.gov/books/NBK279684/"
)
BLASTN_UNGAPPED = "Perform ungapped alignment only. Reference: https://www.ncbi.nlm.nih.gov/books/NBK279684/"
BLASTN_WINDOW_SIZE = (
    "Window size for finding multiple seed hits. Set to 0 to use the one-hit algorithm. "
    "Reference: https://www.ncbi.nlm.nih.gov/books/NBK279684/"
)
BLASTN_OFF_DIAGONAL_RANGE = (
    "Number of off-diagonals to search for the 2nd hit, use 0 to turn off. "
    "Reference: https://www.ncbi.nlm.nih.gov/IEB/ToolBox/CPP_DOC/doxyhtml/blast__args_8cpp_source.html"
)

# Melting Temperature Parameters
TM_NN_CHECK = (
    "Whether Biopython prepares the sequence for melting-temperature calculation by removing "
    "whitespace and unsupported characters, converting letters to uppercase, and converting U to T. "
    "This is sequence cleaning, not a guarantee that every invalid character causes an error. "
    "Normally keep enabled. Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.Tm_NN"
)
TM_NN_STRICT = (
    "Whether to stop with an error when the thermodynamic tables lack data for a required base-pair "
    "combination. If false, Biopython can warn and continue with missing contributions, making the "
    "result unreliable. Keep true for routine probe design. Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.Tm_NN"
)
TM_NN_C_SEQ = (
    "Sequence of the target strand paired with the oligo, written 3' to 5' so corresponding bases "
    "face the oligo written 5' to 3'. Leave null to assume a perfect complement. Provide it to model "
    "a specific mismatch or overhanging end; it is not a reverse-complement sequence written 5' to "
    "3'. Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.Tm_NN"
)
TM_NN_SHIFT = (
    "Alignment offset, in nucleotides, between the oligo and the supplied complementary strand c_seq. "
    "A value of 0 aligns their first written positions. Change this when unequal lengths or shifted "
    "pairing create unpaired end bases; Biopython does not align the two sequences automatically. "
    "Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.Tm_NN"
)
TM_NN_SELFCOMP = (
    "Whether the oligo is assumed to pair with another copy of the same sequence to form a "
    "self-complementary duplex. If true, the calculation uses dnac1 and the symmetry correction, and "
    "ignores dnac2. This does not predict hairpins or test whether the sequence is "
    "self-complementary. Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.Tm_NN"
)
TM_NN_NN_TABLE = (
    "Thermodynamic data for adjacent base pairs used to calculate duplex stability. The supported "
    "DNA/DNA tables are 'DNA_NN1' (Breslauer, 1986), 'DNA_NN2' (Sugimoto, 1996), 'DNA_NN3' (Allawi "
    "and SantaLucia, 1997), and 'DNA_NN4' (SantaLucia and Hicks, 2004). Use a consistent model when "
    "setting Tm thresholds; these tables do not represent RNA/DNA duplexes. Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.Tm_NN"
)
TM_NN_TMM_TABLE = (
    "Thermodynamic data for a mismatched base pair at a duplex end. The supported table is "
    "'DNA_TMM1'. It is used when an explicitly supplied complementary sequence contains an end "
    "mismatch; it does not create or search for mismatches. Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.Tm_NN"
)
TM_NN_IMM_TABLE = (
    "Thermodynamic data for mismatched base pairs inside a duplex, including supported "
    "inosine-containing combinations. The supported table is 'DNA_IMM1'. Corrections require the "
    "actual partner sequence in c_seq, and not every possible mismatch has tabulated data. Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.Tm_NN"
)
TM_NN_DE_TABLE = (
    "Thermodynamic data for dangling ends: unpaired bases extending beyond the paired part of a "
    "duplex. The supported table is 'DNA_DE1'. Such ends must be represented using c_seq and, where "
    "needed, shift; they are not inferred by aligning sequences automatically. Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.Tm_NN"
)
TM_NN_DNAC1 = (
    "Concentration of the more concentrated strand, usually the oligo, in nanomolar (nM). It enters "
    "the strand-association calculation and affects the predicted Tm. Enter 25 for 25 nM, not "
    "0.000000025. Choose concentrations appropriate to the intended experimental comparison. "
    "Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.Tm_NN"
)
TM_NN_DNAC2 = (
    "Concentration of the less concentrated partner strand, usually the target, in nanomolar (nM). "
    "Together with dnac1, this sets the concentration dependence of predicted Tm. It is ignored when "
    "selfcomp is true; a value of 0 is an approximation, not a statement that experimental target is "
    "absent. Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.Tm_NN"
)
TM_NN_SALTCORR = (
    "Salt model used inside the nearest-neighbor Tm calculation. Use 0 for no correction; 1 = "
    "Schildkraut-Lifson; 2 = Wetmur; 3 = SantaLucia 1996; 4 or 5 = SantaLucia 1998 formulations; 6 = "
    "Owczarzy 2004; 7 = Owczarzy 2008. The methods handle salt differently, so use one appropriate to "
    "the buffer and avoid an unintended second correction. References: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.Tm_NN; "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.salt_correction"
)
TM_NN_NA = (
    "Sodium ion concentration in the hybridization or amplification buffer, in millimolar (mM), for "
    "the nearest-neighbor salt model. Enter the final ion concentration; for example, 300 means 300 "
    "mM. This value affects predicted duplex stability when salt correction is enabled. Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.Tm_NN"
)
TM_NN_K = (
    "Potassium ion concentration in the final buffer, in millimolar (mM), for the nearest-neighbor "
    "salt model. Use 0 when potassium is absent. Its contribution is combined with the other supplied "
    "buffer components according to saltcorr. Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.Tm_NN"
)
TM_NN_TRIS = (
    "Total Tris buffer concentration in millimolar (mM) used by the nearest-neighbor salt model. "
    "Supply the buffer concentration itself; the model accounts for the relevant ionic contribution. "
    "Use 0 when Tris is absent. Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.Tm_NN"
)
TM_NN_MG = (
    "Magnesium ion concentration in the final buffer, in millimolar (mM), for the nearest-neighbor "
    "salt model. Magnesium can strongly affect duplex stability. The selected salt method determines "
    "how Mg and binding to dNTPs are accounted for. Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.Tm_NN"
)
TM_NN_DNTPS = (
    "Total concentration of deoxynucleotide triphosphates (dNTPs), in millimolar (mM), for the salt "
    "calculation. dNTPs bind magnesium and reduce its free concentration; they are not an additional "
    "monovalent salt. Use 0 when dNTPs are absent, as in many hybridization buffers. Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.Tm_NN"
)
TM_CHEM_CORRECTION_DMSO = (
    "DMSO concentration as a percentage from 0 to 100 in the final buffer. Enter 5 for 5%, not 0.05. "
    "The correction subtracts this value multiplied by DMSOfactor from the predicted Tm; 0 gives no "
    "DMSO adjustment. Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.chem_correction"
)
TM_CHEM_CORRECTION_DMSOFACTOR = (
    "Predicted Tm decrease, in degrees Celsius, for each percentage point of DMSO. For example, 0.75 "
    "with 5% DMSO lowers Tm by 3.75 degrees Celsius. This empirical coefficient changes the "
    "calculation only; it does not change the buffer concentration. Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.chem_correction"
)
TM_CHEM_CORRECTION_FMD = (
    "Formamide concentration in the final buffer. With fmdmethod = 1, enter percent, for example 30 "
    "for 30%. With fmdmethod = 2, enter molar concentration, for example 1.25 for 1.25 M. A value of "
    "0 gives no formamide adjustment. Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.chem_correction"
)
TM_CHEM_CORRECTION_FMDFACTOR = (
    "Predicted Tm decrease, in degrees Celsius, for each percentage point of formamide when fmdmethod "
    "= 1. For example, 0.65 with 30% formamide lowers Tm by 19.5 degrees Celsius. This coefficient is "
    "not used by method 2. Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.chem_correction"
)
TM_CHEM_CORRECTION_FMDMETHOD = (
    "Formamide correction formula: 1 subtracts fmdfactor times the formamide percentage; 2 uses molar "
    "formamide concentration and oligo GC content. Method 2 therefore requires GC. These are "
    "empirical estimates; changing the method also changes the required units of fmd. Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.chem_correction"
)
TM_CHEM_CORRECTION_GC = (
    "Percentage of G and C bases in the oligo, from 0 to 100, used by formamide correction method 2. "
    "Enter 50 for 50% GC, not 0.5. This must describe the sequence being evaluated; it is not an "
    "optimal GC-content target. It is not needed by method 1. Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.chem_correction"
)
TM_CHEM_CORRECTION_ENABLED = (
    "Whether to adjust the calculated Tm for the supplied DMSO and formamide concentrations. If "
    "false, this chemical adjustment is skipped. If true but both additive concentrations are 0, "
    "these additives do not change the predicted temperature. Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.chem_correction"
)
TM_SALT_CORRECTION_NA = (
    "Final sodium ion concentration, in millimolar (mM), for the optional additional salt correction. "
    "This belongs to the separate correction step, not the Na field inside Tm_NN_parameters. Check "
    "the two salt settings together to avoid counting the same effect twice. Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.salt_correction"
)
TM_SALT_CORRECTION_K = (
    "Final potassium ion concentration, in millimolar (mM), for the optional additional salt "
    "correction. Use 0 when potassium is absent. Its contribution depends on the selected correction "
    "method. Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.salt_correction"
)
TM_SALT_CORRECTION_TRIS = (
    "Total Tris buffer concentration, in millimolar (mM), for the optional additional salt "
    "correction. Supply the buffer concentration itself; the model accounts for its ionic "
    "contribution. Use 0 when Tris is absent. Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.salt_correction"
)
TM_SALT_CORRECTION_MG = (
    "Final magnesium ion concentration, in millimolar (mM), for the optional additional salt "
    "correction. How magnesium and its binding to dNTPs affect the result depends on the correction "
    "method. Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.salt_correction"
)
TM_SALT_CORRECTION_DNTPS = (
    "Total dNTP concentration, in millimolar (mM), for the optional additional salt correction. dNTPs "
    "bind magnesium, which changes the amount available to stabilize a duplex. Use 0 when the buffer "
    "contains no dNTPs. Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.salt_correction"
)
TM_SALT_CORRECTION_METHOD = (
    "Salt-correction formula: 1 = Schildkraut-Lifson, 2 = Wetmur, 3 = SantaLucia 1996, 4-5 = "
    "SantaLucia 1998, 6 = Owczarzy 2004, 7 = Owczarzy 2008. Methods 1-4 return a temperature offset; "
    "method 5 changes entropy; methods 6-7 change reciprocal absolute temperature. An additional step "
    "that simply adds an offset supports only methods 1-4 correctly. Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.salt_correction"
)
TM_SALT_CORRECTION_ENABLED = (
    "Whether to apply the separate salt-correction step in addition to the nearest-neighbor "
    "calculation. Disabling this step does not disable saltcorr inside Tm_NN_parameters. Before "
    "enabling it, check that the salt effect is not counted twice and that the pipeline applies the "
    "selected correction method correctly. Reference: "
    "https://biopython.org/docs/latest/api/Bio.SeqUtils.MeltingTemp.html#Bio.SeqUtils.MeltingTemp.salt_correction"
)
