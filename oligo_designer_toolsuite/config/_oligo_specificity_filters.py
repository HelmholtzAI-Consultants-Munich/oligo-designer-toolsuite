############################################
# Imports
############################################

from typing import Annotated, Literal

from pydantic import (
    AliasChoices,
    BaseModel,
    ConfigDict,
    Field,
    NonNegativeInt,
    NonPositiveInt,
    PositiveInt,
    model_serializer,
)

import oligo_designer_toolsuite.config._parameter_descriptions as desc

############################################
# Pydantic Models
############################################


class BlastnSearchParameters(BaseModel):
    """Command-line options forwarded to the BLASTN search.

    Fields mirror the public BLAST+ flags (see the BLAST+ documentation for exact semantics).
    Options that would require additional input files, that are managed by the pipeline itself
    (``-db``, ``-out``, ``-query``), or that are unsafe to expose (``-help``, ``-version``) are
    intentionally omitted. Each field carries both the dashed CLI alias (e.g. ``-task``) and the
    plain Python name so the same model validates YAML written either way.
    """

    model_config = ConfigDict(extra="forbid", validate_by_name=True, validate_by_alias=True)

    # don't allow: -h; -help; -version; -query
    query_loc: str | None = Field(
        default=None,
        validation_alias=AliasChoices("-query_loc", "query_loc"),
        serialization_alias="-query_loc",
        description=desc.BLASTN_QUERY_LOC,
    )
    strand: Literal["plus", "minus", "both"] | None = Field(
        default=None,
        validation_alias=AliasChoices("-strand", "strand"),
        serialization_alias="-strand",
        description=desc.BLASTN_STRAND,
    )
    task: Literal["megablast", "dc-megablast", "blastn", "blastn-short", "rmblastn"] | None = Field(
        default=None,
        validation_alias=AliasChoices("-task", "task"),
        serialization_alias="-task",
        description=desc.BLASTN_TASK,
    )
    # don't allow: -db; -out
    evalue: float | None = Field(
        default=None,
        validation_alias=AliasChoices("-evalue", "evalue"),
        serialization_alias="-evalue",
        description=desc.BLASTN_EVALUE,
    )
    word_size: NonNegativeInt | None = Field(
        default=None,
        validation_alias=AliasChoices("-word_size", "word_size"),
        serialization_alias="-word_size",
        ge=4,
        description=desc.BLASTN_WORD_SIZE,
    )
    gapopen: NonNegativeInt | None = Field(
        default=None,
        validation_alias=AliasChoices("-gapopen", "gapopen"),
        serialization_alias="-gapopen",
        description=desc.BLASTN_GAPOPEN,
    )
    gapextend: NonNegativeInt | None = Field(
        default=None,
        validation_alias=AliasChoices("-gapextend", "gapextend"),
        serialization_alias="-gapextend",
        description=desc.BLASTN_GAPEXTEND,
    )
    penalty: NonPositiveInt | None = Field(
        default=None,
        validation_alias=AliasChoices("-penalty", "penalty"),
        serialization_alias="-penalty",
        description=desc.BLASTN_PENALTY,
    )
    reward: NonNegativeInt | None = Field(
        default=None,
        validation_alias=AliasChoices("-reward", "reward"),
        serialization_alias="-reward",
        description=desc.BLASTN_REWARD,
    )
    # don't allow use_index/index_name as another file would be needed
    # don't allow subject/subject_loc as another file would be needed
    # don't allow: -outfmt; -show_gis
    num_descriptions: NonNegativeInt | None = Field(
        default=None,
        validation_alias=AliasChoices("-num_descriptions", "num_descriptions"),
        serialization_alias="-num_descriptions",
        description=desc.BLASTN_NUM_DESCRIPTIONS,
    )
    num_alignments: NonNegativeInt | None = Field(
        default=None,
        validation_alias=AliasChoices("-num_alignments", "num_alignments"),
        serialization_alias="-num_alignments",
        description=desc.BLASTN_NUM_ALIGNMENTS,
    )
    # don't allow: line_length; html
    sorthits: NonNegativeInt | None = Field(
        default=None,
        validation_alias=AliasChoices("-sorthits", "sorthits"),
        serialization_alias="-sorthits",
        le=4,
        description=desc.BLASTN_SORTHITS,
    )
    sorthsps: NonNegativeInt | None = Field(
        default=None,
        validation_alias=AliasChoices("-sorthsps", "sorthsps"),
        serialization_alias="-sorthsps",
        le=4,
        description=desc.BLASTN_SORTHSPS,
    )
    dust: str | None = Field(
        default=None,
        validation_alias=AliasChoices("-dust", "dust"),
        serialization_alias="-dust",
        description=desc.BLASTN_DUST,
    )
    # don't allow: filtering_db as another file would be needed; window_masker_taxid; window_masker_db as then another file would be needed
    soft_masking: bool | None = Field(
        default=None,
        validation_alias=AliasChoices("-soft_masking", "soft_masking"),
        serialization_alias="-soft_masking",
        description=desc.BLASTN_SOFT_MASKING,
    )
    lcase_masking: bool | None = Field(
        default=None,
        validation_alias=AliasChoices("-lcase_masking", "lcase_masking"),
        serialization_alias="-lcase_masking",
        description=desc.BLASTN_LCASE_MASKING,
    )
    # don't allow the following options as additional files would be needed: gilist; seqidlist; negative_gilist; negative_seqidlist
    # taxids (theoretically no extra file needed, but we blast against only the target genome); negative_taxids; taxidlist
    # negative_taxidlist; no_taxid_expansion; entrez_query
    db_soft_mask: str | None = Field(
        default=None,
        validation_alias=AliasChoices("-db_soft_mask", "db_soft_mask"),
        serialization_alias="-db_soft_mask",
        description=desc.BLASTN_DB_SOFT_MASK,
    )
    db_hard_mask: str | None = Field(
        default=None,
        validation_alias=AliasChoices("-db_hard_mask", "db_hard_mask"),
        serialization_alias="-db_hard_mask",
        description=desc.BLASTN_DB_HARD_MASK,
    )
    perc_identity: float | None = Field(
        default=None,
        validation_alias=AliasChoices("-perc_identity", "perc_identity"),
        serialization_alias="-perc_identity",
        description=desc.BLASTN_PERC_IDENTITY,
        ge=0,
        le=100,
    )
    qcov_hsp_perc: float | None = Field(
        default=None,
        validation_alias=AliasChoices("-qcov_hsp_perc", "qcov_hsp_perc"),
        serialization_alias="-qcov_hsp_perc",
        description=desc.BLASTN_QCOV_HSP_PERC,
        ge=0,
        le=100,
    )
    max_hsps: PositiveInt | None = Field(
        default=None,
        validation_alias=AliasChoices("-max_hsps", "max_hsps"),
        serialization_alias="-max_hsps",
        description=desc.BLASTN_MAX_HSPS,
    )
    culling_limit: NonNegativeInt | None = Field(
        default=None,
        validation_alias=AliasChoices("-culling_limit", "culling_limit"),
        serialization_alias="-culling_limit",
        description=desc.BLASTN_CULLING_LIMIT,
    )
    best_hit_overhang: float | None = Field(
        default=None,
        validation_alias=AliasChoices("-best_hit_overhang", "best_hit_overhang"),
        serialization_alias="-best_hit_overhang",
        description=desc.BLASTN_BEST_HIT_OVERHANG,
        gt=0,
        lt=0.5,
    )
    best_hit_score_edge: float | None = Field(
        default=None,
        validation_alias=AliasChoices("-best_hit_score_edge", "best_hit_score_edge"),
        serialization_alias="-best_hit_score_edge",
        description=desc.BLASTN_BEST_HIT_SCORE_EDGE,
        gt=0,
        lt=0.5,
    )
    subject_besthit: bool | None = Field(
        default=None,
        validation_alias=AliasChoices("-subject_besthit", "subject_besthit"),
        serialization_alias="-subject_besthit",
        description=desc.BLASTN_SUBJECT_BESTHIT,
    )
    max_target_seqs: PositiveInt | None = Field(
        default=None,
        validation_alias=AliasChoices("-max_target_seqs", "max_target_seqs"),
        serialization_alias="-max_target_seqs",
        description=desc.BLASTN_MAX_TARGET_SEQS,
    )
    template_type: Literal["coding", "coding_and_optimal", "optimal"] | None = Field(
        default=None,
        validation_alias=AliasChoices("-template_type", "template_type"),
        serialization_alias="-template_type",
        description=desc.BLASTN_TEMPLATE_TYPE,
    )
    # template_length is actually int, but only 3 values, therefore implemented as literal
    template_length: Literal["16", "18", "21"] | None = Field(
        default=None,
        validation_alias=AliasChoices("-template_length", "template_length"),
        serialization_alias="-template_length",
        description=desc.BLASTN_TEMPLATE_LENGTH,
    )
    db_size: int | None = Field(
        default=None,
        validation_alias=AliasChoices("-db_size", "db_size"),
        serialization_alias="-db_size",
        description=desc.BLASTN_DB_SIZE,
    )
    searchsp: NonNegativeInt | None = Field(
        default=None,
        validation_alias=AliasChoices("-searchsp", "searchsp"),
        serialization_alias="-searchsp",
        description=desc.BLASTN_SEARCHSP,
    )
    # don't allow because extra file needed: import_search_strategy; export_search_strategy
    xdrop_ungap: float | None = Field(
        default=None,
        validation_alias=AliasChoices("-xdrop_ungap", "xdrop_ungap"),
        serialization_alias="-xdrop_ungap",
        description=desc.BLASTN_XDROP_UNGAP,
    )
    xdrop_gap: float | None = Field(
        default=None,
        validation_alias=AliasChoices("-xdrop_gap", "xdrop_gap"),
        serialization_alias="-xdrop_gap",
        description=desc.BLASTN_XDROP_GAP,
    )
    xdrop_gap_final: float | None = Field(
        default=None,
        validation_alias=AliasChoices("-xdrop_gap_final", "xdrop_gap_final"),
        serialization_alias="-xdrop_gap_final",
        description=desc.BLASTN_XDROP_GAP_FINAL,
    )
    no_greedy: bool | None = Field(
        default=None,
        validation_alias=AliasChoices("-no_greedy", "no_greedy"),
        serialization_alias="-no_greedy",
        description=desc.BLASTN_NO_GREEDY,
    )
    min_raw_gapped_score: int | None = Field(
        default=None,
        validation_alias=AliasChoices("-min_raw_gapped_score", "min_raw_gapped_score"),
        serialization_alias="-min_raw_gapped_score",
        description=desc.BLASTN_MIN_RAW_GAPPED_SCORE,
    )
    ungapped: bool | None = Field(
        default=None,
        validation_alias=AliasChoices("-ungapped", "ungapped"),
        serialization_alias="-ungapped",
        description=desc.BLASTN_UNGAPPED,
    )
    window_size: NonNegativeInt | None = Field(
        default=None,
        validation_alias=AliasChoices("-window_size", "window_size"),
        serialization_alias="-window_size",
        description=desc.BLASTN_WINDOW_SIZE,
    )
    off_diagonal_range: NonNegativeInt | None = Field(
        default=None,
        validation_alias=AliasChoices("-off_diagonal_range", "off_diagonal_range"),
        serialization_alias="-off_diagonal_range",
        description=desc.BLASTN_OFF_DIAGONAL_RANGE,
    )
    # don't allow: parse_deflines; num_threads; mt_mode; remote

    @model_serializer
    def serialize(self) -> dict:
        """
        Serialize the search parameters into the form BLASTN's CLI expects.

        Three cases are handled:

        1. ``-soft_masking`` must always be emitted when set, as the lowercase string ``"true"`` or
           ``"false"`` that BLAST accepts.
        2. Other boolean fields are flags: when ``True`` they are emitted with an empty value so
           the flag appears on the command line; when ``False`` or ``None`` they are omitted.
        3. All other fields are emitted whenever they are not ``None``.

        :return: Mapping from the dashed BLAST option name to the value to pass on the command line.
        :rtype: dict
        """
        parameters = {}
        # Booleans are modelled as bool rather than as string flags so ODT-Cloud can render them as checkboxes.
        for name, value in self.__dict__.items():
            final_parameter_name = self.__class__.model_fields[name].serialization_alias or name
            if final_parameter_name == "-soft_masking" and value is not None:
                parameters[final_parameter_name] = str(value).lower()  # BLAST uses lower case boolean
            elif isinstance(value, bool):
                if value:
                    # a flag just needs to be present but doesn't have a value
                    parameters[final_parameter_name] = ""
            else:
                if value is not None:
                    parameters[final_parameter_name] = value
        return parameters


class BlastnHitParametersCoverage(BaseModel):
    """BLASTN hit criterion based on minimum query coverage: an alignment counts as off-target if it covers at least ``value`` percent of the query."""

    model_config = ConfigDict(extra="forbid")
    hit_criterion: Literal["coverage"]
    value: float = Field(ge=0, le=100, description=desc.BLASTN_COVERAGE)


class BlastnHitParametersMinAlignmentLength(BaseModel):
    """BLASTN hit criterion based on minimum alignment length: an alignment counts as off-target if its length is at least ``value`` nucleotides."""

    model_config = ConfigDict(extra="forbid")
    hit_criterion: Literal["min_alignment_length"]
    value: NonNegativeInt = Field(description=desc.BLASTN_MIN_ALIGNMENT_LENGTH)


BlastnHitParameters = Annotated[
    BlastnHitParametersCoverage | BlastnHitParametersMinAlignmentLength, Field(discriminator="hit_criterion")
]


# Read Length Bias Filter
class ReadLengthBiasFilterEnabled(BaseModel):
    """Enabled variant of the read-length-bias filter: drops oligos sharing an identical 5' prefix of length ``read_length_bias``."""

    model_config = ConfigDict(extra="forbid")
    enabled: Literal[True]
    read_length_bias: Annotated[NonNegativeInt, Field(description=desc.READ_LENGTH_BIAS)]


class ReadLengthBiasFilterDisabled(BaseModel):
    """Disabled variant of the read-length-bias filter; other filter fields from the shipped YAML are ignored."""

    model_config = ConfigDict(extra="ignore")
    enabled: Literal[False]


ReadLengthBiasFilterConfig = Annotated[
    ReadLengthBiasFilterEnabled | ReadLengthBiasFilterDisabled, Field(discriminator="enabled")
]


# BlastN filter
class SpecificityBlastnFilterEnabled(BaseModel):
    """Enabled variant of the specificity BLASTN filter: rejects oligos with significant off-target hits against the reference sequences."""

    model_config = ConfigDict(extra="forbid")
    enabled: Literal[True]
    blastn_search_parameters: Annotated[
        BlastnSearchParameters,
        Field(description=desc.BLASTN_SEARCH_PARAMETERS, json_schema_extra={"x-collapsed": True}),
    ]
    blastn_hit_parameters: Annotated[BlastnHitParameters, Field(description=desc.BLASTN_HIT_PARAMETERS)]


class BlastNSeedregionSiteFilterEnabled(SpecificityBlastnFilterEnabled):
    """Specificity BLASTN variant that additionally requires off-target hits to span a seed region of ``junction_region_size`` bases around the junction/ligation site."""

    junction_region_size: NonNegativeInt = Field(description=desc.JUNCTION_REGION_SIZE)


class SpecificityBlastnFilterDisabled(BaseModel):
    """Disabled variant of the specificity BLASTN filter; other filter fields from the shipped YAML are ignored."""

    model_config = ConfigDict(extra="ignore")
    enabled: Literal[False]


SpecificityBlastnFilterConfig = Annotated[
    SpecificityBlastnFilterEnabled | SpecificityBlastnFilterDisabled, Field(discriminator="enabled")
]

SpecificityBlastnSeedregionSiteFilterConfig = Annotated[
    BlastNSeedregionSiteFilterEnabled | SpecificityBlastnFilterDisabled, Field(discriminator="enabled")
]


# Variant Filter
class VariantFilterEnabled(BaseModel):
    """Enabled variant of the variant filter: checks oligos against known variants in the given VCF files and either flags or removes the overlaps, per ``action``."""

    model_config = ConfigDict(extra="forbid")
    enabled: Literal[True]
    reference_variants: Annotated[list[str], Field(min_length=1, description=desc.REFERENCE_VARIANTS)]
    action: Annotated[Literal["flag", "filter"], Field(description=desc.ACTION)]


class VariantFilterDisabled(BaseModel):
    """Disabled variant of the variant filter; other filter fields from the shipped YAML are ignored."""

    model_config = ConfigDict(extra="ignore")
    enabled: Literal[False]


VariantFilterConfig = Annotated[VariantFilterEnabled | VariantFilterDisabled, Field(discriminator="enabled")]
