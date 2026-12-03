from typing import Annotated, Literal

from pydantic import (
    BaseModel,
    ConfigDict,
    Field,
    model_validator,
)
from typing_extensions import Self

import oligo_designer_toolsuite.config._parameter_descriptions as desc
from oligo_designer_toolsuite.config._general import (
    BaseProbabilities,
    General,
    ProtocolMetadata,
    RequiredParameters,
    TmChemCorrectionParameters,
    TmNNParameters,
    TmSaltCorrectionParameters,
)
from oligo_designer_toolsuite.config._oligo_efficiency_filter import GCContentScore, UTRScore
from oligo_designer_toolsuite.config._oligo_property_filters import (
    ComplementReversePrimerFilterConfig,
    GCClampFilterConfig,
    GCContentFilterConfig,
    HardMaskedFilterConfig,
    HomopolymericRunsFilterConfig,
    IsoformConsensusFilterConfig,
    SecondaryStructureFilterConfig,
    SelfComplementarityFilterConfig,
    SoftMaskedFilterConfig,
    TmFilterConfig,
)
from oligo_designer_toolsuite.config._oligo_selection import IndependentSetSelection
from oligo_designer_toolsuite.config._oligo_specificity_filters import (
    CrossHybridizationBlastnFilterConfig,
    SpecificityBlastnFilterConfig,
)
from oligo_designer_toolsuite.config._parameter_types import (
    DRNA,
    ChannelIDs,
    CodebookFile,
    InitailNumSequences,
    NBarcodeRounds,
    NPseudocolors,
    OligoLength,
    OligoLengthMax,
    OligoLengthMin,
    ReadoutProbeTableFile,
)

############################################
# Target probe
############################################


class TargetProbeOligoGeneration(BaseModel):
    """seqFISH+ target-probe (encoding probe) generation: the allowed probe length range."""

    model_config = ConfigDict(extra="forbid")

    probe_length_min: OligoLengthMin = Field(json_schema_extra={"x-quick-setting": True})
    probe_length_max: OligoLengthMax = Field(json_schema_extra={"x-quick-setting": True})

    @model_validator(mode="after")
    def _check_min_max(self) -> Self:
        """
        Ensure ``probe_length_min <= probe_length_max``.

        :return: Self, unchanged, to continue Pydantic validation.
        :rtype: Self
        :raises ValueError: If ``probe_length_min`` exceeds ``probe_length_max``.
        """
        if self.probe_length_min > self.probe_length_max:
            raise ValueError(
                f"'probe_length_min' ({self.probe_length_min}) must be <= 'probe_length_max' ({self.probe_length_max})"
            )
        return self


class TargetProbePropertyFilter(BaseModel):
    """Property filters applied to seqFISH+ target probes before specificity checks."""

    model_config = ConfigDict(extra="forbid")

    isoform_consensus_filter: IsoformConsensusFilterConfig = Field(description=desc.ISOFORM_CONSENSUS_FILTER)
    hard_masked_sequences_filter: HardMaskedFilterConfig = Field(
        description=desc.HARD_MASKED_SEQUENCES_FILTER
    )
    soft_masked_sequences_filter: SoftMaskedFilterConfig = Field(
        description=desc.SOFT_MASKED_SEQUENCES_FILTER
    )
    homopolymeric_runs_filter: HomopolymericRunsFilterConfig = Field(
        description=desc.HOMOPOLYMERIC_RUNS_FILTER
    )
    GC_content_filter: GCContentFilterConfig = Field(description=desc.GC_CONTENT_FILTER)
    secondary_structure_filter: SecondaryStructureFilterConfig = Field(
        description=desc.SECONDARY_STRUCTURE_FILTER
    )


class TargetProbeSpecificityFilter(BaseModel):
    """Specificity filters for seqFISH+ target probes (BLASTN against the reference and within-panel cross-hybridization)."""

    model_config = ConfigDict(extra="forbid")

    specificity_blastn_filter: SpecificityBlastnFilterConfig = Field(
        description=desc.SPECIFICITY_BLASTN_FILTER
    )
    cross_hybridization_blastn_filter: CrossHybridizationBlastnFilterConfig = Field(
        description=desc.CROSS_HYBRIDIZATION_BLASTN_FILTER
    )


class TargetProbeProbeSetSelection(BaseModel):
    """Probe-set selection strategy and scoring weights for seqFISH+ target probes (GC content and UTR overlap)."""

    model_config = ConfigDict(extra="forbid")

    independent_set_selection: IndependentSetSelection = Field(description=desc.INDEPENDENT_SET_SELECTION)
    GC_content_score: GCContentScore = Field(description=desc.GC_CONTENT_SCORE)
    UTR_score: UTRScore = Field(description=desc.UTR_SCORE)


class TargetProbes(BaseModel):
    """Top-level seqFISH+ target-probe section: oligo generation, filters, and set selection."""

    model_config = ConfigDict(extra="forbid")

    oligo_generation: TargetProbeOligoGeneration = Field(description=desc.OLIGO_GENERATION)
    property_filters: TargetProbePropertyFilter = Field(description=desc.PROPERTY_FILTERS)
    specificity_filters: TargetProbeSpecificityFilter = Field(description=desc.SPECIFICITY_FILTERS)
    probe_set_selection: TargetProbeProbeSetSelection = Field(description=desc.PROBE_SET_SELECTION)


############################################
# Readout probes
############################################

# The codebook and readout-probe table support both source="load" and
# source="generate", modelled as discriminated unions on `source`. Both use
# extra="ignore" so the shipped YAML validates in either branch.


class SeqfishPlusCodebookBase(BaseModel):
    """Shared seqFISH+ codebook settings: barcode rounds, pseudocolors per round, and fluorescence channels."""

    model_config = ConfigDict(extra="ignore")

    n_barcode_rounds: NBarcodeRounds = Field(json_schema_extra={"x-quick-setting": True})
    n_pseudocolors: NPseudocolors = Field(json_schema_extra={"x-quick-setting": True})
    channels_ids: ChannelIDs = Field(json_schema_extra={"x-quick-setting": True})


class SeqfishPlusCodebookLoad(SeqfishPlusCodebookBase):
    """seqFISH+ codebook variant that is loaded from a precomputed file."""

    source: Literal["load"] = Field(description=desc.SOURCE)
    codebook_file: CodebookFile


class SeqfishPlusCodebookGenerate(SeqfishPlusCodebookBase):
    """seqFISH+ codebook variant that is generated by the pipeline from the barcode-round and pseudocolor settings."""

    source: Literal["generate"] = Field(description=desc.SOURCE)


# use this order so that react-jsonschema-forms in ODT-Cloud selects the first
SeqfishPlusCodebook = Annotated[
    SeqfishPlusCodebookGenerate | SeqfishPlusCodebookLoad, Field(discriminator="source")
]


class SeqfishPlusReadoutProbeOligoGeneration(BaseModel):
    """seqFISH+ readout-probe generation: fixed length, per-base sampling bias, and initial candidate pool size."""

    model_config = ConfigDict(extra="forbid")

    probe_length: OligoLength
    base_probabilities: BaseProbabilities = Field(description=desc.BASE_PROBABILITIES)
    initial_num_sequences: InitailNumSequences


class SeqfishPlusReadoutProbePropertyFilter(BaseModel):
    """Property filters applied to seqFISH+ readout probes before specificity checks."""

    model_config = ConfigDict(extra="forbid")

    homopolymeric_runs_filter: HomopolymericRunsFilterConfig = Field(
        description=desc.HOMOPOLYMERIC_RUNS_FILTER
    )
    GC_content_filter: GCContentFilterConfig = Field(description=desc.GC_CONTENT_FILTER)


class SeqfishPlusReadoutProbeSpecificityFilter(BaseModel):
    """Specificity filters for seqFISH+ readout probes (BLASTN against the reference and within-panel cross-hybridization)."""

    model_config = ConfigDict(extra="forbid")

    specificity_blastn_filter: SpecificityBlastnFilterConfig = Field(
        description=desc.SPECIFICITY_BLASTN_FILTER
    )
    cross_hybridization_blastn_filter: CrossHybridizationBlastnFilterConfig = Field(
        description=desc.CROSS_HYBRIDIZATION_BLASTN_FILTER
    )


class SeqfishPlusReadoutProbeTableLoad(BaseModel):
    """seqFISH+ readout-probe-table variant that is loaded from a precomputed file."""

    model_config = ConfigDict(extra="forbid")

    source: Literal["load"] = Field(description=desc.SOURCE)
    readout_probe_table_file: ReadoutProbeTableFile


class SeqfishPlusReadoutProbeTableGenerate(BaseModel):
    """seqFISH+ readout-probe-table variant: designs readout probes with the full generation and filtering pipeline."""

    model_config = ConfigDict(extra="ignore")

    source: Literal["generate"] = Field(description=desc.SOURCE)
    oligo_generation: SeqfishPlusReadoutProbeOligoGeneration = Field(
        description=desc.OLIGO_GENERATION, json_schema_extra={"x-collapsed": True}
    )
    property_filters: SeqfishPlusReadoutProbePropertyFilter = Field(
        description=desc.PROPERTY_FILTERS,
        json_schema_extra={"x-collapsed": True},
    )
    specificity_filters: SeqfishPlusReadoutProbeSpecificityFilter = Field(
        description=desc.SPECIFICITY_FILTERS,
        json_schema_extra={"x-collapsed": True},
    )


# use this order so that react-jsonschema-forms in ODT-Cloud selects the first
# model as a default when no defaults are specified (as is currently the case)
SeqfishPlusReadoutProbeTable = Annotated[
    SeqfishPlusReadoutProbeTableGenerate | SeqfishPlusReadoutProbeTableLoad, Field(discriminator="source")
]


class ReadoutProbes(BaseModel):
    """seqFISH+ readout-probe section: pseudocolor codebook and readout-probe sequence table."""

    model_config = ConfigDict(extra="forbid")

    codebook: SeqfishPlusCodebook = Field(description=desc.CODEBOOK)
    readout_probe_table: SeqfishPlusReadoutProbeTable = Field(description=desc.READOUT_PROBE_TABLE)


############################################
# Primers
############################################

# The forward primer supports source="load" (provide a sequence) and
# source="generate" (design one), modelled as a discriminated union on `source`
# with extra="ignore". The reverse primer only supports source="load"
# (generate_reverse_primer raises FeatureNotImplementedError).


class SeqfishPlusForwardPrimerOligoGeneration(BaseModel):
    """seqFISH+ forward-primer generation: fixed length, per-base sampling bias, and initial candidate pool size."""

    model_config = ConfigDict(extra="forbid")

    probe_length: OligoLength
    base_probabilities: BaseProbabilities = Field(description=desc.BASE_PROBABILITIES)
    initial_num_sequences: InitailNumSequences


class SeqfishPlusForwardPrimerPropertyFilter(BaseModel):
    """Property filters applied to seqFISH+ forward-primer candidates."""

    model_config = ConfigDict(extra="forbid")

    homopolymeric_runs_filter: HomopolymericRunsFilterConfig = Field(
        description=desc.HOMOPOLYMERIC_RUNS_FILTER
    )
    GC_content_filter: GCContentFilterConfig = Field(description=desc.GC_CONTENT_FILTER)
    GC_clamp_filter: GCClampFilterConfig = Field(description=desc.GC_CLAMP_FILTER)
    self_complementarity_filter: SelfComplementarityFilterConfig = Field(
        description=desc.SELF_COMPLEMENTARITY_FILTER
    )
    complement_reverse_primer_filter: ComplementReversePrimerFilterConfig = Field(
        description=desc.COMPLEMENT_REVERSE_PRIMER_FILTER
    )
    Tm_filter: TmFilterConfig = Field(description=desc.TM_FILTER)
    secondary_structure_filter: SecondaryStructureFilterConfig = Field(
        description=desc.SECONDARY_STRUCTURE_FILTER
    )


class SeqfishPlusForwardPrimerSpecificityFilter(BaseModel):
    """Specificity filters for seqFISH+ forward-primer candidates against the reference and the hybridization probes."""

    model_config = ConfigDict(extra="forbid")

    specificity_blastn_filter: SpecificityBlastnFilterConfig = Field(
        description=desc.SPECIFICITY_BLASTN_FILTER,
    )
    hybridization_probes_blastn_filter: SpecificityBlastnFilterConfig = Field(
        description=desc.SPECIFICITY_BLASTN_FILTER,
    )


class SeqfishPlusForwardPrimerTmParameters(BaseModel):
    """Melting-temperature calculation settings used for seqFISH+ forward-primer design."""

    model_config = ConfigDict(extra="forbid")

    Tm_NN_parameters: TmNNParameters = Field(description=desc.TM_NN_PARAMETERS)
    Tm_chem_correction_parameters: TmChemCorrectionParameters = Field(
        description=desc.TM_CHEM_CORRECTION_PARAMETERS
    )
    Tm_salt_correction_parameters: TmSaltCorrectionParameters = Field(
        description=desc.TM_SALT_CORRECTION_PARAMETERS
    )


class SeqfishPlusForwardPrimerLoad(BaseModel):
    """seqFISH+ forward-primer variant that is loaded from a user-supplied sequence."""

    model_config = ConfigDict(extra="ignore")

    source: Literal["load"] = Field(description=desc.SOURCE)
    sequence: DRNA = Field(description=desc.SEQUENCE)


class SeqfishPlusForwardPrimerGenerate(BaseModel):
    """seqFISH+ forward-primer variant that is designed by the pipeline with full generation and filtering settings."""

    model_config = ConfigDict(extra="ignore")

    source: Literal["generate"] = Field(description=desc.SOURCE)
    oligo_generation: SeqfishPlusForwardPrimerOligoGeneration = Field(
        description=desc.OLIGO_GENERATION,
        json_schema_extra={"x-collapsed": True},
    )
    property_filters: SeqfishPlusForwardPrimerPropertyFilter = Field(
        description=desc.PROPERTY_FILTERS,
        json_schema_extra={"x-collapsed": True},
    )
    specificity_filters: SeqfishPlusForwardPrimerSpecificityFilter = Field(
        description=desc.SPECIFICITY_FILTERS,
        json_schema_extra={"x-collapsed": True},
    )
    Tm_parameters: SeqfishPlusForwardPrimerTmParameters = Field(
        description=desc.TM_PARAMETERS,
        json_schema_extra={"x-collapsed": True},
    )


# use this order so that react-jsonschema-forms in ODT-Cloud selects the first
# model as a default when no defaults are specified (as is currently the case)
SeqfishPlusForwardPrimer = Annotated[
    SeqfishPlusForwardPrimerGenerate | SeqfishPlusForwardPrimerLoad, Field(discriminator="source")
]


class SeqfishPlusReversePrimer(BaseModel):
    """seqFISH+ reverse primer; only supports loading a user-supplied sequence (generation is not implemented)."""

    model_config = ConfigDict(extra="forbid")

    source: Literal["load"] = Field(description=desc.SOURCE)
    sequence: DRNA = Field(description=desc.SEQUENCE)


class Primers(BaseModel):
    """Forward and reverse seqFISH+ primer sequences used to amplify the probe library."""

    model_config = ConfigDict(extra="forbid")

    forward_primer: SeqfishPlusForwardPrimer = Field(description=desc.FORWARD_PRIMER)
    reverse_primer: SeqfishPlusReversePrimer = Field(description=desc.REVERSE_PRIMER)


############################################
# Top level
############################################


# The front end builds its form from this, so `general` stays out of it.
class SeqfishPlusProbeDesignerConfigBase(BaseModel):
    """seqFISH+ configuration subset consumed by the frontend form (no runtime ``general`` section)."""

    model_config = ConfigDict(extra="forbid")
    schema_version: Literal[2]
    target_probes: TargetProbes
    readout_probes: ReadoutProbes
    primers: Primers


class SeqfishPlusProbeDesignerConfig(SeqfishPlusProbeDesignerConfigBase):
    """Full seqFISH+ pipeline configuration, including runtime, metadata, and required input files."""

    general: General
    metadata: ProtocolMetadata

    required_parameters: RequiredParameters
