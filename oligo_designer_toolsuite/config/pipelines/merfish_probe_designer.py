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
from oligo_designer_toolsuite.config._oligo_efficiency_filter import (
    GCContentScore,
    IsoformConsensusScore,
    TmScore,
)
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
from oligo_designer_toolsuite.config._oligo_selection import (
    HomogeneousPropertiesSetSelection,
    IndependentSetSelection,
)
from oligo_designer_toolsuite.config._oligo_specificity_filters import (
    CrossHybridizationBlastnFilterConfig,
    SpecificityBlastnFilterConfig,
)
from oligo_designer_toolsuite.config._parameter_types import (
    DRNA,
    ChannelIDs,
    CodebookFile,
    HammingWeight,
    InitailNumSequences,
    MinHammingDist,
    NBits,
    OligoLength,
    OligoLengthMax,
    OligoLengthMin,
    ReadoutProbeTableFile,
)

############################################
# Target probe
############################################


class TargetProbeOligoGeneration(BaseModel):
    """MERFISH target-probe (encoding probe) generation: the allowed probe length range."""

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
    """Property filters applied to MERFISH target probes before specificity checks."""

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
    Tm_filter: TmFilterConfig = Field(description=desc.TM_FILTER)
    secondary_structure_filter: SecondaryStructureFilterConfig = Field(
        description=desc.SECONDARY_STRUCTURE_FILTER
    )


class TargetProbeSpecificityFilter(BaseModel):
    """Specificity filters for MERFISH target probes (BLASTN against the reference and within-panel cross-hybridization)."""

    model_config = ConfigDict(extra="forbid")

    specificity_blastn_filter: SpecificityBlastnFilterConfig = Field(
        description=desc.SPECIFICITY_BLASTN_FILTER
    )
    cross_hybridization_blastn_filter: CrossHybridizationBlastnFilterConfig = Field(
        description=desc.CROSS_HYBRIDIZATION_BLASTN_FILTER
    )


class TargetProbeProbeSetSelection(BaseModel):
    """Probe-set selection strategy and scoring weights for MERFISH target probes."""

    model_config = ConfigDict(extra="forbid")

    independent_set_selection: IndependentSetSelection = Field(description=desc.INDEPENDENT_SET_SELECTION)
    isoform_consensus_score: IsoformConsensusScore = Field(description=desc.ISOFORM_CONSENSUS_SCORE)
    GC_content_score: GCContentScore = Field(description=desc.GC_CONTENT_SCORE)
    Tm_score: TmScore = Field(description=desc.TM_SCORE)


class TargetProbeTmParameters(BaseModel):
    """Melting-temperature calculation settings used for the MERFISH target probes."""

    model_config = ConfigDict(extra="forbid")

    Tm_NN_parameters: TmNNParameters = Field(description=desc.TM_NN_PARAMETERS)
    Tm_chem_correction_parameters: TmChemCorrectionParameters = Field(
        description=desc.TM_CHEM_CORRECTION_PARAMETERS
    )
    Tm_salt_correction_parameters: TmSaltCorrectionParameters = Field(
        description=desc.TM_SALT_CORRECTION_PARAMETERS
    )


class TargetProbes(BaseModel):
    """Top-level MERFISH target-probe section: oligo generation, filters, selection, and Tm settings."""

    model_config = ConfigDict(extra="forbid")

    oligo_generation: TargetProbeOligoGeneration = Field(description=desc.OLIGO_GENERATION)
    property_filters: TargetProbePropertyFilter = Field(description=desc.PROPERTY_FILTERS)
    specificity_filters: TargetProbeSpecificityFilter = Field(description=desc.SPECIFICITY_FILTERS)
    probe_set_selection: TargetProbeProbeSetSelection = Field(description=desc.PROBE_SET_SELECTION)
    Tm_parameters: TargetProbeTmParameters = Field(description=desc.TM_PARAMETERS)


############################################
# Readout probes
############################################

# The codebook and readout-probe table support both source="load" and
# source="generate", modelled as discriminated unions on `source`. Both use
# extra="ignore" so the shipped YAML validates in either branch.


class MerfishCodebookBase(BaseModel):
    """Shared MERFISH codebook settings: bits per barcode and number of active bits per target (weight)."""

    model_config = ConfigDict(extra="ignore")

    n_bits: NBits = Field(json_schema_extra={"x-quick-setting": True})
    hamming_weight: HammingWeight = Field(json_schema_extra={"x-quick-setting": True})


class MerfishCodebookLoad(MerfishCodebookBase):
    """MERFISH codebook variant that is loaded from a precomputed file."""

    source: Literal["load"] = Field(description=desc.SOURCE)
    codebook_file: CodebookFile


class MerfishCodebookGenerate(MerfishCodebookBase):
    """MERFISH codebook variant that is generated by the pipeline, controlled by the minimum Hamming distance."""

    source: Literal["generate"] = Field(description=desc.SOURCE)
    min_hamming_dist: MinHammingDist = Field(json_schema_extra={"x-quick-setting": True})


# use this order so that react-jsonschema-forms in ODT-Cloud selects the first
MerfishCodebook = Annotated[MerfishCodebookGenerate | MerfishCodebookLoad, Field(discriminator="source")]


class MerfishReadoutProbeOligoGeneration(BaseModel):
    """MERFISH readout-probe generation: fixed length, per-base sampling bias, and initial candidate pool size."""

    model_config = ConfigDict(extra="forbid")

    probe_length: OligoLength
    base_probabilities: BaseProbabilities = Field(description=desc.BASE_PROBABILITIES)
    initial_num_sequences: InitailNumSequences


class MerfishReadoutProbePropertyFilter(BaseModel):
    """Property filters applied to MERFISH readout probes before specificity checks."""

    model_config = ConfigDict(extra="forbid")

    homopolymeric_runs_filter: HomopolymericRunsFilterConfig = Field(
        description=desc.HOMOPOLYMERIC_RUNS_FILTER
    )
    GC_content_filter: GCContentFilterConfig = Field(description=desc.GC_CONTENT_FILTER)


class MerfishReadoutProbeSpecificityFilter(BaseModel):
    """Specificity filters for MERFISH readout probes (BLASTN against the reference and within-panel cross-hybridization)."""

    model_config = ConfigDict(extra="forbid")

    specificity_blastn_filter: SpecificityBlastnFilterConfig = Field(
        description=desc.SPECIFICITY_BLASTN_FILTER
    )
    cross_hybridization_blastn_filter: CrossHybridizationBlastnFilterConfig = Field(
        description=desc.CROSS_HYBRIDIZATION_BLASTN_FILTER
    )


class MerfishReadoutProbeSetSelection(BaseModel):
    """MERFISH readout-probe-set selection: picks the most homogeneous set across configured properties."""

    model_config = ConfigDict(extra="forbid")

    homogeneous_properties_set_selection: HomogeneousPropertiesSetSelection = Field(
        description=desc.HOMOGENEOUS_PROPERTIES_SET_SELECTION
    )


class MerfishReadoutProbesTmParameters(BaseModel):
    """Melting-temperature calculation settings used for MERFISH readout probes."""

    model_config = ConfigDict(extra="forbid")

    Tm_NN_parameters: TmNNParameters = Field(description=desc.TM_NN_PARAMETERS)
    Tm_chem_correction_parameters: TmChemCorrectionParameters = Field(
        description=desc.TM_CHEM_CORRECTION_PARAMETERS
    )
    Tm_salt_correction_parameters: TmSaltCorrectionParameters = Field(
        description=desc.TM_SALT_CORRECTION_PARAMETERS
    )


class MerfishReadoutProbeTableLoad(BaseModel):
    """MERFISH readout-probe-table variant that is loaded from a precomputed file."""

    model_config = ConfigDict(extra="forbid")

    source: Literal["load"] = Field(description=desc.SOURCE)
    readout_probe_table_file: ReadoutProbeTableFile


class MerfishReadoutProbeTableGenerate(BaseModel):
    """MERFISH readout-probe-table variant: designs readout probes with the full generation and filtering pipeline."""

    model_config = ConfigDict(extra="ignore")

    source: Literal["generate"] = Field(description=desc.SOURCE)
    channels_ids: ChannelIDs = Field(json_schema_extra={"x-quick-setting": True})
    oligo_generation: MerfishReadoutProbeOligoGeneration = Field(
        description=desc.OLIGO_GENERATION, json_schema_extra={"x-collapsed": True}
    )
    property_filters: MerfishReadoutProbePropertyFilter = Field(
        description=desc.PROPERTY_FILTERS,
        json_schema_extra={"x-collapsed": True},
    )
    specificity_filters: MerfishReadoutProbeSpecificityFilter = Field(
        description=desc.SPECIFICITY_FILTERS,
        json_schema_extra={"x-collapsed": True},
    )
    probe_set_selection: MerfishReadoutProbeSetSelection = Field(
        description=desc.PROBE_SET_SELECTION,
        json_schema_extra={"x-collapsed": True},
    )
    Tm_parameters: MerfishReadoutProbesTmParameters = Field(
        description=desc.TM_PARAMETERS,
        json_schema_extra={"x-collapsed": True},
    )


# use this order so that react-jsonschema-forms in ODT-Cloud selects the first
# model as a default when no defaults are specified (as is currently the case)
MerfishReadoutProbeTable = Annotated[
    MerfishReadoutProbeTableGenerate | MerfishReadoutProbeTableLoad, Field(discriminator="source")
]


class ReadoutProbes(BaseModel):
    """MERFISH readout-probe section: barcode codebook and readout-probe sequence table."""

    model_config = ConfigDict(extra="forbid")

    codebook: MerfishCodebook = Field(description=desc.CODEBOOK)
    readout_probe_table: MerfishReadoutProbeTable = Field(description=desc.READOUT_PROBE_TABLE)


############################################
# Primers
############################################

# The forward primer supports source="load" (provide a sequence) and
# source="generate" (design one), modelled as a discriminated union on `source`
# with extra="ignore". The reverse primer only supports source="load"
# (generate_reverse_primer raises FeatureNotImplementedError).


class MerfishForwardPrimerOligoGeneration(BaseModel):
    """MERFISH forward-primer generation: fixed length, per-base sampling bias, and initial candidate pool size."""

    model_config = ConfigDict(extra="forbid")

    probe_length: OligoLength
    base_probabilities: BaseProbabilities = Field(description=desc.BASE_PROBABILITIES)
    initial_num_sequences: InitailNumSequences


class MerfishForwardPrimerPropertyFilter(BaseModel):
    """Property filters applied to MERFISH forward-primer candidates."""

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


class MerfishForwardPrimerSpecificityFilter(BaseModel):
    """Specificity filters for MERFISH forward-primer candidates against the reference and the hybridization probes."""

    model_config = ConfigDict(extra="forbid")

    specificity_blastn_filter: SpecificityBlastnFilterConfig = Field(
        description=desc.SPECIFICITY_BLASTN_FILTER,
    )
    hybridization_probes_blastn_filter: SpecificityBlastnFilterConfig = Field(
        description=desc.SPECIFICITY_BLASTN_FILTER,
    )


class MerfishForwardPrimerTmParameters(BaseModel):
    """Melting-temperature calculation settings used for MERFISH forward-primer design."""

    model_config = ConfigDict(extra="forbid")

    Tm_NN_parameters: TmNNParameters = Field(description=desc.TM_NN_PARAMETERS)
    Tm_chem_correction_parameters: TmChemCorrectionParameters = Field(
        description=desc.TM_CHEM_CORRECTION_PARAMETERS
    )
    Tm_salt_correction_parameters: TmSaltCorrectionParameters = Field(
        description=desc.TM_SALT_CORRECTION_PARAMETERS
    )


class MerfishForwardPrimerLoad(BaseModel):
    """MERFISH forward-primer variant that is loaded from a user-supplied sequence."""

    model_config = ConfigDict(extra="ignore")

    source: Literal["load"] = Field(description=desc.SOURCE)
    sequence: DRNA = Field(description=desc.SEQUENCE)


class MerfishForwardPrimerGenerate(BaseModel):
    """MERFISH forward-primer variant that is designed by the pipeline with full generation and filtering settings."""

    model_config = ConfigDict(extra="ignore")

    source: Literal["generate"] = Field(description=desc.SOURCE)
    oligo_generation: MerfishForwardPrimerOligoGeneration = Field(
        description=desc.OLIGO_GENERATION,
        json_schema_extra={"x-collapsed": True},
    )
    property_filters: MerfishForwardPrimerPropertyFilter = Field(
        description=desc.PROPERTY_FILTERS,
        json_schema_extra={"x-collapsed": True},
    )
    specificity_filters: MerfishForwardPrimerSpecificityFilter = Field(
        description=desc.SPECIFICITY_FILTERS,
        json_schema_extra={"x-collapsed": True},
    )
    Tm_parameters: MerfishForwardPrimerTmParameters = Field(
        description=desc.TM_PARAMETERS,
        json_schema_extra={"x-collapsed": True},
    )


# use this order so that react-jsonschema-forms in ODT-Cloud selects the first
# model as a default when no defaults are specified (as is currently the case)
MerfishForwardPrimer = Annotated[
    MerfishForwardPrimerGenerate | MerfishForwardPrimerLoad, Field(discriminator="source")
]


class MerfishReversePrimer(BaseModel):
    """MERFISH reverse primer; only supports loading a user-supplied sequence (generation is not implemented)."""

    model_config = ConfigDict(extra="forbid")

    source: Literal["load"] = Field(description=desc.SOURCE)
    sequence: DRNA = Field(description=desc.SEQUENCE)


class Primers(BaseModel):
    """Forward and reverse MERFISH primer sequences used to amplify the probe library."""

    model_config = ConfigDict(extra="forbid")

    forward_primer: MerfishForwardPrimer = Field(description=desc.FORWARD_PRIMER)
    reverse_primer: MerfishReversePrimer = Field(description=desc.REVERSE_PRIMER)


############################################
# Top level
############################################


# The front end builds its form from this, so `general` stays out of it.
class MerfishProbeDesignerConfigBase(BaseModel):
    """MERFISH configuration subset consumed by the frontend form (no runtime ``general`` section)."""

    model_config = ConfigDict(extra="forbid")

    schema_version: Literal[2]
    target_probes: TargetProbes
    readout_probes: ReadoutProbes
    primers: Primers


class MerfishProbeDesignerConfig(MerfishProbeDesignerConfigBase):
    """Full MERFISH pipeline configuration, including runtime, metadata, and required input files."""

    general: General
    metadata: ProtocolMetadata
    required_parameters: RequiredParameters
