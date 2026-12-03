############################################
# Imports
############################################

from typing import Annotated, Literal

from pydantic import (
    BaseModel,
    ConfigDict,
    Field,
)

import oligo_designer_toolsuite.config._parameter_descriptions as desc
from oligo_designer_toolsuite.config._general import (
    General,
    ProtocolMetadata,
    RequiredParameters,
    TmChemCorrectionParameters,
    TmNNParameters,
    TmSaltCorrectionParameters,
)
from oligo_designer_toolsuite.config._oligo_efficiency_filter import IsoformConsensusScore
from oligo_designer_toolsuite.config._oligo_property_filters import (
    GCContentFilterConfig,
    HardMaskedFilterConfig,
    HomopolymericRunsFilterConfig,
    IsoformConsensusFilterConfig,
    SecondaryStructureFilterConfig,
    SoftMaskedFilterConfig,
    TmFilterConfig,
)
from oligo_designer_toolsuite.config._oligo_selection import IndependentSetSelection
from oligo_designer_toolsuite.config._oligo_specificity_filters import (
    CrossHybridizationBlastnFilterConfig,
    SpecificityBlastnSeedregionSiteFilterConfig,
)
from oligo_designer_toolsuite.config._parameter_types import (
    DRNA,
    CodebookFile,
    GapSequenceLength,
    InitiatorTableFile,
    LOligoSequenceLength,
    ROligoSequenceLength,
)

############################################
# Target probe
############################################


class TargetProbeOligoGeneration(BaseModel):
    """HCR target-probe generation settings: the two target-binding arm lengths and the inter-arm gap."""

    model_config = ConfigDict(extra="forbid")

    L_probe_sequence_length: LOligoSequenceLength = Field(json_schema_extra={"x-quick-setting": True})
    gap_sequence_length: GapSequenceLength = Field(json_schema_extra={"x-quick-setting": True})
    R_probe_sequence_length: ROligoSequenceLength = Field(json_schema_extra={"x-quick-setting": True})


class TargetProbePropertyFilter(BaseModel):
    """Property filters applied to HCR target probes before specificity checks."""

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
    """Specificity filters for HCR target probes, with the seed-region-aware BLASTN variant for junctions."""

    model_config = ConfigDict(extra="forbid")

    specificity_blastn_filter: SpecificityBlastnSeedregionSiteFilterConfig = Field(
        description=desc.SPECIFICITY_BLASTN_FILTER
    )
    cross_hybridization_blastn_filter: CrossHybridizationBlastnFilterConfig = Field(
        description=desc.CROSS_HYBRIDIZATION_BLASTN_FILTER
    )


class TargetProbeProbeSetSelection(BaseModel):
    """Probe-set selection strategy and scoring weights for HCR target probes."""

    model_config = ConfigDict(extra="forbid")

    independent_set_selection: IndependentSetSelection = Field(description=desc.INDEPENDENT_SET_SELECTION)
    isoform_consensus_score: IsoformConsensusScore = Field(description=desc.ISOFORM_CONSENSUS_SCORE)


class TargetProbeTmParameters(BaseModel):
    """Melting-temperature calculation settings used for the HCR target probes."""

    model_config = ConfigDict(extra="forbid")

    Tm_NN_parameters: TmNNParameters = Field(description=desc.TM_NN_PARAMETERS)
    Tm_chem_correction_parameters: TmChemCorrectionParameters = Field(
        description=desc.TM_CHEM_CORRECTION_PARAMETERS
    )
    Tm_salt_correction_parameters: TmSaltCorrectionParameters = Field(
        description=desc.TM_SALT_CORRECTION_PARAMETERS
    )


class TargetProbes(BaseModel):
    """Top-level HCR target-probe section: oligo generation, filters, selection, and Tm settings."""

    model_config = ConfigDict(extra="forbid")

    oligo_generation: TargetProbeOligoGeneration = Field(description=desc.OLIGO_GENERATION)
    property_filters: TargetProbePropertyFilter = Field(description=desc.PROPERTY_FILTERS)
    specificity_filters: TargetProbeSpecificityFilter = Field(description=desc.SPECIFICITY_FILTERS)
    probe_set_selection: TargetProbeProbeSetSelection = Field(description=desc.PROBE_SET_SELECTION)
    Tm_parameters: TargetProbeTmParameters = Field(description=desc.TM_PARAMETERS)


############################################
# Initiator probes
############################################


class HcrCodebookLoad(BaseModel):
    """Codebook variant that is loaded from a precomputed file instead of generated by the pipeline."""

    model_config = ConfigDict(extra="forbid")

    source: Literal["load"] = Field(description=desc.SOURCE)
    codebook_file: CodebookFile


class HcrCodebookGenerate(BaseModel):
    """Codebook variant that is generated by the pipeline (no additional parameters required for HCR)."""

    model_config = ConfigDict(extra="ignore")

    source: Literal["generate"] = Field(description=desc.SOURCE)


HcrCodebook = Annotated[HcrCodebookLoad | HcrCodebookGenerate, Field(discriminator="source")]


class HcrInitiatorTableLoad(BaseModel):
    """Initiator-table variant that is loaded from a precomputed file instead of generated by the pipeline."""

    model_config = ConfigDict(extra="forbid")

    source: Literal["load"] = Field(description=desc.SOURCE)
    initiator_table_file: InitiatorTableFile


class HcrInitiatorTableGenerate(BaseModel):
    """Initiator-table variant that is generated by the pipeline (no additional parameters)."""

    model_config = ConfigDict(extra="ignore")

    source: Literal["generate"] = Field(description=desc.SOURCE)


HcrInitiatorTable = Annotated[
    HcrInitiatorTableLoad | HcrInitiatorTableGenerate, Field(discriminator="source")
]


class InitiatorProbes(BaseModel):
    """HCR initiator-probe section: codebook assigning initiators to targets and the initiator sequence table."""

    model_config = ConfigDict(extra="forbid")

    codebook: HcrCodebook = Field(description=desc.CODEBOOK)
    initiator_table: HcrInitiatorTable = Field(description=desc.INITIATOR_TABLE)


############################################
# Hybridization probes
############################################


class HybridizationProbes(BaseModel):
    """HCR hybridization-probe assembly settings (currently only the linker between target binding and initiator)."""

    model_config = ConfigDict(extra="forbid")

    linker_sequence: DRNA = Field(description=desc.LINKER_SEQUENCE)


############################################
# Top level
############################################


# The front end builds its form from this, so `general` stays out of it.
class HcrProbeDesignerConfigBase(BaseModel):
    """HCR configuration subset consumed by the frontend form (no runtime ``general`` section)."""

    model_config = ConfigDict(extra="forbid")

    schema_version: Literal[2]
    target_probes: TargetProbes
    initiator_probes: InitiatorProbes
    hybridization_probes: HybridizationProbes


class HcrProbeDesignerConfig(HcrProbeDesignerConfigBase):
    """Full HCR pipeline configuration, including runtime, metadata, and required input files."""

    general: General
    metadata: ProtocolMetadata
    required_parameters: RequiredParameters
