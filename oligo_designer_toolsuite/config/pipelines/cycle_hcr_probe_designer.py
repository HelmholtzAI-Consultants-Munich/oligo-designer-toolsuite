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
from oligo_designer_toolsuite.config._oligo_efficiency_filter import IsoformConsensusScore, TmScore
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
    LOligoSequenceLength,
    ReadoutProbeTableFile,
    ROligoSequenceLength,
)

############################################
# Target Probes
############################################


class TargetProbeOligoGeneration(BaseModel):
    """CycleHCR target-probe generation: lengths of the left/right target-binding halves and the inter-arm gap."""

    model_config = ConfigDict(extra="forbid")

    L_probe_sequence_length: LOligoSequenceLength = Field(json_schema_extra={"x-quick-setting": True})
    gap_sequence_length: GapSequenceLength = Field(json_schema_extra={"x-quick-setting": True})
    R_probe_sequence_length: ROligoSequenceLength = Field(json_schema_extra={"x-quick-setting": True})


class TargetProbePropertyFilter(BaseModel):
    """Property filters applied to CycleHCR target probes before specificity checks."""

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
    """Specificity filters for CycleHCR target probes, with the seed-region-aware BLASTN variant for junctions."""

    model_config = ConfigDict(extra="forbid")

    specificity_blastn_filter: SpecificityBlastnSeedregionSiteFilterConfig = Field(
        description=desc.SPECIFICITY_BLASTN_FILTER
    )
    cross_hybridization_blastn_filter: CrossHybridizationBlastnFilterConfig = Field(
        description=desc.CROSS_HYBRIDIZATION_BLASTN_FILTER
    )


class TargetProbeProbeSetSelection(BaseModel):
    """Probe-set selection strategy and scoring weights for CycleHCR target probes."""

    model_config = ConfigDict(extra="forbid")

    independent_set_selection: IndependentSetSelection = Field(description=desc.INDEPENDENT_SET_SELECTION)
    isoform_consensus_score: IsoformConsensusScore = Field(description=desc.ISOFORM_CONSENSUS)
    Tm_score: TmScore = Field(description=desc.TM_SCORE)


class TargetProbeTmParameters(BaseModel):
    """Melting-temperature calculation settings used for the CycleHCR target probes."""

    model_config = ConfigDict(extra="forbid")

    Tm_NN_parameters: TmNNParameters = Field(description=desc.TM_NN_PARAMETERS)
    Tm_chem_correction_parameters: TmChemCorrectionParameters = Field(
        description=desc.TM_CHEM_CORRECTION_PARAMETERS
    )
    Tm_salt_correction_parameters: TmSaltCorrectionParameters = Field(
        description=desc.TM_SALT_CORRECTION_PARAMETERS
    )


class TargetProbes(BaseModel):
    """Top-level CycleHCR target-probe section: oligo generation, filters, selection, and Tm settings."""

    model_config = ConfigDict(extra="forbid")

    oligo_generation: TargetProbeOligoGeneration = Field(description=desc.OLIGO_GENERATION)
    property_filters: TargetProbePropertyFilter = Field(description=desc.PROPERTY_FILTERS)
    specificity_filters: TargetProbeSpecificityFilter = Field(description=desc.SPECIFICITY_FILTERS)
    probe_set_selection: TargetProbeProbeSetSelection = Field(description=desc.PROBE_SET_SELECTION)
    Tm_parameters: TargetProbeTmParameters = Field(description=desc.TM_PARAMETERS)


############################################
# Readout probes
############################################

# The codebook supports both source="load" and source="generate" for CycleHCR. `extra="ignore"`
# lets the shipped YAML carry both `file` and `min_hamming_distance` under `codebook`.
# The readout probe table only supports source="load" (generate_readout_probe_table raises
# FeatureNotImplementedError), so `source` is modelled as Literal["load"] to reject "generate".


class CycleHcrCodebookLoad(BaseModel):
    """Codebook variant that is loaded from a precomputed file for CycleHCR."""

    model_config = ConfigDict(extra="ignore")

    source: Literal["load"] = Field(description=desc.SOURCE)
    codebook_file: CodebookFile


class CycleHcrCodebookGenerate(BaseModel):
    """Codebook variant that is generated by the CycleHCR pipeline (no extra parameters required)."""

    model_config = ConfigDict(extra="ignore")

    source: Literal["generate"] = Field(description=desc.SOURCE)


CycleHcrCodebook = Annotated[CycleHcrCodebookLoad | CycleHcrCodebookGenerate, Field(discriminator="source")]


class CycleHcrReadoutProbeTableLoad(BaseModel):
    """Readout-probe-table variant that is loaded from a precomputed file. The only supported source for CycleHCR."""

    model_config = ConfigDict(extra="forbid")

    source: Literal["load"] = Field(description=desc.SOURCE)
    readout_probe_table_file: ReadoutProbeTableFile


class CycleHcrReadoutProbeTableGenerate(BaseModel):
    """Placeholder generate-variant; present for schema symmetry but not implemented for CycleHCR."""

    model_config = ConfigDict(extra="ignore")

    source: Literal["generate"] = Field(description=desc.SOURCE)


CycleHcrReadoutProbeTable = Annotated[
    CycleHcrReadoutProbeTableLoad | CycleHcrReadoutProbeTableGenerate, Field(discriminator="source")
]


class ReadoutProbes(BaseModel):
    """CycleHCR readout-probe section: barcode codebook and the readout-probe sequence table."""

    model_config = ConfigDict(extra="forbid")

    codebook: CycleHcrCodebook = Field(description=desc.CODEBOOK)
    readout_probe_table: CycleHcrReadoutProbeTable = Field(description=desc.READOUT_PROBE_TABLE)


############################################
# Primers
############################################

# Primer generation is not implemented (generate_forward_primer/generate_reverse_primer raise
# FeatureNotImplementedError), so `source` is modelled as Literal["load"] to reject "generate".


class CycleHcrPrimer(BaseModel):
    """CycleHCR primer entry: user-supplied sequence (generation is not implemented)."""

    model_config = ConfigDict(extra="forbid")

    source: Literal["load"] = Field(description=desc.SOURCE)
    sequence: DRNA = Field(description=desc.SEQUENCE)


class Primers(BaseModel):
    """Forward and reverse CycleHCR primer sequences used to amplify the probe library."""

    model_config = ConfigDict(extra="forbid")

    forward_primer: CycleHcrPrimer = Field(description=desc.FORWARD_PRIMER)
    reverse_primer: CycleHcrPrimer = Field(description=desc.REVERSE_PRIMER)


############################################
# Hybridization probes
############################################


class HybridizationProbes(BaseModel):
    """CycleHCR hybridization-probe assembly settings (currently only the inter-part linker sequence)."""

    model_config = ConfigDict(extra="forbid")

    linker_sequence: DRNA = Field(description=desc.LINKER_SEQUENCE)


############################################
# Top level
############################################


# The front end builds its form from this, so `general` stays out of it.
class CycleHcrProbeDesignerConfigBase(BaseModel):
    """CycleHCR configuration subset consumed by the frontend form (no runtime ``general`` section)."""

    model_config = ConfigDict(extra="forbid")

    schema_version: Literal[2]
    target_probes: TargetProbes
    readout_probes: ReadoutProbes
    primers: Primers
    hybridization_probes: HybridizationProbes


class CycleHcrProbeDesignerConfig(CycleHcrProbeDesignerConfigBase):
    """Full CycleHCR pipeline configuration, including runtime, metadata, and required input files."""

    general: General
    metadata: ProtocolMetadata
    required_parameters: RequiredParameters
