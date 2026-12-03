############################################
# Imports
############################################

from typing import Literal

from pydantic import BaseModel, ConfigDict, Field, model_validator
from typing_extensions import Self

import oligo_designer_toolsuite.config._parameter_descriptions as desc
from oligo_designer_toolsuite.config._general import (
    General,
    ProtocolMetadata,
    RequiredParameters,
    TmChemCorrectionParameters,
    TmNNParameters,
    TmSaltCorrectionParameters,
)
from oligo_designer_toolsuite.config._oligo_efficiency_filter import (
    GCContentScoreNormalized,
    IsoformConsensusScore,
    TargetedExonsScore,
    TmScoreNormalized,
    UniformDistanceScore,
)
from oligo_designer_toolsuite.config._oligo_property_filters import (
    GCContentFilterConfig,
    HardMaskedFilterConfig,
    HomopolymericRunsFilterConfig,
    IsoformConsensusFilterConfig,
    ProhibitedSequencesFilterConfig,
    SecondaryStructureFilterConfig,
    SelfComplementarityFilterConfig,
    SoftMaskedFilterConfig,
    TargetedExonsFilterConfig,
    TmFilterConfig,
)
from oligo_designer_toolsuite.config._oligo_selection import (
    IndependentSetSelection,
)
from oligo_designer_toolsuite.config._oligo_specificity_filters import (
    CrossHybridizationBlastnFilterConfig,
    ReadLengthBiasFilterConfig,
    SpecificityBlastnFilterConfig,
    VariantFilterConfig,
)
from oligo_designer_toolsuite.config._parameter_types import (
    OligoLengthMax,
    OligoLengthMin,
    OligoSplitRegion,
)

############################################
# Target probe
############################################


class TargetProbeOligoGeneration(BaseModel):
    """Candidate target-probe generation settings: allowed probe length range and split-region handling."""

    model_config = ConfigDict(extra="forbid")

    probe_length_min: OligoLengthMin = Field(json_schema_extra={"x-quick-setting": True})
    probe_length_max: OligoLengthMax = Field(json_schema_extra={"x-quick-setting": True})
    probe_split_region: OligoSplitRegion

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
    """Property filters applied to Oligo-Seq target probes before specificity checks."""

    model_config = ConfigDict(extra="forbid")

    isoform_consensus_filter: IsoformConsensusFilterConfig = Field(description=desc.ISOFORM_CONSENSUS_FILTER)
    targeted_exons_filter: TargetedExonsFilterConfig = Field(description=desc.TARGETED_EXONS_FILTER)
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
    prohibited_sequences_filter: ProhibitedSequencesFilterConfig = Field(
        description=desc.PROHIBITED_SEQUENCES_FILTER
    )
    self_complementarity_filter: SelfComplementarityFilterConfig = Field(
        description=desc.SELF_COMPLEMENTARITY_FILTER
    )
    Tm_filter: TmFilterConfig = Field(description=desc.TM_FILTER)
    secondary_structure_filter: SecondaryStructureFilterConfig = Field(
        description=desc.SECONDARY_STRUCTURE_FILTER
    )


# Split from TargetProbeSpecificityFilter so frontends can drop variant_filter.
class TargetProbeSpecificityFilterBase(BaseModel):
    """Specificity filters shared across Oligo-Seq frontends (read-length bias, BLASTN, cross-hybridization)."""

    model_config = ConfigDict(extra="forbid")

    read_length_bias_filter: ReadLengthBiasFilterConfig = Field(description=desc.READ_LENGTH_BIAS_FILTER)
    specificity_blastn_filter: SpecificityBlastnFilterConfig = Field(
        description=desc.SPECIFICITY_BLASTN_FILTER
    )
    cross_hybridization_blastn_filter: CrossHybridizationBlastnFilterConfig = Field(
        description=desc.CROSS_HYBRIDIZATION_BLASTN_FILTER
    )


class TargetProbeSpecificityFilter(TargetProbeSpecificityFilterBase):
    """Full specificity-filter set for the Oligo-Seq target probes, adding the VCF-based variant filter."""

    variant_filter: VariantFilterConfig = Field(description=desc.VARIANT_FILTER)


class TargetProbeProbeSetSelection(BaseModel):
    """Probe-set selection strategy and per-score weights for Oligo-Seq target probes."""

    model_config = ConfigDict(extra="forbid")

    independent_set_selection: IndependentSetSelection = Field(description=desc.INDEPENDENT_SET_SELECTION)
    uniform_distance_score: UniformDistanceScore = Field(description=desc.UNIFORM_DISTANCE_SCORE)
    isoform_consensus_score: IsoformConsensusScore = Field(description=desc.ISOFORM_CONSENSUS_SCORE)
    targeted_exons_score: TargetedExonsScore = Field(description=desc.TARGETED_EXONS_SCORE)
    GC_content_score: GCContentScoreNormalized = Field(description=desc.GC_CONTENT_SCORE)
    Tm_score: TmScoreNormalized = Field(description=desc.TM_SCORE)


class TargetProbeTmParameters(BaseModel):
    """Melting-temperature calculation settings used for the Oligo-Seq target probes."""

    model_config = ConfigDict(extra="forbid")

    Tm_NN_parameters: TmNNParameters = Field(description=desc.TM_NN_PARAMETERS)
    Tm_chem_correction_parameters: TmChemCorrectionParameters = Field(
        description=desc.TM_CHEM_CORRECTION_PARAMETERS
    )
    Tm_salt_correction_parameters: TmSaltCorrectionParameters = Field(
        description=desc.TM_SALT_CORRECTION_PARAMETERS
    )


class TargetProbes(BaseModel):
    """Top-level Oligo-Seq target-probe section: oligo generation, filters, selection, and Tm settings."""

    model_config = ConfigDict(extra="forbid")

    oligo_generation: TargetProbeOligoGeneration = Field(description=desc.OLIGO_GENERATION)
    property_filters: TargetProbePropertyFilter = Field(description=desc.PROPERTY_FILTERS)
    specificity_filters: TargetProbeSpecificityFilter = Field(description=desc.SPECIFICITY_FILTERS)
    probe_set_selection: TargetProbeProbeSetSelection = Field(description=desc.PROBE_SET_SELECTION)
    Tm_parameters: TargetProbeTmParameters = Field(description=desc.TM_PARAMETERS)


############################################
# Top level
############################################


# The front end builds its form from this, so `general` stays out of it.
class OligoSeqProbeDesignerConfigBase(BaseModel):
    """Oligo-Seq configuration subset consumed by the frontend form (no runtime ``general`` section)."""

    model_config = ConfigDict(extra="forbid")

    schema_version: Literal[2]
    target_probes: TargetProbes


class OligoSeqProbeDesignerConfig(OligoSeqProbeDesignerConfigBase):
    """Full Oligo-Seq pipeline configuration, including runtime, metadata, and required input files."""

    general: General
    metadata: ProtocolMetadata
    required_parameters: RequiredParameters
