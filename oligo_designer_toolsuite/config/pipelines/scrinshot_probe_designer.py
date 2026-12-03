from typing import Literal

from pydantic import (
    BaseModel,
    ConfigDict,
    Field,
    model_validator,
)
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
    TmScoreNormalized,
)
from oligo_designer_toolsuite.config._oligo_property_filters import (
    GCContentFilterConfig,
    HardMaskedFilterConfig,
    HomopolymericRunsFilterConfig,
    IsoformConsensusFilterConfig,
    SoftMaskedFilterConfig,
    TmFilterConfig,
)
from oligo_designer_toolsuite.config._oligo_selection import IndependentSetSelection
from oligo_designer_toolsuite.config._oligo_specificity_filters import (
    CrossHybridizationBlastnFilterConfig,
    SpecificityBlastnSeedregionSiteFilterConfig,
)
from oligo_designer_toolsuite.config._parameter_types import (
    ArmLengthMin,
    MinThymins,
    OligoLengthMax,
    OligoLengthMin,
    TmDifMax,
    TmMax,
    TmMin,
    TmOpt,
    UDistance,
)

############################################
# Target probe
############################################


class TargetProbeOligoGeneration(BaseModel):
    """SCRINSHOT padlock target-probe generation: the allowed probe length range (both arms combined)."""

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


class PadlockArmsProperties(BaseModel):
    """Per-arm constraints for the two target-binding arms of a SCRINSHOT padlock probe (length and Tm window)."""

    model_config = ConfigDict(extra="forbid")

    arm_length_min: ArmLengthMin
    arm_Tm_dif_max: TmDifMax
    arm_Tm_min: TmMin
    arm_Tm_max: TmMax

    @model_validator(mode="after")
    def _check_min_max(self) -> Self:
        """
        Ensure ``arm_Tm_min <= arm_Tm_max`` for the padlock arm Tm window.

        :return: Self, unchanged, to continue Pydantic validation.
        :rtype: Self
        :raises ValueError: If ``arm_Tm_min`` exceeds ``arm_Tm_max``.
        """
        if self.arm_Tm_min > self.arm_Tm_max:
            raise ValueError(
                f"'padlock_arm_Tm_min' ({self.arm_Tm_min}) must be <= 'padlock_arm_Tm_max' ({self.arm_Tm_max})"
            )
        return self


class TargetProbePropertyFilter(BaseModel):
    """Property filters applied to SCRINSHOT target probes before specificity checks."""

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


class TargetProbeSpecificityFilter(BaseModel):
    """Specificity filters for SCRINSHOT target probes, with a junction-aware BLASTN around the ligation site."""

    model_config = ConfigDict(extra="forbid")

    specificity_blastn_filter: SpecificityBlastnSeedregionSiteFilterConfig = Field(
        description=desc.SPECIFICITY_BLASTN_FILTER
    )
    cross_hybridization_blastn_filter: CrossHybridizationBlastnFilterConfig = Field(
        description=desc.CROSS_HYBRIDIZATION_BLASTN_FILTER
    )


class TargetProbeProbeSetSelection(BaseModel):
    """Probe-set selection strategy and scoring weights for SCRINSHOT target probes."""

    model_config = ConfigDict(extra="forbid")

    independent_set_selection: IndependentSetSelection = Field(description=desc.INDEPENDENT_SET_SELECTION)
    isoform_consensus_score: IsoformConsensusScore = Field(description=desc.ISOFORM_CONSENSUS_SCORE)
    GC_content_score: GCContentScoreNormalized = Field(description=desc.GC_CONTENT_SCORE)
    Tm_score: TmScoreNormalized = Field(description=desc.TM_SCORE)


class TargetProbeTmParameters(BaseModel):
    """Melting-temperature calculation settings used for the SCRINSHOT target probes."""

    model_config = ConfigDict(extra="forbid")

    Tm_NN_parameters: TmNNParameters = Field(description=desc.TM_NN_PARAMETERS)
    Tm_chem_correction_parameters: TmChemCorrectionParameters = Field(
        description=desc.TM_CHEM_CORRECTION_PARAMETERS
    )
    Tm_salt_correction_parameters: TmSaltCorrectionParameters = Field(
        description=desc.TM_SALT_CORRECTION_PARAMETERS
    )


class TargetProbes(BaseModel):
    """Top-level SCRINSHOT target-probe section: generation, padlock arm constraints, filters, selection, Tm."""

    model_config = ConfigDict(extra="forbid")

    oligo_generation: TargetProbeOligoGeneration = Field(description=desc.OLIGO_GENERATION)
    padlock_arms_properties: PadlockArmsProperties = Field(description=desc.PADLOCK_ARMS_PROPERTIES)
    property_filters: TargetProbePropertyFilter = Field(description=desc.PROPERTY_FILTERS)
    specificity_filters: TargetProbeSpecificityFilter = Field(description=desc.SPECIFICITY_FILTERS)
    probe_set_selection: TargetProbeProbeSetSelection = Field(description=desc.PROBE_SET_SELECTION)
    Tm_parameters: TargetProbeTmParameters = Field(description=desc.TM_PARAMETERS)


############################################
# Detection oligo
############################################


class DetectionOligoOligoGeneration(BaseModel):
    """SCRINSHOT detection-oligo generation: length range, thymine content and U-substitution spacing."""

    model_config = ConfigDict(extra="forbid")

    min_thymines: MinThymins = Field(json_schema_extra={"x-quick-setting": True})
    oligo_length_min: OligoLengthMin = Field(json_schema_extra={"x-quick-setting": True})
    oligo_length_max: OligoLengthMax = Field(json_schema_extra={"x-quick-setting": True})
    U_distance: UDistance = Field(json_schema_extra={"x-quick-setting": True})
    Tm_opt: TmOpt

    @model_validator(mode="after")
    def _check_min_max(self) -> Self:
        """
        Ensure ``oligo_length_min <= oligo_length_max`` for the detection oligo.

        :return: Self, unchanged, to continue Pydantic validation.
        :rtype: Self
        :raises ValueError: If ``oligo_length_min`` exceeds ``oligo_length_max``.
        """
        if self.oligo_length_min > self.oligo_length_max:
            raise ValueError(
                f"'oligo_length_min' ({self.oligo_length_min}) must be <= 'oligo_length_max' ({self.oligo_length_max})"
            )
        return self


class DetectionOligoTmParameters(BaseModel):
    """Melting-temperature calculation settings used for SCRINSHOT detection oligos."""

    model_config = ConfigDict(extra="forbid")

    Tm_NN_parameters: TmNNParameters = Field(description=desc.TM_NN_PARAMETERS)
    Tm_chem_correction_parameters: TmChemCorrectionParameters = Field(
        description=desc.TM_CHEM_CORRECTION_PARAMETERS
    )
    Tm_salt_correction_parameters: TmSaltCorrectionParameters = Field(
        description=desc.TM_SALT_CORRECTION_PARAMETERS
    )


class DetectionOligo(BaseModel):
    """Top-level SCRINSHOT detection-oligo section: oligo generation and Tm settings."""

    model_config = ConfigDict(extra="forbid")

    oligo_generation: DetectionOligoOligoGeneration = Field(description=desc.OLIGO_GENERATION)
    Tm_parameters: DetectionOligoTmParameters = Field(description=desc.TM_PARAMETERS)


############################################
# Top level
############################################


# The front end builds its form from this, so `general` stays out of it.
class ScrinshotProbeDesignerConfigBase(BaseModel):
    """SCRINSHOT configuration subset consumed by the frontend form (no runtime ``general`` section)."""

    model_config = ConfigDict(extra="forbid")

    schema_version: Literal[2]
    target_probes: TargetProbes
    detection_oligo: DetectionOligo


class ScrinshotProbeDesignerConfig(ScrinshotProbeDesignerConfigBase):
    """Full SCRINSHOT pipeline configuration, including runtime, metadata, and required input files."""

    general: General
    metadata: ProtocolMetadata
    required_parameters: RequiredParameters
