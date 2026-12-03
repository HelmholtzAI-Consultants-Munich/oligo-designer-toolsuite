############################################
# Imports
############################################

from typing import Annotated, Literal

from pydantic import (
    BaseModel,
    ConfigDict,
    Field,
    NonNegativeInt,
    PositiveInt,
    model_serializer,
    model_validator,
)
from typing_extensions import Self

import oligo_designer_toolsuite.config._parameter_descriptions as desc
from oligo_designer_toolsuite.config._parameter_types import (
    DRNA,
    Fraction,
    GCContentMax,
    GCContentMin,
    TmMax,
    TmMin,
)

############################################
# Pydantic Models
############################################


class HardMaskedFilterConfig(BaseModel):
    model_config = ConfigDict(extra="forbid")
    enabled: bool = Field(description=desc.ENABLED)


class SoftMaskedFilterConfig(BaseModel):
    model_config = ConfigDict(extra="forbid")
    enabled: bool = Field(description=desc.ENABLED)


class IsoformConsensusFilterEnabled(BaseModel):
    model_config = ConfigDict(extra="forbid")
    enabled: Literal[True] = Field(description=desc.ENABLED)
    isoform_consensus: Annotated[float, Field(description=desc.ISOFORM_CONSENSUS, ge=0, le=100)]


class IsoformConsensusFilterDisabled(BaseModel):
    model_config = ConfigDict(extra="ignore")
    enabled: Literal[False] = Field(description=desc.ENABLED)


IsoformConsensusFilterConfig = Annotated[
    IsoformConsensusFilterEnabled | IsoformConsensusFilterDisabled, Field(discriminator="enabled")
]


class TargetedExonsFilterEnabled(BaseModel):
    model_config = ConfigDict(extra="forbid")
    enabled: Literal[True] = Field(description=desc.ENABLED)
    targeted_exons: list[str] = Field(description=desc.TARGETED_EXONS)


class TargetedExonsFilterDisabled(BaseModel):
    model_config = ConfigDict(extra="ignore")
    enabled: Literal[False] = Field(description=desc.ENABLED)


TargetedExonsFilterConfig = Annotated[
    TargetedExonsFilterEnabled | TargetedExonsFilterDisabled, Field(discriminator="enabled")
]


class HomopolymericRunThreshold(BaseModel):
    model_config = ConfigDict(extra="forbid")
    A: PositiveInt | None = Field(default=None)
    T: PositiveInt | None = Field(default=None)
    C: PositiveInt | None = Field(default=None)
    G: PositiveInt | None = Field(default=None)

    @model_serializer
    def serialize(self) -> dict:
        return {key: value for key, value in self.__dict__.items() if value is not None}


class HomopolymericRunsFilterEnabled(BaseModel):
    model_config = ConfigDict(extra="forbid")
    enabled: Literal[True] = Field(description=desc.ENABLED)
    homopolymeric_base_n: Annotated[HomopolymericRunThreshold, Field(description=desc.HOMOPOLYMERIC_BASE_N)]


class HomopolymericRunsFilterDisabled(BaseModel):
    model_config = ConfigDict(extra="ignore")
    enabled: Literal[False] = Field(description=desc.ENABLED)


HomopolymericRunsFilterConfig = Annotated[
    HomopolymericRunsFilterEnabled | HomopolymericRunsFilterDisabled, Field(discriminator="enabled")
]


class GCContentFilterEnabled(BaseModel):
    model_config = ConfigDict(extra="forbid")
    enabled: Literal[True] = Field(description=desc.ENABLED)
    GC_content_min: GCContentMin
    GC_content_max: GCContentMax

    @model_validator(mode="after")
    def _check_min_max(self) -> Self:
        if self.GC_content_min > self.GC_content_max:
            raise ValueError(
                f"'GC_content_min' ({self.GC_content_min}) must be <= 'GC_content_max' ({self.GC_content_max})"
            )
        return self


class GCContentFilterDisabled(BaseModel):
    model_config = ConfigDict(extra="ignore")
    enabled: Literal[False] = Field(description=desc.ENABLED)


GCContentFilterConfig = Annotated[
    GCContentFilterEnabled | GCContentFilterDisabled, Field(discriminator="enabled")
]


class ProhibitedSequencesFilterEnabled(BaseModel):
    model_config = ConfigDict(extra="forbid")
    enabled: Literal[True] = Field(description=desc.ENABLED)
    prohibited_sequences: Annotated[list[DRNA], Field(description=desc.PROHIBITED_SEQUENCES)]
    kmer_abundance_threshold: Annotated[
        dict[PositiveInt, Fraction],
        Field(description=desc.KMER_ABUNDANCE_THRESHOLD),
    ]


class ProhibitedSequencesFilterDisabled(BaseModel):
    model_config = ConfigDict(extra="ignore")
    enabled: Literal[False] = Field(description=desc.ENABLED)


ProhibitedSequencesFilterConfig = Annotated[
    ProhibitedSequencesFilterEnabled | ProhibitedSequencesFilterDisabled, Field(discriminator="enabled")
]


class SelfComplementarityFilterEnabled(BaseModel):
    model_config = ConfigDict(extra="forbid")
    enabled: Literal[True] = Field(description=desc.ENABLED)
    max_len_selfcomplement: Annotated[NonNegativeInt, Field(description=desc.MAX_LEN_SELFCOMPLEMENT)]


class SelfComplementarityFilterDisabled(BaseModel):
    model_config = ConfigDict(extra="ignore")
    enabled: Literal[False] = Field(description=desc.ENABLED)


SelfComplementarityFilterConfig = Annotated[
    SelfComplementarityFilterEnabled | SelfComplementarityFilterDisabled, Field(discriminator="enabled")
]


class TmFilterEnabled(BaseModel):
    model_config = ConfigDict(extra="forbid")
    enabled: Literal[True] = Field(description=desc.ENABLED)
    Tm_min: TmMin
    Tm_max: TmMax

    @model_validator(mode="after")
    def _check_min_max(self) -> Self:
        if self.Tm_min > self.Tm_max:
            raise ValueError(f"'Tm_min' ({self.Tm_min}) must be <= 'Tm_max' ({self.Tm_max})")
        return self


class TmFilterDisabled(BaseModel):
    model_config = ConfigDict(extra="ignore")
    enabled: Literal[False] = Field(description=desc.ENABLED)


TmFilterConfig = Annotated[TmFilterEnabled | TmFilterDisabled, Field(discriminator="enabled")]


class GCClampFilterEnabled(BaseModel):
    model_config = ConfigDict(extra="forbid")
    enabled: Literal[True] = Field(description=desc.ENABLED)
    number_GC_GCclamp: Annotated[PositiveInt, Field(description=desc.NUMBER_GC_GCCLAMP)]
    number_three_prime_base_GCclamp: Annotated[
        PositiveInt, Field(description=desc.NUMBER_THREE_PRIME_BASE_GCCLAMP)
    ]


class GCClampFilterDisabled(BaseModel):
    model_config = ConfigDict(extra="ignore")
    enabled: Literal[False] = Field(description=desc.ENABLED)


GCClampFilterConfig = Annotated[GCClampFilterEnabled | GCClampFilterDisabled, Field(discriminator="enabled")]


class ComplementReversePrimerFilterEnabled(BaseModel):
    model_config = ConfigDict(extra="forbid")
    enabled: Literal[True] = Field(description=desc.ENABLED)
    max_len_complement: Annotated[NonNegativeInt, Field(description=desc.MAX_LEN_COMPLEMENT)]


class ComplementReversePrimerFilterDisabled(BaseModel):
    model_config = ConfigDict(extra="ignore")
    enabled: Literal[False] = Field(description=desc.ENABLED)


ComplementReversePrimerFilterConfig = Annotated[
    ComplementReversePrimerFilterEnabled | ComplementReversePrimerFilterDisabled,
    Field(discriminator="enabled"),
]


class SecondaryStructureFilterEnabled(BaseModel):
    model_config = ConfigDict(extra="forbid")
    enabled: Literal[True] = Field(description=desc.ENABLED)
    folding_temperature: PositiveInt = Field(description=desc.FOLDING_TEMPERATURE)
    thr_delta_G: float = Field(description=desc.THRESHOLD_DELTA_G)


class SecondaryStructureFilterDisabled(BaseModel):
    model_config = ConfigDict(extra="ignore")
    enabled: Literal[False] = Field(description=desc.ENABLED)


SecondaryStructureFilterConfig = Annotated[
    SecondaryStructureFilterEnabled | SecondaryStructureFilterDisabled, Field(discriminator="enabled")
]
