############################################
# Imports
############################################

from pydantic import BaseModel, ConfigDict, Field, model_validator
from typing_extensions import Self

import oligo_designer_toolsuite.config._parameter_descriptions as desc
from oligo_designer_toolsuite.config._parameter_types import (
    GCContentMax,
    GCContentMin,
    GCContentOpt,
    TmMax,
    TmMin,
    TmOpt,
)

############################################
# Pydantic Models
############################################


class UniformDistanceScore(BaseModel):
    model_config = ConfigDict(extra="forbid")
    weight: float = Field(description=desc.WEIGHT)


class IsoformConsensusScore(BaseModel):
    model_config = ConfigDict(extra="forbid")
    weight: float = Field(description=desc.WEIGHT)


class TargetedExonsScore(BaseModel):
    model_config = ConfigDict(extra="forbid")
    weight: float = Field(description=desc.WEIGHT)
    targeted_exons: list[str] = Field(description=desc.TARGETED_EXONS)


class UTRScore(BaseModel):
    model_config = ConfigDict(extra="forbid")
    weight: float = Field(description=desc.WEIGHT)


class GCContentScore(BaseModel):
    model_config = ConfigDict(extra="forbid")
    weight: float = Field(description=desc.WEIGHT)
    GC_content_opt: GCContentOpt


class GCContentScoreNormalized(BaseModel):
    model_config = ConfigDict(extra="forbid")
    weight: float = Field(description=desc.WEIGHT)
    GC_content_opt: GCContentOpt
    GC_content_min: GCContentMin
    GC_content_max: GCContentMax

    @model_validator(mode="after")
    def _check_min_max(self) -> Self:
        if not (self.GC_content_min <= self.GC_content_opt <= self.GC_content_max):
            raise ValueError(
                f"Values must be: 'GC_content_min' ({self.GC_content_min}) <= 'GC_content_opt' ({self.GC_content_opt}) <= 'GC_content_max' ({self.GC_content_max})"
            )
        return self


class TmScore(BaseModel):
    model_config = ConfigDict(extra="forbid")
    weight: float = Field(description=desc.WEIGHT)
    Tm_opt: TmOpt


class TmScoreNormalized(BaseModel):
    model_config = ConfigDict(extra="forbid")
    weight: float = Field(description=desc.WEIGHT)
    Tm_opt: TmOpt
    Tm_min: TmMin
    Tm_max: TmMax

    @model_validator(mode="after")
    def _check_min_max(self) -> Self:
        if not (self.Tm_min <= self.Tm_opt <= self.Tm_max):
            raise ValueError(
                f"Values must be: 'Tm_min' ({self.Tm_min}) <= 'Tm_opt' ({self.Tm_opt}) <= 'Tm_max' ({self.Tm_max})"
            )
        return self
