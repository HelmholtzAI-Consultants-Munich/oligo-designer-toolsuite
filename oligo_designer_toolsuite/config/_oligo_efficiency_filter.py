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
    """Score rewarding oligos evenly spaced across the target region; configured by its weight only."""

    model_config = ConfigDict(extra="forbid")
    weight: float = Field(description=desc.WEIGHT)


class IsoformConsensusScore(BaseModel):
    """Score rewarding oligos that cover a larger fraction of a region's annotated isoforms; configured by its weight only."""

    model_config = ConfigDict(extra="forbid")
    weight: float = Field(description=desc.WEIGHT)


class TargetedExonsScore(BaseModel):
    """Score rewarding oligos overlapping the user-defined list of targeted exons, weighted by ``weight``."""

    model_config = ConfigDict(extra="forbid")
    weight: float = Field(description=desc.WEIGHT)
    targeted_exons: list[str] = Field(description=desc.TARGETED_EXONS)


class UTRScore(BaseModel):
    """Score rewarding (or penalizing) oligos originating from the 5'/3' untranslated regions of the target transcript."""

    model_config = ConfigDict(extra="forbid")
    weight: float = Field(description=desc.WEIGHT)


class GCContentScore(BaseModel):
    """Score rewarding oligos whose GC content lies near an optimal percentage (0-100)."""

    model_config = ConfigDict(extra="forbid")
    weight: float = Field(description=desc.WEIGHT)
    GC_content_opt: GCContentOpt


class GCContentScoreNormalized(BaseModel):
    """GC content score normalized by the configured ``GC_content_min`` / ``GC_content_max`` range around the optimum."""

    model_config = ConfigDict(extra="forbid")
    weight: float = Field(description=desc.WEIGHT)
    GC_content_opt: GCContentOpt
    GC_content_min: GCContentMin
    GC_content_max: GCContentMax

    @model_validator(mode="after")
    def _check_min_max(self) -> Self:
        """
        Ensure ``GC_content_min <= GC_content_opt <= GC_content_max`` so the optimum lies inside the range.

        :return: Self, unchanged, to continue Pydantic validation.
        :rtype: Self
        :raises ValueError: If the optimum is not between the min and max.
        """
        if not (self.GC_content_min <= self.GC_content_opt <= self.GC_content_max):
            raise ValueError(
                f"Values must be: 'GC_content_min' ({self.GC_content_min}) <= 'GC_content_opt' ({self.GC_content_opt}) <= 'GC_content_max' ({self.GC_content_max})"
            )
        return self


class TmScore(BaseModel):
    """Score rewarding oligos whose melting temperature lies near an optimal Tm (°C)."""

    model_config = ConfigDict(extra="forbid")
    weight: float = Field(description=desc.WEIGHT)
    Tm_opt: TmOpt


class TmScoreNormalized(BaseModel):
    """Tm score normalized by the configured ``Tm_min`` / ``Tm_max`` range around the optimum."""

    model_config = ConfigDict(extra="forbid")
    weight: float = Field(description=desc.WEIGHT)
    Tm_opt: TmOpt
    Tm_min: TmMin
    Tm_max: TmMax

    @model_validator(mode="after")
    def _check_min_max(self) -> Self:
        """
        Ensure ``Tm_min <= Tm_opt <= Tm_max`` so the optimum lies inside the range.

        :return: Self, unchanged, to continue Pydantic validation.
        :rtype: Self
        :raises ValueError: If the optimum is not between the min and max.
        """
        if not (self.Tm_min <= self.Tm_opt <= self.Tm_max):
            raise ValueError(
                f"Values must be: 'Tm_min' ({self.Tm_min}) <= 'Tm_opt' ({self.Tm_opt}) <= 'Tm_max' ({self.Tm_max})"
            )
        return self
