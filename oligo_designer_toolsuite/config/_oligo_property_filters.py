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
    """Hard-masked sequence filter: drops oligos overlapping uppercase ``N`` bases in the input FASTA."""

    model_config = ConfigDict(extra="forbid")
    enabled: bool = Field(description=desc.ENABLED)


class SoftMaskedFilterConfig(BaseModel):
    """Soft-masked sequence filter: drops oligos overlapping lowercase bases (typically repetitive/low-complexity)."""

    model_config = ConfigDict(extra="forbid")
    enabled: bool = Field(description=desc.ENABLED)


class IsoformConsensusFilterEnabled(BaseModel):
    """Enabled variant of the isoform-consensus filter, keeping oligos covering at least ``isoform_consensus`` percent of annotated transcripts."""

    model_config = ConfigDict(extra="forbid")
    enabled: Literal[True] = Field(description=desc.ENABLED)
    isoform_consensus: Annotated[float, Field(description=desc.ISOFORM_CONSENSUS, ge=0, le=100)]


class IsoformConsensusFilterDisabled(BaseModel):
    """Disabled variant of the isoform-consensus filter; other filter fields from the shipped YAML are ignored."""

    model_config = ConfigDict(extra="ignore")
    enabled: Literal[False] = Field(description=desc.ENABLED)


IsoformConsensusFilterConfig = Annotated[
    IsoformConsensusFilterEnabled | IsoformConsensusFilterDisabled, Field(discriminator="enabled")
]


class TargetedExonsFilterEnabled(BaseModel):
    """Enabled variant of the targeted-exons filter, keeping oligos overlapping any of the listed exons."""

    model_config = ConfigDict(extra="forbid")
    enabled: Literal[True] = Field(description=desc.ENABLED)
    targeted_exons: list[str] = Field(description=desc.TARGETED_EXONS)


class TargetedExonsFilterDisabled(BaseModel):
    """Disabled variant of the targeted-exons filter; other filter fields from the shipped YAML are ignored."""

    model_config = ConfigDict(extra="ignore")
    enabled: Literal[False] = Field(description=desc.ENABLED)


TargetedExonsFilterConfig = Annotated[
    TargetedExonsFilterEnabled | TargetedExonsFilterDisabled, Field(discriminator="enabled")
]


class HomopolymericRunThreshold(BaseModel):
    """Per-base maximum homopolymeric-run length. Bases set to ``None`` are omitted at serialization time."""

    model_config = ConfigDict(extra="forbid")
    A: PositiveInt | None = Field(default=None)
    T: PositiveInt | None = Field(default=None)
    C: PositiveInt | None = Field(default=None)
    G: PositiveInt | None = Field(default=None)

    @model_serializer
    def serialize(self) -> dict:
        """
        Serialize to a dict that omits bases left at ``None`` so downstream code only sees configured thresholds.

        :return: Mapping from base to its max run length, excluding unset bases.
        :rtype: dict
        """
        return {key: value for key, value in self.__dict__.items() if value is not None}


class HomopolymericRunsFilterEnabled(BaseModel):
    """Enabled variant of the homopolymeric-runs filter, rejecting oligos whose per-base run lengths exceed ``homopolymeric_base_n``."""

    model_config = ConfigDict(extra="forbid")
    enabled: Literal[True] = Field(description=desc.ENABLED)
    homopolymeric_base_n: Annotated[HomopolymericRunThreshold, Field(description=desc.HOMOPOLYMERIC_BASE_N)]


class HomopolymericRunsFilterDisabled(BaseModel):
    """Disabled variant of the homopolymeric-runs filter; other filter fields from the shipped YAML are ignored."""

    model_config = ConfigDict(extra="ignore")
    enabled: Literal[False] = Field(description=desc.ENABLED)


HomopolymericRunsFilterConfig = Annotated[
    HomopolymericRunsFilterEnabled | HomopolymericRunsFilterDisabled, Field(discriminator="enabled")
]


class GCContentFilterEnabled(BaseModel):
    """Enabled variant of the GC content filter, keeping oligos with GC content inside ``[GC_content_min, GC_content_max]``."""

    model_config = ConfigDict(extra="forbid")
    enabled: Literal[True] = Field(description=desc.ENABLED)
    GC_content_min: GCContentMin
    GC_content_max: GCContentMax

    @model_validator(mode="after")
    def _check_min_max(self) -> Self:
        """
        Ensure ``GC_content_min <= GC_content_max`` so the allowed range is non-empty.

        :return: Self, unchanged, to continue Pydantic validation.
        :rtype: Self
        :raises ValueError: If ``GC_content_min`` exceeds ``GC_content_max``.
        """
        if self.GC_content_min > self.GC_content_max:
            raise ValueError(
                f"'GC_content_min' ({self.GC_content_min}) must be <= 'GC_content_max' ({self.GC_content_max})"
            )
        return self


class GCContentFilterDisabled(BaseModel):
    """Disabled variant of the GC content filter; other filter fields from the shipped YAML are ignored."""

    model_config = ConfigDict(extra="ignore")
    enabled: Literal[False] = Field(description=desc.ENABLED)


GCContentFilterConfig = Annotated[
    GCContentFilterEnabled | GCContentFilterDisabled, Field(discriminator="enabled")
]


class ProhibitedSequencesFilterEnabled(BaseModel):
    """Enabled variant of the prohibited-sequences filter; rejects oligos containing any listed motif or an overly abundant reference k-mer."""

    model_config = ConfigDict(extra="forbid")
    enabled: Literal[True] = Field(description=desc.ENABLED)
    prohibited_sequences: Annotated[list[DRNA], Field(description=desc.PROHIBITED_SEQUENCES)]
    kmer_abundance_threshold: Annotated[
        dict[PositiveInt, Fraction],
        Field(description=desc.KMER_ABUNDANCE_THRESHOLD),
    ]


class ProhibitedSequencesFilterDisabled(BaseModel):
    """Disabled variant of the prohibited-sequences filter; other filter fields from the shipped YAML are ignored."""

    model_config = ConfigDict(extra="ignore")
    enabled: Literal[False] = Field(description=desc.ENABLED)


ProhibitedSequencesFilterConfig = Annotated[
    ProhibitedSequencesFilterEnabled | ProhibitedSequencesFilterDisabled, Field(discriminator="enabled")
]


class SelfComplementarityFilterEnabled(BaseModel):
    """Enabled variant of the self-complementarity filter, rejecting oligos with a self-complementary stretch longer than ``max_len_selfcomplement``."""

    model_config = ConfigDict(extra="forbid")
    enabled: Literal[True] = Field(description=desc.ENABLED)
    max_len_selfcomplement: Annotated[NonNegativeInt, Field(description=desc.MAX_LEN_SELFCOMPLEMENT)]


class SelfComplementarityFilterDisabled(BaseModel):
    """Disabled variant of the self-complementarity filter; other filter fields from the shipped YAML are ignored."""

    model_config = ConfigDict(extra="ignore")
    enabled: Literal[False] = Field(description=desc.ENABLED)


SelfComplementarityFilterConfig = Annotated[
    SelfComplementarityFilterEnabled | SelfComplementarityFilterDisabled, Field(discriminator="enabled")
]


class TmFilterEnabled(BaseModel):
    """Enabled variant of the Tm filter, keeping oligos with melting temperature inside ``[Tm_min, Tm_max]`` (°C)."""

    model_config = ConfigDict(extra="forbid")
    enabled: Literal[True] = Field(description=desc.ENABLED)
    Tm_min: TmMin
    Tm_max: TmMax

    @model_validator(mode="after")
    def _check_min_max(self) -> Self:
        """
        Ensure ``Tm_min <= Tm_max`` so the allowed Tm range is non-empty.

        :return: Self, unchanged, to continue Pydantic validation.
        :rtype: Self
        :raises ValueError: If ``Tm_min`` exceeds ``Tm_max``.
        """
        if self.Tm_min > self.Tm_max:
            raise ValueError(f"'Tm_min' ({self.Tm_min}) must be <= 'Tm_max' ({self.Tm_max})")
        return self


class TmFilterDisabled(BaseModel):
    """Disabled variant of the Tm filter; other filter fields from the shipped YAML are ignored."""

    model_config = ConfigDict(extra="ignore")
    enabled: Literal[False] = Field(description=desc.ENABLED)


TmFilterConfig = Annotated[TmFilterEnabled | TmFilterDisabled, Field(discriminator="enabled")]


class GCClampFilterEnabled(BaseModel):
    """Enabled variant of the GC-clamp filter: keeps oligos with at least ``number_GC_GCclamp`` G/C bases in the last ``number_three_prime_base_GCclamp`` 3' positions."""

    model_config = ConfigDict(extra="forbid")
    enabled: Literal[True] = Field(description=desc.ENABLED)
    number_GC_GCclamp: Annotated[PositiveInt, Field(description=desc.NUMBER_GC_GCCLAMP)]
    number_three_prime_base_GCclamp: Annotated[
        PositiveInt, Field(description=desc.NUMBER_THREE_PRIME_BASE_GCCLAMP)
    ]


class GCClampFilterDisabled(BaseModel):
    """Disabled variant of the GC-clamp filter; other filter fields from the shipped YAML are ignored."""

    model_config = ConfigDict(extra="ignore")
    enabled: Literal[False] = Field(description=desc.ENABLED)


GCClampFilterConfig = Annotated[GCClampFilterEnabled | GCClampFilterDisabled, Field(discriminator="enabled")]


class ComplementReversePrimerFilterEnabled(BaseModel):
    """Enabled variant of the complement-to-reverse-primer filter; rejects oligos complementary to the reverse primer over more than ``max_len_complement`` bases."""

    model_config = ConfigDict(extra="forbid")
    enabled: Literal[True] = Field(description=desc.ENABLED)
    max_len_complement: Annotated[NonNegativeInt, Field(description=desc.MAX_LEN_COMPLEMENT)]


class ComplementReversePrimerFilterDisabled(BaseModel):
    """Disabled variant of the complement-to-reverse-primer filter; other filter fields from the shipped YAML are ignored."""

    model_config = ConfigDict(extra="ignore")
    enabled: Literal[False] = Field(description=desc.ENABLED)


ComplementReversePrimerFilterConfig = Annotated[
    ComplementReversePrimerFilterEnabled | ComplementReversePrimerFilterDisabled,
    Field(discriminator="enabled"),
]


class SecondaryStructureFilterEnabled(BaseModel):
    """Enabled variant of the secondary-structure filter; keeps oligos whose predicted ΔG at ``folding_temperature`` is above ``thr_delta_G`` (less stable than the threshold)."""

    model_config = ConfigDict(extra="forbid")
    enabled: Literal[True] = Field(description=desc.ENABLED)
    folding_temperature: PositiveInt = Field(description=desc.FOLDING_TEMPERATURE)
    thr_delta_G: float = Field(description=desc.THRESHOLD_DELTA_G)


class SecondaryStructureFilterDisabled(BaseModel):
    """Disabled variant of the secondary-structure filter; other filter fields from the shipped YAML are ignored."""

    model_config = ConfigDict(extra="ignore")
    enabled: Literal[False] = Field(description=desc.ENABLED)


SecondaryStructureFilterConfig = Annotated[
    SecondaryStructureFilterEnabled | SecondaryStructureFilterDisabled, Field(discriminator="enabled")
]
