############################################
# Imports
############################################

from pydantic import BaseModel, ConfigDict, Field, PositiveInt, model_validator
from typing_extensions import Self

import oligo_designer_toolsuite.config._parameter_descriptions as desc

############################################
# Pydantic Models
############################################


class IndependentSetSelection(BaseModel):
    """Graph-based independent-set selection of oligos per target region.

    Builds a compatibility graph of non-overlapping candidate oligos, enumerates cliques across
    randomized attempts, and returns the top ``n_sets`` sets ranked by score and diversified by
    Jaccard overlap. Use for picking multiple alternative oligo sets with controlled similarity.
    """

    model_config = ConfigDict(extra="forbid")

    n_sets: PositiveInt = Field(description=desc.N_SETS, json_schema_extra={"x-quick-setting": True})
    set_size_min: PositiveInt = Field(
        description=desc.SET_SIZE_MIN, json_schema_extra={"x-quick-setting": True}
    )
    set_size_opt: PositiveInt = Field(
        description=desc.SET_SIZE_OPT, json_schema_extra={"x-quick-setting": True}
    )
    distance_between_probes: int = Field(description=desc.DISTANCE_BETWEEN_PROBES)
    n_attempts_graph: PositiveInt = Field(description=desc.N_ATTEMPTS_GRAPH)
    n_attempts_clique_enum: PositiveInt = Field(description=desc.N_ATTEMPTS_CLIQUE_ENUM)
    diversification_fraction: float = Field(ge=0, le=1, description=desc.DIVERSIFICATION_FRACTION)
    jaccard_opt: float = Field(ge=0, le=1, description=desc.JACCARD_OPT)
    jaccard_step: float = Field(ge=0, le=1, description=desc.JACCARD_STEP)

    @model_validator(mode="after")
    def _check_min_max(self) -> Self:
        """
        Ensure ``set_size_min <= set_size_opt`` so the target size is reachable.

        :return: Self, unchanged, to continue Pydantic validation.
        :rtype: Self
        :raises ValueError: If ``set_size_min`` exceeds ``set_size_opt``.
        """
        if self.set_size_min > self.set_size_opt:
            raise ValueError(
                f"'set_size_min' ({self.set_size_min}) must be <= 'set_size_opt' ({self.set_size_opt})"
            )
        return self


class HomogeneousPropertiesSetSelection(BaseModel):
    """Selection strategy that picks a fixed-size oligo set whose members are as homogeneous as possible across weighted properties (e.g. GC content, Tm)."""

    model_config = ConfigDict(extra="forbid")

    set_size: PositiveInt = Field(description=desc.SET_SIZE)
    n_combinations: PositiveInt = Field(description=desc.N_COMBINATIONS)
    homogeneous_properties_weights: dict[str, float] = Field(
        min_length=1, description=desc.HOMOGENEOUS_PROPERTIES_WEIGHTS
    )
