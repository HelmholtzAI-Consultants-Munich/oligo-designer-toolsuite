############################################
# Imports
############################################

from typing import Annotated, Literal

from pydantic import BaseModel, ConfigDict, Field, HttpUrl, NonNegativeInt, PositiveInt, model_validator
from typing_extensions import Self

import oligo_designer_toolsuite.config._parameter_descriptions as desc
from oligo_designer_toolsuite.config._parameter_types import FastaFileList

############################################
# Pydantic Models
############################################


class General(BaseModel):
    """Runtime settings shared by every pipeline: parallelism, output directory, and intermediate-step dumps."""

    model_config = ConfigDict(extra="forbid")
    n_jobs: PositiveInt = Field(description=desc.N_JOBS)
    dir_output: str = Field(description=desc.DIR_OUTPUT)
    write_intermediate_steps: bool = Field(description=desc.WRITE_INTERMEDIATE_STEPS)


class RequiredParameters(BaseModel):
    """User-supplied inputs required by every pipeline: targets file and FASTA sequences for design and specificity checks."""

    model_config = ConfigDict(extra="forbid")
    targets: str | None = Field(description=desc.TARGETS)
    target_genome: FastaFileList = Field(description=desc.TARGET_GENOME)
    reference_genome: FastaFileList = Field(description=desc.REFERENCE_GENOME)


class ProtocolMetadata(BaseModel):
    """Protocol identification and provenance of the default parameter set this configuration is based on."""

    model_config = ConfigDict(extra="ignore")
    protocol: Literal["Cycle-HCR", "HCR", "MERFISH", "Oligo-Seq", "Scrinshot", "SeqFish+"] = Field(
        description=desc.PROTOCOL
    )
    source_default_parameters: HttpUrl = Field(description=desc.SOURCE_DEFAULT_PARAMETERS)
    name_default_parameters: str = Field(description=desc.NAME_DEFAULT_PARAMETERS)


class BaseProbabilities(BaseModel):
    """Per-base sampling probabilities (A, C, G, T) for randomly generating candidate sequences; must sum to 1."""

    model_config = ConfigDict(extra="forbid")
    A: float = Field(ge=0, le=1)
    C: float = Field(ge=0, le=1)
    G: float = Field(ge=0, le=1)
    T: float = Field(ge=0, le=1)

    @model_validator(mode="after")
    def _check_sum(self) -> Self:
        """
        Ensure the four base probabilities sum to 1 (within a 1e-6 tolerance).

        :return: Self, unchanged, to continue Pydantic validation.
        :rtype: Self
        :raises ValueError: If ``A + C + G + T`` is not 1 within tolerance.
        """
        total = self.A + self.C + self.G + self.T
        if abs(total - 1.0) > 1e-6:
            raise ValueError(f"Base probabilities must sum to 1.0 (got {total}).")
        return self


class TmNNParameters(BaseModel):
    """Nearest-neighbor Tm calculation settings (Biopython's ``Tm_NN``): thermodynamic tables and ionic/oligo concentrations."""

    model_config = ConfigDict(extra="forbid")
    check: bool = Field(default=True, description=desc.TM_NN_CHECK)
    strict: bool = Field(default=True, description=desc.TM_NN_STRICT)
    c_seq: str | None = Field(default=None, description=desc.TM_NN_C_SEQ)
    shift: int = Field(default=0, description=desc.TM_NN_SHIFT)
    selfcomp: bool = Field(default=False, description=desc.TM_NN_SELFCOMP)
    nn_table: Literal["DNA_NN1", "DNA_NN2", "DNA_NN3", "DNA_NN4"] | None = Field(
        description=desc.TM_NN_NN_TABLE
    )
    tmm_table: Literal["DNA_TMM1"] | None = Field(default=None, description=desc.TM_NN_TMM_TABLE)
    imm_table: Literal["DNA_IMM1"] | None = Field(description=desc.TM_NN_IMM_TABLE)
    de_table: Literal["DNA_DE1"] | None = Field(description=desc.TM_NN_DE_TABLE)
    dnac1: NonNegativeInt = Field(description=desc.TM_NN_DNAC1)
    dnac2: NonNegativeInt = Field(description=desc.TM_NN_DNAC2)
    saltcorr: NonNegativeInt = Field(ge=0, le=7, description=desc.TM_NN_SALTCORR)
    Na: NonNegativeInt = Field(description=desc.TM_NN_NA)
    K: NonNegativeInt = Field(description=desc.TM_NN_K)
    Tris: NonNegativeInt = Field(description=desc.TM_NN_TRIS)
    Mg: NonNegativeInt = Field(description=desc.TM_NN_MG)
    dNTPs: NonNegativeInt = Field(description=desc.TM_NN_DNTPS)


class TmChemCorrectionParametersDetails(BaseModel):
    """Chemical Tm correction coefficients (Biopython's ``chem_correction``) for DMSO and formamide in the hybridization buffer."""

    model_config = ConfigDict(extra="forbid")
    DMSO: float = Field(ge=0, le=100, description=desc.TM_CHEM_CORRECTION_DMSO)
    DMSOfactor: float = Field(description=desc.TM_CHEM_CORRECTION_DMSOFACTOR)
    fmd: float = Field(description=desc.TM_CHEM_CORRECTION_FMD)
    fmdfactor: float = Field(description=desc.TM_CHEM_CORRECTION_FMDFACTOR)
    fmdmethod: int = Field(ge=1, le=2, description=desc.TM_CHEM_CORRECTION_FMDMETHOD)
    GC: float | None = Field(ge=0, le=100, description=desc.TM_CHEM_CORRECTION_GC)

    @model_validator(mode="after")
    def _check_fmd_vs_method(self) -> Self:
        """
        Enforce that ``fmd`` has the right units and that ``GC`` is set when ``fmdmethod`` needs it.

        Formamide method 1 interprets ``fmd`` as a percentage (0-100). Method 2 interprets it as a
        non-negative molar concentration and requires ``GC`` to compute the correction.

        :return: Self, unchanged, to continue Pydantic validation.
        :rtype: Self
        :raises ValueError: If ``fmd`` is outside its allowed range for the chosen ``fmdmethod``,
            or if ``fmdmethod == 2`` but ``GC`` is not provided.
        """
        if self.fmdmethod == 1:
            if self.fmd is not None and (self.fmd < 0.0 or self.fmd > 100.0):
                raise ValueError("For fmdmethod=1, fmd must be a percentage in [0, 100].")
        elif self.fmdmethod == 2:
            if self.fmd is not None and self.fmd < 0.0:
                raise ValueError("For fmdmethod=2, fmd must be a non-negative molar concentration.")
            if self.GC is None:
                raise ValueError("For fmdmethod=2, GC must be provided (0–100%) for the formula.")

        return self

    @model_validator(mode="after")
    def _at_least_one_parameter_provided(self) -> Self:
        """
        Ensure the chemical-correction block is not fully empty.

        :return: Self, unchanged, to continue Pydantic validation.
        :rtype: Self
        :raises ValueError: If every chemical-correction field is ``None``.
        """
        data = self.model_dump()
        if all(value is None for value in data.values()):
            raise ValueError("At least one parameter must be provided.")
        return self


class TmChemCorrectionParametersEnabled(BaseModel):
    """Enabled variant of the chemical Tm correction, carrying the concrete DMSO/formamide parameters."""

    model_config = ConfigDict(extra="forbid")
    enabled: Literal[True] = Field(description=desc.TM_CHEM_CORRECTION_ENABLED)
    parameters: TmChemCorrectionParametersDetails


class TmChemCorrectionParametersDisabled(BaseModel):
    """Disabled variant of the chemical Tm correction; any extra keys from the shipped YAML are ignored."""

    model_config = ConfigDict(extra="ignore")
    enabled: Literal[False] = Field(description=desc.TM_CHEM_CORRECTION_ENABLED)


TmChemCorrectionParameters = Annotated[
    TmChemCorrectionParametersEnabled | TmChemCorrectionParametersDisabled, Field(discriminator="enabled")
]


class TmSaltCorrectionParametersDetails(BaseModel):
    """Standalone salt Tm correction coefficients (Biopython's ``salt_correction``): ion/dNTP concentrations and method id."""

    model_config = ConfigDict(extra="forbid")
    Na: NonNegativeInt = Field(description=desc.TM_SALT_CORRECTION_NA)
    K: NonNegativeInt = Field(description=desc.TM_SALT_CORRECTION_K)
    Tris: NonNegativeInt = Field(description=desc.TM_SALT_CORRECTION_TRIS)
    Mg: NonNegativeInt = Field(description=desc.TM_SALT_CORRECTION_MG)
    dNTPs: NonNegativeInt = Field(description=desc.TM_SALT_CORRECTION_DNTPS)
    method: PositiveInt = Field(ge=1, le=7, description=desc.TM_SALT_CORRECTION_METHOD)


class TmSaltCorrectionParametersEnabled(BaseModel):
    """Enabled variant of the standalone salt Tm correction, carrying the concrete ion concentrations and method."""

    model_config = ConfigDict(extra="forbid")
    enabled: Literal[True] = Field(description=desc.TM_SALT_CORRECTION_ENABLED)
    parameters: TmSaltCorrectionParametersDetails


class TmSaltCorrectionParametersDisabled(BaseModel):
    """Disabled variant of the standalone salt Tm correction; any extra keys from the shipped YAML are ignored."""

    model_config = ConfigDict(extra="ignore")
    enabled: Literal[False] = Field(description=desc.TM_SALT_CORRECTION_ENABLED)


TmSaltCorrectionParameters = Annotated[
    TmSaltCorrectionParametersEnabled | TmSaltCorrectionParametersDisabled, Field(discriminator="enabled")
]
