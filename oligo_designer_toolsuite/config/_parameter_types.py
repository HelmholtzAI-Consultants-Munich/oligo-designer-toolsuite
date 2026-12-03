############################################
# Imports
############################################

from typing import Annotated

from pydantic import Field, NonNegativeFloat, NonNegativeInt, PositiveInt

import oligo_designer_toolsuite.config._parameter_descriptions as desc

############################################
# Pydantic Parameter Types
############################################

FastaFileList = Annotated[list[str], Field(min_length=1)]

OligoLengthMin = Annotated[PositiveInt, Field(description=desc.OLIGO_LENGTH_MIN)]
OligoLengthMax = Annotated[PositiveInt, Field(description=desc.OLIGO_LENGTH_MAX)]
LOligoSequenceLength = Annotated[PositiveInt, Field(description=desc.L_OLIGO_SEQUENCE_LENGTH)]
GapSequenceLength = Annotated[PositiveInt, Field(description=desc.GAP_SEQUENCE_LENGTH)]
ROligoSequenceLength = Annotated[PositiveInt, Field(description=desc.R_OLIGO_SEQUENCE_LENGTH)]
OligoSplitRegion = Annotated[NonNegativeInt, Field(description=desc.OLIGO_SPLIT_REGION)]

ArmLengthMin = Annotated[PositiveInt, Field(description=desc.ARM_LENGTH_MIN)]
MinThymins = Annotated[PositiveInt, Field(description=desc.MIN_THYMINS)]
UDistance = Annotated[PositiveInt, Field(description=desc.U_DISTANCE)]

OligoLength = Annotated[PositiveInt, Field(description=desc.OLIGO_LENGTH)]
InitailNumSequences = Annotated[PositiveInt, Field(description=desc.INITIAL_NUM_SEQUENCES)]
ChannelIDs = Annotated[list[str], Field(description=desc.CHANNELS_IDS)]
NBits = Annotated[PositiveInt, Field(description=desc.N_BITS)]
NBarcodeRounds = Annotated[PositiveInt, Field(description=desc.N_BARCODE_ROUNDS)]
NPseudocolors = Annotated[PositiveInt, Field(description=desc.N_PSEUDOCOLORS)]
HammingWeight = Annotated[NonNegativeInt, Field(description=desc.HAMMING_WEIGHT)]
MinHammingDist = Annotated[NonNegativeInt, Field(description=desc.MIN_HAMMING_DIST)]

CodebookFile = Annotated[str, Field(description=desc.CODEBOOK_FILE)]
ReadoutProbeTableFile = Annotated[str, Field(description=desc.READOUT_PROBE_TABLE_FILE)]
InitiatorTableFile = Annotated[str, Field(description=desc.INITIATOR_TABLE_FILE)]

DRNA = Annotated[str, Field(pattern=r"^[ATUGC]+$")]
Fraction = Annotated[float, Field(ge=0, le=1)]

GCContentMin = Annotated[float, Field(description=desc.GC_CONTENT_MIN, ge=0, le=100)]
GCContentMax = Annotated[float, Field(description=desc.GC_CONTENT_MAX, ge=0, le=100)]
GCContentOpt = Annotated[float, Field(description=desc.GC_CONTENT_OPT, ge=0, le=100)]

TmMin = Annotated[NonNegativeFloat, Field(description=desc.TM_MIN)]
TmMax = Annotated[NonNegativeFloat, Field(description=desc.TM_MAX)]
TmOpt = Annotated[NonNegativeFloat, Field(description=desc.TM_OPT)]
TmDifMax = Annotated[NonNegativeFloat, Field(description=desc.TM_DIF_MAX)]
