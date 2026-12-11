import unittest
from pathlib import Path

import yaml
from pydantic import ValidationError

from oligo_designer_toolsuite.config.pipelines.cycle_hcr_probe_designer import CycleHcrProbeDesignerConfig
from oligo_designer_toolsuite.config.pipelines.hcr_probe_designer import HcrProbeDesignerConfig
from oligo_designer_toolsuite.config.pipelines.merfish_probe_designer import MerfishProbeDesignerConfig
from oligo_designer_toolsuite.config.pipelines.oligo_seq_probe_designer import OligoSeqProbeDesignerConfig
from oligo_designer_toolsuite.config.pipelines.scrinshot_probe_designer import ScrinshotProbeDesignerConfig
from oligo_designer_toolsuite.config.pipelines.seqfish_plus_probe_designer import (
    SeqfishPlusProbeDesignerConfig,
)

_CONFIGS = Path("data/configs")

CONFIG_OLIGO_SEQ_PROBE_DESIGNER = "oligo_seq_probe_designer.yaml"
CONFIG_SCRINSHOT_PROBE_DESIGNER = "scrinshot_probe_designer.yaml"
CONFIG_SEQFISHPLUS_PROBE_DESIGNER = "seqfish_plus_probe_designer.yaml"
CONFIG_MERFISH_PROBE_DESIGNER = "merfish_probe_designer.yaml"
CONFIG_CYCLEHCR_PROBE_DESIGNER = "cycle_hcr_probe_designer_gandin.yaml"
CONFIG_HCR_PROBE_DESIGNER = "hcr_probe_designer.yaml"


import pandas as pd

# TODO: add test for the pydantic vallidation of cycleHCR readout probe tables
readout_probe_table_incorrect = pd.DataFrame(
    {
        "channel": [561, 488, 561, 488],
        "readout_probe_id_L": ["leftA", "P488L_1", "P561L_2", "probeL"],
        "readout_probe_sequence_L": [
            "TCTAACATCGTGGA",
            "TCATCTCAGTTAGT",
            "TACGACCTATGTAA",
            "TGAATGACTTCTGG",
        ],
        "readout_probe_id_R": ["rightA", "P488R_5", "P561R_2", "probeR"],
        "readout_probe_sequence_R": [
            "TACCAGAATAACGG",
            "TACTTACTCAGCAC",
            "GCATACAACTTCTC",
            "TAGGTAACATCTGA",
        ],
    }
)

readout_probe_table_correct = pd.DataFrame(
    {
        "channel": [488, 488, 561, 561],
        "readout_probe_id_L": ["P488L_1", "P488L_2", "P561L_1", "P561L_2"],
        "readout_probe_sequence_L": [
            "TCATCTCAGTTAGT",
            "TGAATGACTTCTGG",
            "TCTAACATCGTGGA",
            "TACGACCTATGTAA",
        ],
        "readout_probe_id_R": ["P488R_1", "P488R_2", "P561R_1", "P561R_2"],
        "readout_probe_sequence_R": [
            "TACTTACTCAGCAC",
            "TAGGTAACATCTGA",
            "TACCAGAATAACGG",
            "GCATACAACTTCTC",
        ],
    }
)


def _load(filename: str) -> dict:
    with open(_CONFIGS / filename) as fh:
        data = yaml.safe_load(fh)
        if not isinstance(data, dict):
            raise TypeError
        return data


# ---------------------------------------------------------------------------
# OligoSeqProbeDesignerConfig
# ---------------------------------------------------------------------------


class TestOligoSeqYaml(unittest.TestCase):
    def test_parses(self) -> None:
        raw = _load(CONFIG_OLIGO_SEQ_PROBE_DESIGNER)
        cfg = OligoSeqProbeDesignerConfig.model_validate(raw)
        assert cfg.schema_version == 2
        assert cfg.general.write_intermediate_steps is True

    def test_no_readout_probe_key(self) -> None:
        """OligoSeq has no readout_probe; the YAML must not contain it either."""
        raw = _load(CONFIG_OLIGO_SEQ_PROBE_DESIGNER)
        assert "readout_probe" not in raw

    def test_round_trip(self) -> None:
        raw = _load(CONFIG_OLIGO_SEQ_PROBE_DESIGNER)
        cfg = OligoSeqProbeDesignerConfig.model_validate(raw)
        cfg2 = OligoSeqProbeDesignerConfig.model_validate(cfg.model_dump())
        assert cfg == cfg2

    def test_unknown_top_level_field_forbidden(self) -> None:
        # OligoSeq has no readout_probe section; extra="forbid" must reject it
        raw = _load(CONFIG_OLIGO_SEQ_PROBE_DESIGNER)
        raw["readout_probe"] = {"file_readout_probe_table": "p.csv"}
        with self.assertRaises(ValidationError):
            OligoSeqProbeDesignerConfig.model_validate(raw)

    def test_json_schema(self) -> None:
        schema = OligoSeqProbeDesignerConfig.model_json_schema()
        assert schema["title"] == "OligoSeqProbeDesignerConfig"
        assert "required_parameters" in schema["properties"]
        assert "target_probes" in schema["properties"]


# ---------------------------------------------------------------------------
# ScrinshotProbeDesignerConfig
# ---------------------------------------------------------------------------


class TestScrinshotYaml(unittest.TestCase):
    def test_parses(self) -> None:
        raw = _load(CONFIG_SCRINSHOT_PROBE_DESIGNER)
        cfg = ScrinshotProbeDesignerConfig.model_validate(raw)
        assert cfg.schema_version == 2
        assert cfg.general.write_intermediate_steps is True

    def test_round_trip(self) -> None:
        raw = _load(CONFIG_SCRINSHOT_PROBE_DESIGNER)
        cfg = ScrinshotProbeDesignerConfig.model_validate(raw)
        cfg2 = ScrinshotProbeDesignerConfig.model_validate(cfg.model_dump())
        assert cfg == cfg2

    def test_unknown_top_level_field_forbidden(self) -> None:
        # Scrinshot has no readout_probe section; extra="forbid" must reject it
        raw = _load(CONFIG_SCRINSHOT_PROBE_DESIGNER)
        raw["readout_probe"] = {"file_readout_probe_table": "p.csv"}
        with self.assertRaises(ValidationError):
            ScrinshotProbeDesignerConfig.model_validate(raw)

    def test_json_schema(self) -> None:
        schema = ScrinshotProbeDesignerConfig.model_json_schema()
        assert schema["title"] == "ScrinshotProbeDesignerConfig"
        assert "required_parameters" in schema["properties"]
        assert "target_probes" in schema["properties"]
        assert "detection_oligo" in schema["properties"]


# ---------------------------------------------------------------------------
# HcrProbeDesignerConfig
# ---------------------------------------------------------------------------


class TestHcrYaml(unittest.TestCase):
    def test_parses(self) -> None:
        raw = _load(CONFIG_HCR_PROBE_DESIGNER)
        cfg = HcrProbeDesignerConfig.model_validate(raw)
        assert cfg.schema_version == 2
        assert cfg.general.write_intermediate_steps is True

    def test_round_trip(self) -> None:
        raw = _load(CONFIG_HCR_PROBE_DESIGNER)
        cfg = HcrProbeDesignerConfig.model_validate(raw)
        cfg2 = HcrProbeDesignerConfig.model_validate(cfg.model_dump())
        assert cfg == cfg2

    def test_unknown_top_level_field_forbidden(self) -> None:
        # HCR has no readout_probe section; extra="forbid" must reject it
        raw = _load(CONFIG_HCR_PROBE_DESIGNER)
        raw["readout_probe"] = {"file_readout_probe_table": "p.csv"}
        with self.assertRaises(ValidationError):
            HcrProbeDesignerConfig.model_validate(raw)

    def test_json_schema(self) -> None:
        schema = HcrProbeDesignerConfig.model_json_schema()
        assert schema["title"] == "HcrProbeDesignerConfig"
        assert "required_parameters" in schema["properties"]
        assert "target_probes" in schema["properties"]
        assert "initiator_probes" in schema["properties"]


# ---------------------------------------------------------------------------
# CycleHcrProbeDesignerConfig
# ---------------------------------------------------------------------------


class TestCycleHcrYaml(unittest.TestCase):
    def test_parses(self) -> None:
        raw = _load(CONFIG_CYCLEHCR_PROBE_DESIGNER)
        cfg = CycleHcrProbeDesignerConfig.model_validate(raw)
        assert cfg.schema_version == 2
        assert cfg.general.write_intermediate_steps is True

    def test_round_trip(self) -> None:
        raw = _load(CONFIG_CYCLEHCR_PROBE_DESIGNER)
        cfg = CycleHcrProbeDesignerConfig.model_validate(raw)
        cfg2 = CycleHcrProbeDesignerConfig.model_validate(cfg.model_dump())
        assert cfg == cfg2

    def test_unknown_top_level_field_forbidden(self) -> None:
        # CycleHCR has no initiator_probes section; extra="forbid" must reject it
        raw = _load(CONFIG_CYCLEHCR_PROBE_DESIGNER)
        raw["initiator_probes"] = {"codebook": {"source": "load", "file": "c.tsv"}}
        with self.assertRaises(ValidationError):
            CycleHcrProbeDesignerConfig.model_validate(raw)

    def test_codebook_generate_allowed(self) -> None:
        # CycleHCR supports codebook generation (unlike HCR); the default source is "generate"
        raw = _load(CONFIG_CYCLEHCR_PROBE_DESIGNER)
        raw["readout_probes"]["codebook"]["source"] = "generate"
        cfg = CycleHcrProbeDesignerConfig.model_validate(raw)
        assert cfg.readout_probes.codebook.source == "generate"

    def test_readout_probe_table_generate_rejected(self) -> None:
        # Readout probe table generation is not implemented; only "load" is allowed
        raw = _load(CONFIG_CYCLEHCR_PROBE_DESIGNER)
        raw["readout_probes"]["readout_probe_table"]["source"] = "generate"
        with self.assertRaises(ValidationError):
            CycleHcrProbeDesignerConfig.model_validate(raw)

    def test_primer_generate_rejected(self) -> None:
        # Primer generation is not implemented; only "load" is allowed
        raw = _load(CONFIG_CYCLEHCR_PROBE_DESIGNER)
        raw["primers"]["forward_primer"]["source"] = "generate"
        with self.assertRaises(ValidationError):
            CycleHcrProbeDesignerConfig.model_validate(raw)

    def test_json_schema(self) -> None:
        schema = CycleHcrProbeDesignerConfig.model_json_schema()
        assert schema["title"] == "CycleHcrProbeDesignerConfig"
        assert "required_parameters" in schema["properties"]
        assert "target_probes" in schema["properties"]
        assert "readout_probes" in schema["properties"]


# ---------------------------------------------------------------------------
# SeqfishPlusProbeDesignerConfig
# ---------------------------------------------------------------------------


class TestSeqfishYaml(unittest.TestCase):
    def test_parses(self) -> None:
        raw = _load(CONFIG_SEQFISHPLUS_PROBE_DESIGNER)
        cfg = SeqfishPlusProbeDesignerConfig.model_validate(raw)
        assert cfg.schema_version == 2
        assert cfg.general.write_intermediate_steps is True

    def test_round_trip(self) -> None:
        raw = _load(CONFIG_SEQFISHPLUS_PROBE_DESIGNER)
        cfg = SeqfishPlusProbeDesignerConfig.model_validate(raw)
        cfg2 = SeqfishPlusProbeDesignerConfig.model_validate(cfg.model_dump())
        assert cfg == cfg2

    def test_unknown_top_level_field_forbidden(self) -> None:
        # seqFISH+ has no initiator_probes section; extra="forbid" must reject it
        raw = _load(CONFIG_SEQFISHPLUS_PROBE_DESIGNER)
        raw["initiator_probes"] = {"linker_sequence": "AA"}
        with self.assertRaises(ValidationError):
            SeqfishPlusProbeDesignerConfig.model_validate(raw)

    def test_reverse_primer_generate_rejected(self) -> None:
        # Reverse primer generation is not implemented; only "load" is allowed
        raw = _load(CONFIG_SEQFISHPLUS_PROBE_DESIGNER)
        raw["primers"]["reverse_primer"]["source"] = "generate"
        with self.assertRaises(ValidationError):
            SeqfishPlusProbeDesignerConfig.model_validate(raw)

    def test_base_probabilities_must_sum_to_one(self) -> None:
        raw = _load(CONFIG_SEQFISHPLUS_PROBE_DESIGNER)
        raw["readout_probes"]["readout_probe_table"]["oligo_generation"]["base_probabilities"] = {
            "A": 0.5,
            "C": 0.5,
            "G": 0.5,
            "T": 0.5,
        }
        with self.assertRaises(ValidationError):
            SeqfishPlusProbeDesignerConfig.model_validate(raw)

    def test_json_schema(self) -> None:
        schema = SeqfishPlusProbeDesignerConfig.model_json_schema()
        assert schema["title"] == "SeqfishPlusProbeDesignerConfig"
        assert "required_parameters" in schema["properties"]
        assert "target_probes" in schema["properties"]
        assert "readout_probes" in schema["properties"]
        assert "primers" in schema["properties"]


# ---------------------------------------------------------------------------
# MerfishProbeDesignerConfig
# ---------------------------------------------------------------------------


class TestMerfishYaml(unittest.TestCase):
    def test_parses(self) -> None:
        raw = _load(CONFIG_MERFISH_PROBE_DESIGNER)
        cfg = MerfishProbeDesignerConfig.model_validate(raw)
        assert cfg.schema_version == 2
        assert cfg.general.write_intermediate_steps is True

    def test_round_trip(self) -> None:
        raw = _load(CONFIG_MERFISH_PROBE_DESIGNER)
        cfg = MerfishProbeDesignerConfig.model_validate(raw)
        cfg2 = MerfishProbeDesignerConfig.model_validate(cfg.model_dump())
        assert cfg == cfg2

    def test_unknown_top_level_field_forbidden(self) -> None:
        # MERFISH has no initiator_probes section; extra="forbid" must reject it
        raw = _load(CONFIG_MERFISH_PROBE_DESIGNER)
        raw["initiator_probes"] = {"linker_sequence": "AA"}
        with self.assertRaises(ValidationError):
            MerfishProbeDesignerConfig.model_validate(raw)

    def test_reverse_primer_generate_rejected(self) -> None:
        # Reverse primer generation is not implemented; only "load" is allowed
        raw = _load(CONFIG_MERFISH_PROBE_DESIGNER)
        raw["primers"]["reverse_primer"]["source"] = "generate"
        with self.assertRaises(ValidationError):
            MerfishProbeDesignerConfig.model_validate(raw)

    def test_readout_set_size_smaller_than_n_bits_rejected(self) -> None:
        # A generated readout table needs one selected readout probe per codebook bit
        raw = _load(CONFIG_MERFISH_PROBE_DESIGNER)
        raw["readout_probes"]["codebook"]["n_bits"] = 16
        raw["readout_probes"]["readout_probe_table"]["probe_set_selection"]["set_size"] = 15
        with self.assertRaisesRegex(ValidationError, "must be >= 'codebook.n_bits'"):
            MerfishProbeDesignerConfig.model_validate(raw)

    def test_json_schema(self) -> None:
        schema = MerfishProbeDesignerConfig.model_json_schema()
        assert schema["title"] == "MerfishProbeDesignerConfig"
        assert "required_parameters" in schema["properties"]
        assert "target_probes" in schema["properties"]
        assert "readout_probes" in schema["properties"]
        assert "primers" in schema["properties"]
