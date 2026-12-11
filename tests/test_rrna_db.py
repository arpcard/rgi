import json
import os

import pytest

from app.Database import Database

# Run with
# pytest tests/test_rrna_db.py -v


def rrna_model(model_id, strand, sequence):
    """Minimal rRNA gene variant model entry of card.json."""
    return {
        "model_id": model_id,
        "model_name": "rRNA gene variant model {}".format(model_id),
        "model_type_id": "40295",
        "ARO_name": "Test 16S rRNA mutation",
        "model_param": {
            "blastn_bit_score": {"param_value": 100},
            "snp": {"param_value": {"0": "A1G"}},
        },
        "model_sequences": {
            "sequence": {
                "1": {
                    "dna_sequence": {"strand": strand, "sequence": sequence}
                }
            }
        },
    }


def read_fasta(path):
    records = {}
    with open(path) as fin:
        for entry in fin.read().split(">")[1:]:
            header, _, seq = entry.partition("\n")
            records[header.split(" ")[0]] = seq.replace("\n", "")
    return records


@pytest.fixture
def rnadb(tmp_path):
    card = {
        "1": rrna_model("1", "+", "ACGTTGCAAC"),
        "2": rrna_model("2", "-", "ACGTTGCAAC"),
        "3": rrna_model("3", "-", "AAGGCCMRTN"),
    }
    (tmp_path / "card.json").write_text(json.dumps(card))
    db = Database()
    db.db = str(tmp_path)
    db.data = str(tmp_path)
    db.write_fasta_from_json_rna()
    return read_fasta(os.path.join(str(tmp_path), "rnadb.fsa"))


def test_plus_strand_written_as_stored(rnadb):
    assert rnadb["1_1"] == "ACGTTGCAAC"


def test_minus_strand_written_as_reverse_complement(rnadb):
    # reverse complement of ACGTTGCAAC is GTTGCAACGT
    assert rnadb["2_1"] == "GTTGCAACGT"


def test_minus_strand_reverse_complement_handles_iupac_codes(rnadb):
    # reverse complement of AAGGCCMRTN is NAYKGGCCTT
    assert rnadb["3_1"] == "NAYKGGCCTT"
