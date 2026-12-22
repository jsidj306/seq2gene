"""Smoke tests for seq2gene QC and evidence grading.

These cover the parts of the pipeline that do not require a BLAST binary or a
network connection, so they run anywhere the package dependencies are installed.
"""
from seq2gene.qc import validate_and_parse_fasta


def _write_fasta(path, records):
    lines = []
    for header, seq in records:
        lines.append(f">{header}\n{seq}")
    path.write_text("\n".join(lines) + "\n")


def test_qc_accepts_valid_and_rejects_short(tmp_path):
    fasta = tmp_path / "in.fasta"
    _write_fasta(fasta, [("good", "A" * 100), ("short", "A" * 30)])
    valid, stats = validate_and_parse_fasta(str(fasta), min_len=50, allowed_bases="ATGCN")
    assert [r.id for r in valid] == ["good"]
    by_id = {s["query_id"]: s for s in stats}
    assert by_id["good"]["qc_status"] == "PASS"
    assert by_id["short"]["qc_status"] == "FAIL"


def test_qc_rejects_illegal_characters(tmp_path):
    fasta = tmp_path / "in.fasta"
    _write_fasta(fasta, [("bad", "ACGX" * 25)])
    valid, stats = validate_and_parse_fasta(str(fasta), min_len=50, allowed_bases="ATGCN")
    assert valid == []
    assert stats[0]["qc_status"] == "FAIL"
    assert "X" in stats[0]["reason"]
