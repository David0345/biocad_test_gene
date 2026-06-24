"""
Сценарные тесты рестриктазно-лигазного клонирования.
Позитивные сценарии берутся из FASTA в data/, ошибочные — из inline-последовательностей.
Запуск:  uv run pytest
"""
from pathlib import Path

import Bio.Restriction as R
import pytest
from Bio import SeqIO
from Bio.Seq import Seq

import main
from data.generate import GENE, VEC_STUFFER, VEC_BACKBONE

DATA = Path(__file__).resolve().parent.parent / "data"


def _load(fname):
    return main.resolve_sequences_format(None, None, str(DATA / fname))


# (fasta, ферменты донора, ферменты вектора, восстанавливаются ли сайты)
POSITIVE = [
    ("directional_ecori_xhoi.fasta", ["EcoRI", "XhoI"], ["EcoRI", "XhoI"], True),
    ("blunt_smai_ecorv.fasta",       ["SmaI", "EcoRV"], ["SmaI", "EcoRV"], True),
    ("overhang3_kpni_psti.fasta",    ["KpnI", "PstI"],  ["KpnI", "PstI"],  True),
    ("compatible_diff_enzymes.fasta", ["EcoRI", "XhoI"], ["MfeI", "SalI"], False),
    ("wraparound_ecori_xhoi.fasta",  ["EcoRI", "XhoI"], ["EcoRI", "XhoI"], True),
]


@pytest.mark.parametrize("fname,donor_enz,vector_enz,sites_restored", POSITIVE)
def test_clone_scenarios(fname, donor_enz, vector_enz, sites_restored):
    donor, vector = _load(fname)
    product = main.main(donor, vector, donor_enz, vector_enz, "stdout")
    text = str(product)

    assert GENE in text                  # вставка перенесена в ориентации донора
    assert VEC_STUFFER not in text       # вырезанный кусок вектора удалён
    assert VEC_BACKBONE in text          # остов вектора сохранён

    if sites_restored:                   # при одинаковых ферментах сайты восстанавливаются
        for name in set(donor_enz) | set(vector_enz):
            enzyme = getattr(R, name)
            assert len(enzyme.search(product, linear=False)) == 1


# ---------- ошибочные ситуации (обязательные проверки из условия) ----------

def test_unknown_enzyme():
    with pytest.raises(main.CloningError):
        main.resolve_enzymes(["Bogus", "EcoRI"], "donor")


def test_same_enzyme_twice():
    with pytest.raises(main.CloningError):
        main.resolve_enzymes(["EcoRI", "EcoRI"], "donor")


def test_site_not_found():
    _, vector = _load("directional_ecori_xhoi.fasta")
    with pytest.raises(main.CloningError):
        main.main(Seq("AAAAAAAAAAAA"), vector, ["EcoRI", "XhoI"], ["EcoRI", "XhoI"], "stdout")


def test_site_occurs_twice():
    _, vector = _load("directional_ecori_xhoi.fasta")
    donor_two_ecori = Seq("GAATTCAAAGAATTCAAACTCGAGAAA")  # два сайта EcoRI
    with pytest.raises(main.CloningError):
        main.main(donor_two_ecori, vector, ["EcoRI", "XhoI"], ["EcoRI", "XhoI"], "stdout")


def test_incompatible_ends():
    donor, _ = _load("directional_ecori_xhoi.fasta")
    # вектор с EcoRI(5') и KpnI(3') — XhoI-конец донора несовместим с KpnI-концом
    vector = Seq("GAATTC" + "CACACACACA" + "GGTACC" + "AAAACCCCAAAATTTT")
    with pytest.raises(main.CloningError):
        main.main(donor, vector, ["EcoRI", "XhoI"], ["EcoRI", "KpnI"], "stdout")


# ---------- входной слой: пути/литералы/комбинации ----------

def test_literal_mode_normalizes():
    donor, vector = main.resolve_sequences_format("gaattcAAActcgagTTT", "GAATTCgggCTCGAGccc", None)
    assert str(donor) == "GAATTCAAACTCGAGTTT"     # upper + strip
    assert str(vector) == "GAATTCGGGCTCGAGCCC"


def test_single_file_mode():
    donor, vector = main.resolve_sequences_format(
        str(DATA / "donor_single.fasta"), str(DATA / "vector_single.fasta"), None
    )
    assert len(donor) == 54 and len(vector) == 52


def test_combined_file_mode():
    donor, vector = main.resolve_sequences_format(None, None, str(DATA / "directional_ecori_xhoi.fasta"))
    assert len(donor) == 54 and len(vector) == 52


def test_error_both_input_modes():
    with pytest.raises(main.CloningError):
        main.resolve_sequences_format("ACGT", None, str(DATA / "directional_ecori_xhoi.fasta"))


def test_error_missing_one_sequence():
    with pytest.raises(main.CloningError):
        main.resolve_sequences_format("ACGT", None, None)


def test_error_combined_wrong_record_count():
    with pytest.raises(main.CloningError):   # donor_single.fasta содержит 1 запись, нужно 2
        main.resolve_sequences_format(None, None, str(DATA / "donor_single.fasta"))


# ---------- вывод ----------

def test_write_product_to_fasta(tmp_path):
    donor, vector = _load("directional_ecori_xhoi.fasta")
    out = tmp_path / "product.fasta"
    product = main.main(donor, vector, ["EcoRI", "XhoI"], ["EcoRI", "XhoI"], str(out))
    assert out.exists()
    written = SeqIO.read(str(out), "fasta")
    assert str(written.seq) == str(product)


# ---------- загрузка из NCBI (роутинг ncbi:, без обращения к сети) ----------

def test_ncbi_prefix_routing(monkeypatch):
    import io

    def fake_efetch(*args, **kwargs):
        return io.StringIO(">fake_accession test\nGAATTCAAACTCGAG\n")

    monkeypatch.setattr(main.Entrez, "efetch", fake_efetch)
    seq = main._load_one_seq("ncbi:FAKE123")
    assert str(seq) == "GAATTCAAACTCGAG"
