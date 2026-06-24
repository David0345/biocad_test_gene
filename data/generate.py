"""
Строит кольцевые плазмиды-сценарии в виде FASTA (по 2 записи: донор, вектор).
Каждый сценарий проверяется: указанные ферменты режут свою плазмиду ровно один раз.
Запуск:  uv run python data/generate.py
"""
import os
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO
from Bio.Restriction import EcoRI, XhoI, SmaI, EcoRV, KpnI, PstI, MfeI, SalI

HERE = os.path.dirname(os.path.abspath(__file__))

GENE = "ATGGCAAAATTTGGGCCCAAATAG"        # вставка, которую переносим (донор -> вектор)
DONOR_TAIL = "AAATTTAAATTTAAATTT"        # «лишний» остов донора (выбрасывается)
VEC_STUFFER = "CACACACACACACACA"         # вырезаемый кусок вектора (заменяется вставкой)
VEC_BACKBONE = "AAAACCCCAAAACCCCAAAATTTT"  # остов вектора (сохраняется)


def plasmid(left_site, middle, right_site, tail):
    return left_site + middle + right_site + tail


# name: (donor_seq, vector_seq, donor_enzymes, vector_enzymes)
SCENARIOS = {
    # директиональное клонирование: два разных 5'-выступа
    "directional_ecori_xhoi": (
        plasmid(EcoRI.site, GENE, XhoI.site, DONOR_TAIL),
        plasmid(EcoRI.site, VEC_STUFFER, XhoI.site, VEC_BACKBONE),
        [EcoRI, XhoI], [EcoRI, XhoI],
    ),
    # тупые концы
    "blunt_smai_ecorv": (
        plasmid(SmaI.site, GENE, EcoRV.site, DONOR_TAIL),
        plasmid(SmaI.site, VEC_STUFFER, EcoRV.site, VEC_BACKBONE),
        [SmaI, EcoRV], [SmaI, EcoRV],
    ),
    # 3'-выступы
    "overhang3_kpni_psti": (
        plasmid(KpnI.site, GENE, PstI.site, DONOR_TAIL),
        plasmid(KpnI.site, VEC_STUFFER, PstI.site, VEC_BACKBONE),
        [KpnI, PstI], [KpnI, PstI],
    ),
    # совместимые концы РАЗНЫХ ферментов: EcoRI~MfeI (AATT), XhoI~SalI (TCGA)
    "compatible_diff_enzymes": (
        plasmid(EcoRI.site, GENE, XhoI.site, DONOR_TAIL),
        plasmid(MfeI.site, VEC_STUFFER, SalI.site, VEC_BACKBONE),
        [EcoRI, XhoI], [MfeI, SalI],
    ),
    # сайт EcoRI проходит через стык кольцевой строки
    "wraparound_ecori_xhoi": (
        "AATTC" + GENE + XhoI.site + DONOR_TAIL + "G",
        plasmid(EcoRI.site, VEC_STUFFER, XhoI.site, VEC_BACKBONE),
        [EcoRI, XhoI], [EcoRI, XhoI],
    ),
}


def _verify(name, donor, vector, donor_enz, vector_enz):
    for seq, enzymes, who in [(donor, donor_enz, "donor"), (vector, vector_enz, "vector")]:
        s = Seq(seq)
        for enzyme in enzymes:
            n = len(enzyme.search(s, linear=False))
            assert n == 1, f"{name}/{who}: {enzyme} режет {n} раз (нужно 1)"


def _record(seq, rec_id, desc):
    return SeqRecord(Seq(seq), id=rec_id, description=desc)


def write():
    for name, (donor, vector, donor_enz, vector_enz) in SCENARIOS.items():
        _verify(name, donor, vector, donor_enz, vector_enz)
        records = [
            _record(donor, f"{name}_donor", "circular donor plasmid"),
            _record(vector, f"{name}_vector", "circular vector plasmid"),
        ]
        path = os.path.join(HERE, f"{name}.fasta")
        SeqIO.write(records, path, "fasta")
        print(f"wrote {name}.fasta  donor={len(donor)}bp vector={len(vector)}bp  "
              f"enz={[str(e) for e in donor_enz]} / {[str(e) for e in vector_enz]}")

    # одиночные файлы для режима -source_seq path / -vector_seq path
    donor, vector, *_ = SCENARIOS["directional_ecori_xhoi"]
    SeqIO.write([_record(donor, "donor", "circular donor plasmid")],
                os.path.join(HERE, "donor_single.fasta"), "fasta")
    SeqIO.write([_record(vector, "vector", "circular vector plasmid")],
                os.path.join(HERE, "vector_single.fasta"), "fasta")
    print("wrote donor_single.fasta, vector_single.fasta")


if __name__ == "__main__":
    write()
