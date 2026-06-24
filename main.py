"""
Симуляция рестриктазно-лигазного клонирования.

Вырезает фрагмент («вставку») из кольцевой плазмиды-донора парой рестриктаз и
вставляет его в кольцевую векторную плазмиду на место участка между её двумя
сайтами рестрикции, сохраняя ориентацию вставки как в доноре. Проверяет, что
1)сайты присутствуют, 2)каждый встречается ровно один раз и 3)концы совместимы
(поддерживаются тупые и любые комплементарные липкие концы). Результат —
кольцевая последовательность продукта (в stdout или в .fasta по -out).

Пример (полный результат виден прямо в терминале):

    uv run python main.py -source_seq GAATTCATGGCAAAATTTGGGCCCAAATAGCTCGAGAAATTTAAATTTAAATTT -vector_seq GAATTCCACACACACACACACACTCGAGAAAACCCCAAAACCCCAAAATTTT -donor_enzymes EcoRI XhoI -vector_enzymes EcoRI XhoI

    # stdout:
    # TCGAGAAAACCCCAAAACCCCAAAATTTTGAATTCATGGCAAAATTTGGGCCCAAATAGC

Здесь донор = EcoRI-ATG..ген..TAG-XhoI-хвост, вектор = EcoRI-наполнитель-XhoI-остов;
ген переносится в вектор, наполнитель вектора выбрасывается, сайты восстанавливаются.

Источники последовательностей также можно задавать файлом или из NCBI по accession:

    -source_seq ncbi:J01749.1                       # скачать плазмиду из NCBI Nucleotide
    -fasta_path data/directional_ecori_xhoi.fasta   # обе записи (донор, вектор) в одном FASTA

Если последовательности в разных fasts файлах, то их пути подаются на вход -source_seq и -vector_seq,
таким образом поддерживаются разные сценарии источника
"""
import os
from collections import defaultdict
import argparse
import sys

import Bio.Restriction
from Bio.Restriction.Restriction import RestrictionType
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO
from Bio import Entrez


def fetch_from_ncbi(accession: str) -> Seq:
    """
    Скачивает нуклеотидную последовательность из базы NCBI Nucleotide по accession
    (например 'J01749.1' — pBR322). Требует интернет.

    E-mail для Entrez (обязателен по правилам NCBI) берётся из переменной окружения
    ENTREZ_EMAIL, если она не задана, используется  заглушечный адрес.
    """
    Entrez.email = os.environ.get("ENTREZ_EMAIL", "anonymous@example.com")
    try:
        with Entrez.efetch(db="nucleotide", id=accession, rettype="fasta", retmode="text") as handle:
            record = SeqIO.read(handle, "fasta")
    except Exception as error:
        raise CloningError(f"не удалось скачать '{accession}' из NCBI: {error}")
    return record.seq


def _load_one_seq(sequence_name: str) -> Seq:
    """
    Превращает один аргумент-источник в Seq, распознавая его форму:
    - 'ncbi:<accession>' -> скачать из NCBI (например 'ncbi:J01749.1');
    - путь '*.fasta'     -> прочитать ровно одну запись из FASTA-файла;
    - иначе              -> трактовать как саму последовательность (upper + strip).
    """
    if sequence_name.startswith('ncbi:'):
        return fetch_from_ncbi(sequence_name[len('ncbi:'):])
    if sequence_name.endswith('.fasta'):
        return SeqIO.read(sequence_name, 'fasta').seq
    return Seq(sequence_name.strip().upper())

def resolve_sequences_format(source_seq, vector_seq, fasta_path):
    """
    Возвращает (донор, вектор) как два Seq из аргументов командной строки.

    Два взаимоисключающих режима:
    - fasta_path — обе плазмиды в одном FASTA (ровно 2 записи: 0 — донор, 1 — вектор);
    - source_seq и vector_seq — каждая отдельно (путь к .fasta, литерал или ncbi:accession).
    Несогласованные комбинации (оба режима сразу / задана лишь одна из пары) -> CloningError.
    """
    if fasta_path:
        if source_seq or vector_seq:
            raise CloningError("use either -fasta_path or -source_seq/-vector_seq, not both")
        records = list(SeqIO.parse(fasta_path, 'fasta'))
        if len(records) != 2:
            raise CloningError(f"{fasta_path}: expected exactly 2 records (donor, vector), got {len(records)}")
        source_sequence, vector_sequence = records[0].seq, records[1].seq
    else:
        if not (source_seq and vector_seq):
            raise CloningError("provide both -source_seq and -vector_seq (or -fasta_path)")
        source_sequence = _load_one_seq(source_seq)
        vector_sequence = _load_one_seq(vector_seq)
    return source_sequence, vector_sequence

def _describe_enzymes(
        source_enzymes: list,
        vector_enzymes: list,
) -> None:
    """
    Печатает в stderr (чтобы не засорять stdout с результатом) характеристики рестриктаз:
    Название рестриктазы
    Сайт узнавания
    Длина сайта
    Наглядный сайт рестрикции
    Длина липкого конца()
    Последовательность одноцепочечного выступа
    Тупой ли конец?
    5'- выступ?
    3'- выступ?
    Палиндром?
    """
    enzymes_info = defaultdict(list)
    for enzyme in source_enzymes + vector_enzymes:
        enzymes_info['name'].append(enzyme)
        enzymes_info['site'].append(enzyme.site)  # 'GAATTC'      — сайт узнавания (строка)
        enzymes_info['site_len'].append(len(enzyme))  # 6            — длина сайта
        enzymes_info['restriction'].append(enzyme.elucidate())  # 'G^AATT_C'   — наглядно: ^ рез верхней цепи, _ рез нижней
        enzymes_info['overhang'].append(enzyme.ovhg)  # -4           — знаковый размер overhang
        enzymes_info['ovhg_seq'].append(enzyme.ovhgseq)  # 'AATT'       — последовательность одноцепочечного выступа
        enzymes_info['blunt'].append(enzyme.is_blunt())  # False
        enzymes_info['is5_overhang'].append(enzyme.is_5overhang())  # True   (5'-выступ)
        enzymes_info['is3_overhang'].append(enzyme.is_3overhang())  # False
        enzymes_info['is_palindromic'].append(enzyme.is_palindromic())  # True

    print('brief info about enzymes:', file=sys.stderr)
    for info in enzymes_info:
        print(f'{info}: ', end='', file=sys.stderr)
        for enzyme in enzymes_info[info]:
            print(f'{str(enzyme):<15}', end='', file=sys.stderr)
        print('\n', file=sys.stderr)
        print('-' * 50, file=sys.stderr)


class CloningError(Exception):
    pass


def resolve_enzymes(names: list[str], who: str) -> list:
    """
    Преобразует имена рестриктаз в объекты Biopython, сохраняя порядок (он задаёт
    направление вставки и спаривание концов). Проверяет: имя существует в библиотеке,
    ферментов ровно 2 и они различны. who — метка ('source'/'vector') для сообщений.
    """
    enzymes = []
    for name in names:
        enz = getattr(Bio.Restriction, name, None)
        if not isinstance(enz, RestrictionType):     # None или не-фермент (Seq, AllEnzymes…)
            raise CloningError(f"{who}: unknown restrictaze '{name}'")
        enzymes.append(enz)
    if len(enzymes) != 2:
        raise CloningError(f"{who}: should be only 2 enzymes. Got: {len(enzymes)}")
    if len(set(enzymes)) != len(enzymes):            # ферменты — хешируемые синглтоны
        raise CloningError(f"{who}: Enzymes should be different")
    return enzymes

def _cut_sites(seq: Seq, enzymes: list, who: str) -> list:
    """
    Ищет позиции разреза каждого фермента на кольцевой последовательности и требует
    ровно один разрез на фермент (иначе CloningError). Возвращает список словарей
    {enzyme, cut}, где cut — 1-based позиция разреза верхней цепи (из enzyme.search).
    """
    sites = []
    for enzyme in enzymes:
        coordinates = enzyme.search(seq, linear=False)
        if len(coordinates) != 1:
            raise CloningError(
                f"{who}: {enzyme} режет {len(coordinates)} раз, должен ровно 1"
            )
        sites.append({"enzyme": enzyme, "cut": coordinates[0]})
    return sites

def get_sites_of_cut(
    source_seq: Seq,
    vector_seq: Seq,
    source_enzymes: list,
    vector_enzymes: list,
):
    """Позиции разрезов для донора и вектора (см. _cut_sites)."""
    source_sites = _cut_sites(source_seq, source_enzymes, "source")
    vector_sites = _cut_sites(vector_seq, vector_enzymes, "vector")
    return source_sites, vector_sites

def _arc(seq, start_cut, end_cut):
    """верхняя цепь 5'->3' от start_cut к end_cut по кругу; cuts 1-based"""
    i = start_cut - 1
    length = (end_cut - start_cut) % len(seq)
    return (seq + seq)[i:i + length]

def get_donor_fragment(source_seq, source_cuts):
    """Вставка: дуга донора от первого фермента ко второму (в ориентации донора)."""
    return _arc(source_seq, source_cuts[0]['cut'], source_cuts[-1]['cut'])

def get_target_fragment(vector_seq, vector_cuts):
    """Остов вектора: обратная дуга (второй фермент -> первый); участок между сайтами выбрасывается."""
    return _arc(vector_seq, vector_cuts[-1]['cut'], vector_cuts[0]['cut'])

def _end_descriptor(enzyme):
    """Конец, который оставляет фермент: (тип, последовательность выступа)."""
    if enzyme.is_blunt():
        return ("blunt", "")
    return ("5'" if enzyme.is_5overhang() else "3'", enzyme.ovhgseq)


def _ends_compatible(e1, e2) -> bool:
    """
    Совместимы ли концы двух ферментов для лигирования: оба тупые, либо один тип
    выступа (5'/5' или 3'/3') с комплементарными последовательностями (revcomp).
    Сравниваются выступы, а не имена — разные ферменты могут давать совместимые концы.
    """
    t1, s1 = _end_descriptor(e1)
    t2, s2 = _end_descriptor(e2)
    if t1 == "blunt" and t2 == "blunt":
        return True
    if t1 != t2:                                       # 5' и 3' не стыкуются никогда
        return False
    return s1 == str(Seq(s2).reverse_complement())     # один тип + комплементарность


def check_ends_compatible(source_cuts: list, vector_cuts: list) -> None:
    """
    Валидация итоговой плазмиды: оба стыка остов↔вставка должны быть совместимы.
    Концы спариваются по порядку ферментов — донор[i] с вектор[i]
    (так их сводит сборка: остов = дуга второй→первый, вставка = первый→второй).
    """
    for i in (0, 1):
        d_enz = source_cuts[i]['enzyme']
        v_enz = vector_cuts[i]['enzyme']
        if not _ends_compatible(d_enz, v_enz):
            raise CloningError(
                f"несовместимые концы: донор {d_enz} {_end_descriptor(d_enz)} "
                f"не стыкуется с вектор {v_enz} {_end_descriptor(v_enz)}"
            )


def ligate(target_fragment: Seq, donor_fragment: Seq) -> Seq:
    """Кольцевой продукт: остов + вставка (вставка в ориентации донора)."""
    return target_fragment + donor_fragment


def write_product(product: Seq, path_out: str) -> None:
    """Сохраняет продукт в FASTA, если path_out оканчивается на .fasta, иначе печатает в stdout."""
    if path_out.endswith('.fasta'):
        record = SeqRecord(
            product,
            id="cloned_product",
            description="circular restriction-ligation product",
        )
        SeqIO.write([record], path_out, 'fasta')
        print(f"saved product ({len(product)} bp) -> {path_out}")
    else:
        print(product)


def main(
    source_seq: Seq,
    vector_seq: Seq,
    source_restrictors: list,
    vector_restrictors: list,
    path_out: str
):
    """
    Полный конвейер клонирования: резолв ферментов -> поиск разрезов -> вырезание
    вставки (донор) и остова (вектор) -> проверка совместимости концов -> лигирование
    -> вывод. Возвращает кольцевой продукт (Seq). При нарушении любой проверки
    поднимает CloningError.
    """
    source_enzymes = resolve_enzymes(source_restrictors, 'source')
    vector_enzymes = resolve_enzymes(vector_restrictors, 'vector')
    _describe_enzymes(source_enzymes, vector_enzymes)

    source_cuts, vector_cuts = get_sites_of_cut(
        source_seq, vector_seq, source_enzymes, vector_enzymes
    )

    donor_fragment = get_donor_fragment(source_seq, source_cuts)
    target_fragment = get_target_fragment(vector_seq, vector_cuts)

    check_ends_compatible(source_cuts, vector_cuts)        # валидация концов
    product = ligate(target_fragment, donor_fragment)      # кольцевой продукт

    write_product(product, path_out)
    return product

if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description='Симуляция рестриктазно-лигазного клонирования (донор -> вектор).'
    )

    parser.add_argument('-source_seq', type=str, default=None,
                        help='донор: последовательность, путь к .fasta или ncbi:<accession>')
    parser.add_argument('-vector_seq', type=str, default=None,
                        help='вектор: последовательность, путь к .fasta или ncbi:<accession>')
    parser.add_argument('-fasta_path', type=str, default=None,
                        help='один .fasta с двумя записями: донор (1-я) и вектор (2-я)')
    parser.add_argument('-donor_enzymes', type=str, nargs=2,
                        help='две рестриктазы для донора, напр. EcoRI XhoI')
    parser.add_argument('-vector_enzymes', type=str, nargs=2,
                        help='две рестриктазы для вектора, напр. EcoRI XhoI')
    parser.add_argument('-out', type=str, default='stdout',
                        help='путь вывода; если оканчивается на .fasta — пишет в файл, иначе stdout')
    args = parser.parse_args()

    try:
        source_seq, vector_seq = resolve_sequences_format(
            args.source_seq, args.vector_seq, args.fasta_path
        )
        main(source_seq, vector_seq, args.donor_enzymes, args.vector_enzymes, args.out)
    except CloningError as error:
        print(f"Ошибка клонирования: {error}", file=sys.stderr)
        sys.exit(1)
