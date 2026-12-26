############################################################################
# Copyright (c) 2026 University of Helsinki
# # All Rights Reserved
# See file LICENSE for details.
############################################################################

"""Novel mono-exonic models must not extend beyond the chromosome (issue #457)."""

from types import SimpleNamespace
from typing import List, Tuple

import pytest

from isoquant_lib.alignment.alignment_info import AlignmentInfo
from isoquant_lib.model_construction.assignment_based_constructor import AssignmentBasedConstructor
from isoquant_lib.model_construction.transcript_printer import validate_exons
from isoquant_lib.terminal_prediction.external_polya import add_artificial_polya_site
from isoquant_lib.terminal_prediction.polya_finder import PolyAFinder, PolyAInfo
from isoquant_lib.terminal_prediction.polya_verification import PolyAFixer

CHR_LEN = 16569  # human chrM
READ_COUNT = 30

Exon = Tuple[int, int]


def _novel_monoexon_models(exon: Exon, polya_info: PolyAInfo) -> List[Tuple[str, List[Exon]]]:
    """Strand and exons of the models built from identical mono-exonic reads."""
    models = []
    ids = iter(range(1, 1000))
    store = SimpleNamespace(transcript_model_storage=models, save_assigned_read=lambda read, transcript_id: None)
    ctx = SimpleNamespace(store=store,
                          args=SimpleNamespace(min_novel_count=2, apa_delta=50, delta=6),
                          gene_info=SimpleNamespace(chr_id="chrM"),
                          intron_graph=SimpleNamespace(outgoing_edges={}, incoming_edges={}),
                          get_transcript_id=lambda: next(ids))
    reads = [SimpleNamespace(corrected_exons=[exon], polya_info=polya_info) for _ in range(READ_COUNT)]
    AssignmentBasedConstructor(ctx).construct_monoexon_novel(reads)
    return [(m.strand, m.exon_blocks) for m in models]


class TestTrimmedPolyA:
    """--polya_trimmed: the site is marked at the read end, the model must end exactly there."""

    @pytest.mark.parametrize("exon, strand", [
        ((15570, CHR_LEN), "+"),   # chromosome end
        ((1, 1000), "-"),          # chromosome start, used to be dropped because of zero start
        ((8001, 9000), "+"),
        ((8001, 9000), "-"),
    ])
    def test_model_matches_reads(self, exon, strand):
        polya_info = PolyAInfo(-1, -1, -1, -1)
        add_artificial_polya_site(polya_info, [exon], strand)
        models = _novel_monoexon_models(exon, polya_info)
        assert models == [(strand, [exon])]
        assert validate_exons(models[0][1])


class TestSoftClippedPolyA:
    """The tail is found in the clipped sequence, the model must not follow it beyond the chromosome."""

    @pytest.mark.parametrize("exon, strand, clipped, expected", [
        ((15570, CHR_LEN), "+", "A" * 30, (15570, CHR_LEN)),
        # 5 clipped bases before the tail used to give 16574
        ((15570, CHR_LEN), "+", "GCGCG" + "A" * 30, (15570, CHR_LEN)),
        ((1, 1000), "-", "T" * 30, (1, 1000)),
        ((1, 1000), "-", "T" * 30 + "GCGCG", (1, 1000)),
        ((8001, 9000), "+", "A" * 30, (8001, 9000)),
        ((8001, 9000), "-", "T" * 30, (8001, 9000)),
        # not at the chromosome end: the site is not changed
        ((8001, 9000), "+", "GCGCG" + "A" * 30, (8001, 9005)),
        ((8001, 9000), "-", "T" * 30 + "GCGCG", (7996, 9000)),
    ])
    def test_model_within_chromosome(self, exon, strand, clipped, expected):
        aligned_len = exon[1] - exon[0] + 1
        aligned = "GC" * (aligned_len // 2)
        match, clip = (0, aligned_len), (4, len(clipped))
        seq, cigar = (aligned + clipped, [match, clip]) if strand == "+" else (clipped + aligned, [clip, match])
        alignment = SimpleNamespace(query_name="read", seq=seq, cigartuples=cigar,
                                    reference_start=exon[0] - 1, reference_end=exon[1])
        alignment_info = AlignmentInfo(alignment)
        alignment_info.add_polya_info(PolyAFinder(), PolyAFixer(SimpleNamespace()), chr_len=CHR_LEN)
        models = _novel_monoexon_models(exon, alignment_info.polya_info)
        assert models == [(strand, [expected])]
        assert validate_exons(models[0][1], CHR_LEN)


class TestValidateExons:
    @pytest.mark.parametrize("exons, chr_len, valid", [
        ([(15888, CHR_LEN)], CHR_LEN, True),
        ([(15888, CHR_LEN + 1)], CHR_LEN, False),
        ([(15888, CHR_LEN + 1)], None, True),
        ([(0, 1000)], CHR_LEN, False),
        ([(300, 400), (100, 200)], CHR_LEN, False),
    ])
    def test_bounds(self, exons, chr_len, valid):
        assert validate_exons(exons, chr_len) is valid
