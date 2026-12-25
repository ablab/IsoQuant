############################################################################
# Copyright (c) 2026 University of Helsinki
# # All Rights Reserved
# See file LICENSE for details.
############################################################################

"""Novel mono-exonic models must not extend beyond the chromosome (issue #457)."""

from types import SimpleNamespace
from typing import List, Tuple

import pytest

from isoquant_lib.model_construction.assignment_based_constructor import AssignmentBasedConstructor
from isoquant_lib.model_construction.transcript_printer import validate_exons
from isoquant_lib.terminal_prediction.external_polya import add_artificial_polya_site
from isoquant_lib.terminal_prediction.polya_finder import PolyAInfo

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
