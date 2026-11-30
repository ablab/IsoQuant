############################################################################
# Copyright (c) 2022-2026 University of Helsinki
# # All Rights Reserved
# See file LICENSE for details.
############################################################################

# Short terminal exons the aligner clipped: the polyA verifier detects them, the exon corrector restores them.

from types import SimpleNamespace
from typing import Dict, List, Optional, Tuple

from isoquant_lib.assignment.exon_corrector import ExonCorrector
from isoquant_lib.assignment.isoform_assignment import (
    IsoformMatch, MatchClassification, MatchEvent, MatchEventSubtype, ReadAssignment, ReadAssignmentType,
    SupplementaryMatchConstants, match_subtype_to_str_with_additional_info)
from isoquant_lib.common import junctions_from_blocks
from isoquant_lib.terminal_prediction.polya_finder import PolyAInfo
from isoquant_lib.terminal_prediction.polya_verification import PolyAVerifier
from isoquant_lib.utils.string_pools import StringPoolManager

Exons = List[Tuple[int, int]]

# '+' isoform with a 9 bp last exon, '-' isoform with a 9 bp first exon
TRANSCRIPTS: Dict[str, Exons] = {
    "plus": [(100, 200), (300, 400), (500, 508)],
    "minus": [(92, 100), (200, 300), (400, 500)],
    "plus_long_end": [(100, 200), (300, 400), (500, 700)],
}
STRANDS = {"plus": "+", "minus": "-", "plus_long_end": "+"}


def make_params(correct: bool = True, correct_fake_terminal_exons: bool = False) -> SimpleNamespace:
    return SimpleNamespace(delta=6, apa_delta=50, max_fake_terminal_exon_len=40, max_missed_exon_len=100,
                           correct_fuzzy_junctions=False, correct_intron_shifts=False, correct_skipped_exons=False,
                           correct_terminal_exons=False, correct_fake_terminal_exons=correct_fake_terminal_exons,
                           correct_microintron_retention=False, correct_missed_terminal_exons=correct)


def make_gene_info() -> SimpleNamespace:
    gene_info = SimpleNamespace(all_isoforms_exons=TRANSCRIPTS, isoform_strands=STRANDS,
                                all_isoforms_introns={t: junctions_from_blocks(e) for t, e in TRANSCRIPTS.items()})
    gene_info.transcript_region = lambda t: (TRANSCRIPTS[t][0][0], TRANSCRIPTS[t][-1][1])
    return gene_info


def make_string_pools() -> StringPoolManager:
    pools = StringPoolManager()
    pools.gene_pool.add("gene")
    for t in TRANSCRIPTS:
        pools.transcript_pool.add(t)
    return pools


def verified_events(read_exons: Exons, polya_info: PolyAInfo, isoform_id: str,
                    events: Optional[List[MatchEvent]] = None) -> List[MatchEvent]:
    profile = SimpleNamespace(read_split_exon_profile=SimpleNamespace(read_features=read_exons),
                              polya_info=polya_info)
    verifier = PolyAVerifier(make_gene_info(), make_params())
    return verifier.verify_read_ends(profile, isoform_id, list(events or []))


def correct(read_exons: Exons, matches: List[Tuple[str, List[MatchEvent]]], params: SimpleNamespace) -> Exons:
    pools = make_string_pools()
    assignment = ReadAssignment("read", ReadAssignmentType.unique if len(matches) == 1 else ReadAssignmentType.ambiguous,
                                pools)
    for isoform_id, events in matches:
        assignment.add_match(IsoformMatch(MatchClassification.incomplete_splice_match, pools, "gene", isoform_id,
                                          events, STRANDS[isoform_id]))
    corrector = ExonCorrector.__new__(ExonCorrector)
    corrector.gene_info = make_gene_info()
    corrector.params = params
    corrector.delta = params.delta
    corrector.chr_record = None
    read_introns = junctions_from_blocks(read_exons)
    alignment_info = SimpleNamespace(read_exons=read_exons, read_start=read_exons[0][0], read_end=read_exons[-1][1],
                                     combined_profile=SimpleNamespace(
                                         read_intron_profile=SimpleNamespace(read_features=read_introns)))
    return corrector.correct_assigned_read(alignment_info, assignment)


def missed_events(events: List[MatchEvent]) -> List[MatchEvent]:
    return [e for e in events if e.read_region == SupplementaryMatchConstants.missed_terminal_region]


class TestPolyAVerifierEvents:
    def test_missed_last_exon_plus(self):
        events = verified_events([(150, 200), (300, 400)], PolyAInfo(401, -1, -1, -1), "plus")
        missed = missed_events(events)
        assert [(e.event_type, e.isoform_region) for e in missed] == \
            [(MatchEventSubtype.terminal_exon_misalignment_right, (1, 1))]
        assert any(e.event_type == MatchEventSubtype.correct_polya_site_right for e in events)

    def test_missed_first_exon_minus(self):
        events = verified_events([(200, 300), (400, 450)], PolyAInfo(-1, 199, -1, -1), "minus")
        missed = missed_events(events)
        assert [(e.event_type, e.isoform_region) for e in missed] == \
            [(MatchEventSubtype.terminal_exon_misalignment_left, (0, 0))]

    def test_long_terminal_exon_is_alternative_polya(self):
        events = verified_events([(150, 200), (300, 400)], PolyAInfo(401, -1, -1, -1), "plus_long_end")
        assert not missed_events(events)
        assert any(e.event_type == MatchEventSubtype.alternative_polya_site_right for e in events)

    def test_event_prints_without_read_introns(self):
        event = MatchEvent(MatchEventSubtype.terminal_exon_misalignment_right, (1, 1),
                           SupplementaryMatchConstants.missed_terminal_region)
        assert match_subtype_to_str_with_additional_info(event, "+", [(201, 299)], []) == \
            "terminal_exon_misalignment_3"


class TestExonCorrector:
    def test_restores_last_exon(self):
        read_exons = [(150, 200), (300, 400)]
        events = verified_events(read_exons, PolyAInfo(401, -1, -1, -1), "plus")
        assert correct(read_exons, [("plus", events)], make_params()) == [(150, 200), (300, 400), (500, 508)]

    def test_restores_first_exon(self):
        read_exons = [(200, 300), (400, 450)]
        events = verified_events(read_exons, PolyAInfo(-1, 199, -1, -1), "minus")
        assert correct(read_exons, [("minus", events)], make_params()) == [(92, 100), (200, 300), (400, 450)]

    def test_disabled(self):
        read_exons = [(150, 200), (300, 400)]
        events = verified_events(read_exons, PolyAInfo(401, -1, -1, -1), "plus")
        assert correct(read_exons, [("plus", events)], make_params(correct=False)) == read_exons

    def test_ambiguous_with_disagreeing_isoform(self):
        read_exons = [(150, 200), (300, 400)]
        events = verified_events(read_exons, PolyAInfo(401, -1, -1, -1), "plus")
        other = verified_events(read_exons, PolyAInfo(401, -1, -1, -1), "plus_long_end")
        assert correct(read_exons, [("plus", events), ("plus_long_end", other)], make_params()) == read_exons

    def test_drops_uncorrected_fake_terminal_exon(self):
        # polyA aligned as a short fake exon after the clipped real one
        read_exons = [(150, 200), (300, 400), (450, 460)]
        fake = MatchEvent(MatchEventSubtype.fake_terminal_exon_right, SupplementaryMatchConstants.extra_right_region,
                          (1, 1))
        events = verified_events(read_exons, PolyAInfo(452, -1, -1, -1), "plus", [fake])
        assert missed_events(events)
        assert correct(read_exons, [("plus", events)], make_params()) == [(150, 200), (300, 400), (500, 508)]

    def test_keeps_read_with_unexplained_extra_intron(self):
        read_exons = [(150, 200), (300, 400), (450, 460)]
        missed = MatchEvent(MatchEventSubtype.terminal_exon_misalignment_right, (1, 1),
                            SupplementaryMatchConstants.missed_terminal_region)
        assert correct(read_exons, [("plus", [missed])], make_params()) == read_exons
