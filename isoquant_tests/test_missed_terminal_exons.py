############################################################################
# Copyright (c) 2022-2026 University of Helsinki
# # All Rights Reserved
# See file LICENSE for details.
############################################################################

# Short terminal exons the aligner clipped: the read end verifier detects them (beyond polyA/T, or before the 5' end
# of a full-length read), the exon corrector restores them.

import pytest
from types import SimpleNamespace

from isoquant_lib.assignment.exon_corrector import ExonCorrector
from isoquant_lib.assignment.isoform_assignment import (
    IsoformMatch, MatchClassification, MatchEvent, MatchEventSubtype, ReadAssignment, ReadAssignmentType,
    SupplementaryMatchConstants, match_subtype_to_str_with_additional_info)
from isoquant_lib.common import junctions_from_blocks
from isoquant_lib.model_construction.end_processor import TranscriptEndProcessor
from isoquant_lib.terminal_prediction.polya_finder import PolyAInfo
from isoquant_lib.terminal_prediction.polya_verification import PolyAVerifier
from isoquant_lib.terminal_prediction.terminal_counter import PolyACounter
from isoquant_lib.utils.string_pools import StringPoolManager

Exons = list[tuple[int, int]]

# 9 bp exons at the 3' end of "plus" / "minus" and at the 5' end of "plus_tss" / "minus_tss"
TRANSCRIPTS: dict[str, Exons] = {
    "plus": [(100, 200), (300, 400), (500, 508)],
    "minus": [(92, 100), (200, 300), (400, 500)],
    "adjacent_upstream": [(100, 150), (151, 200), (300, 400), (500, 508)],
    "adjacent_first": [(180, 188), (189, 198), (300, 400), (500, 600)],
    "plus_long_end": [(100, 200), (300, 400), (500, 700)],
    "plus_tss": [(192, 200), (300, 400), (500, 600)],
    "minus_tss": [(100, 200), (300, 400), (500, 508)],
}
STRANDS = {"adjacent_upstream": "+", "adjacent_first": "+", "plus": "+", "minus": "-", "plus_long_end": "+", "plus_tss": "+", "minus_tss": "-"}
NO_POLYA = PolyAInfo(-1, -1, -1, -1)


def make_params(correct: bool = True, correct_fake_terminal_exons: bool = False,
                fl_data: bool = False) -> SimpleNamespace:
    return SimpleNamespace(delta=6, apa_delta=50, max_fake_terminal_exon_len=40, max_missed_exon_len=100,
                           correct_fuzzy_junctions=False, correct_intron_shifts=False, correct_skipped_exons=False,
                           correct_terminal_exons=False, correct_fake_terminal_exons=correct_fake_terminal_exons,
                           correct_microintron_retention=False, correct_missed_terminal_exons=correct, fl_data=fl_data)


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
                    events: list[MatchEvent] | None = None, fl_data: bool = False) -> list[MatchEvent]:
    profile = SimpleNamespace(read_split_exon_profile=SimpleNamespace(read_features=read_exons),
                              polya_info=polya_info)
    verifier = PolyAVerifier(make_gene_info(), make_params(fl_data=fl_data))
    return verifier.verify_read_ends(profile, isoform_id, list(events or []))


def corrected_assignment(read_exons: Exons, matches: list[tuple[str, list[MatchEvent]]], params: SimpleNamespace,
                         polya_info: PolyAInfo = NO_POLYA) -> ReadAssignment:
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
    assignment.polya_info = polya_info
    assignment.corrected_exons = corrector.correct_assigned_read(alignment_info, assignment)
    return assignment


def correct(read_exons: Exons, matches: list[tuple[str, list[MatchEvent]]], params: SimpleNamespace) -> Exons:
    return corrected_assignment(read_exons, matches, params).corrected_exons


def missed_events(events: list[MatchEvent]) -> list[MatchEvent]:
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

    def test_adjacent_exons_upstream_of_missed_intron(self) -> None:
        exons = [(150, 200), (300, 400)]
        events = verified_events(exons, PolyAInfo(401, -1, -1, -1), "adjacent_upstream")
        assert [e.isoform_region for e in missed_events(events)] == [(1, 1)]
        assert correct(exons, [("adjacent_upstream", events)], make_params()) == exons + [(500, 508)]

    def test_adjacent_missed_exons_do_not_borrow_internal_intron_indices(self) -> None:
        exons = [(300, 400), (500, 600)]
        events = verified_events(exons, NO_POLYA, "adjacent_first", fl_data=True)
        assert not missed_events(events)
        assert correct(exons, [("adjacent_first", events)], make_params(fl_data=True)) == exons

    def test_long_terminal_exon_is_alternative_polya(self):
        events = verified_events([(150, 200), (300, 400)], PolyAInfo(401, -1, -1, -1), "plus_long_end")
        assert not missed_events(events)
        assert any(e.event_type == MatchEventSubtype.alternative_polya_site_right for e in events)

    def test_event_prints_without_read_introns(self):
        event = MatchEvent(MatchEventSubtype.terminal_exon_misalignment_right, (1, 1),
                           SupplementaryMatchConstants.missed_terminal_region)
        assert match_subtype_to_str_with_additional_info(event, "+", [(201, 299)], []) == \
            "terminal_exon_misalignment_3"


class TestFullLengthReadStart:
    def test_missed_first_exon_plus(self):
        events = verified_events([(300, 400), (500, 550)], NO_POLYA, "plus_tss", fl_data=True)
        assert [(e.event_type, e.isoform_region) for e in missed_events(events)] == \
            [(MatchEventSubtype.terminal_exon_misalignment_left, (0, 0))]

    def test_missed_first_exon_minus(self):
        # 5' end of a '-' isoform is its genomic right end
        events = verified_events([(150, 200), (300, 400)], NO_POLYA, "minus_tss", fl_data=True)
        assert [(e.event_type, e.isoform_region) for e in missed_events(events)] == \
            [(MatchEventSubtype.terminal_exon_misalignment_right, (1, 1))]

    def test_requires_fl_data(self):
        assert not missed_events(verified_events([(300, 400), (500, 550)], NO_POLYA, "plus_tss"))

    def test_read_start_off_splice_site(self):
        assert not missed_events(verified_events([(310, 400), (500, 550)], NO_POLYA, "plus_tss", fl_data=True))

    @pytest.mark.parametrize("strand,reference,exons", [
        ("+", [(192, 200), (205, 400), (500, 600)], [(200, 400), (500, 600)]),
        ("-", [(100, 200), (300, 495), (500, 508)], [(100, 200), (300, 500)]),
    ])
    def test_first_exon_overlaps_by_one_base(self, monkeypatch, strand, reference, exons):
        monkeypatch.setitem(TRANSCRIPTS, "overlap", reference)
        monkeypatch.setitem(STRANDS, "overlap", strand)
        assert not missed_events(verified_events(exons, NO_POLYA, "overlap", fl_data=True))

    def test_long_first_exon(self):
        # 101 bp first exon: the read is 5' truncated rather than clipped
        assert not missed_events(verified_events([(300, 400), (500, 508)], NO_POLYA, "plus", fl_data=True))

    def test_mono_exon_read(self):
        assert not missed_events(verified_events([(300, 400)], NO_POLYA, "plus_tss", fl_data=True))

    def test_restores_first_exon(self):
        read_exons = [(300, 400), (500, 550)]
        events = verified_events(read_exons, NO_POLYA, "plus_tss", fl_data=True)
        assignment = corrected_assignment(read_exons, [("plus_tss", events)], make_params(fl_data=True))
        assert assignment.corrected_exons == [(192, 200), (300, 400), (500, 550)]
        assert assignment.corrected_polya_info is NO_POLYA

    def test_restores_first_exon_minus(self):
        read_exons = [(150, 200), (300, 400)]
        events = verified_events(read_exons, NO_POLYA, "minus_tss", fl_data=True)
        assignment = corrected_assignment(read_exons, [("minus_tss", events)], make_params(fl_data=True))
        assert assignment.corrected_exons == [(150, 200), (300, 400), (500, 508)]
        assert assignment.corrected_polya_info is NO_POLYA


class TestExonCorrector:
    def test_restores_last_exon(self):
        read_exons = [(150, 200), (300, 400)]
        events = verified_events(read_exons, PolyAInfo(401, -1, -1, -1), "plus")
        assert correct(read_exons, [("plus", events)], make_params()) == [(150, 200), (300, 400), (500, 508)]

    def test_restores_first_exon(self):
        read_exons = [(200, 300), (400, 450)]
        events = verified_events(read_exons, PolyAInfo(-1, 199, -1, -1), "minus")
        assert correct(read_exons, [("minus", events)], make_params()) == [(92, 100), (200, 300), (400, 450)]

    @pytest.mark.parametrize("strand,info", [("+", PolyAInfo(601, -1, -1, -1)), ("-", PolyAInfo(-1, 299, -1, -1))])
    def test_multiple_missed_exons_at_both_ends(self, monkeypatch, strand, info):
        exons = [(300, 400), (500, 600)]
        reference = [(91, 100), (191, 200)] + exons + [(700, 709), (800, 809)]
        monkeypatch.setitem(TRANSCRIPTS, "both", reference)
        monkeypatch.setitem(STRANDS, "both", strand)
        events = verified_events(exons, info, "both", fl_data=True)
        assert sorted(e.isoform_region[0] for e in missed_events(events)) == [0, 1, 3, 4]
        assert correct(exons, [("both", events)], make_params(fl_data=True)) == reference

    def test_disabled(self):
        read_exons = [(150, 200), (300, 400)]
        events = verified_events(read_exons, PolyAInfo(401, -1, -1, -1), "plus")
        assert correct(read_exons, [("plus", events)], make_params(correct=False)) == read_exons

    def test_ambiguous_with_disagreeing_isoform(self):
        read_exons = [(150, 200), (300, 400)]
        events = verified_events(read_exons, PolyAInfo(401, -1, -1, -1), "plus")
        other = verified_events(read_exons, PolyAInfo(401, -1, -1, -1), "plus_long_end")
        assert correct(read_exons, [("plus", events), ("plus_long_end", other)], make_params()) == read_exons

    @pytest.mark.parametrize("other_start,other_end,restore_left,restore_right", [
        (192, 716, True, False),
        (187, 708, False, True),
        (187, 716, False, False),
        (192, 708, True, True),
    ])
    def test_ambiguous_end_consensus(self, monkeypatch: pytest.MonkeyPatch, other_start: int, other_end: int,
                                     restore_left: bool, restore_right: bool) -> None:
        exons = [(300, 400), (500, 600)]
        info = PolyAInfo(601, -1, -1, -1)
        matches = []
        for name, start, end in [("first", 192, 708), ("other", other_start, other_end)]:
            monkeypatch.setitem(TRANSCRIPTS, name, [(start, 200)] + exons + [(700, end)])
            monkeypatch.setitem(STRANDS, name, "+")
            events = verified_events(exons, info, name, fl_data=True)
            assert len(missed_events(events)) == 2
            matches.append((name, events))

        expected = ([(192, 200)] if restore_left else []) + exons + ([(700, 708)] if restore_right else [])
        for ordered in [matches, list(reversed(matches))]:
            assignment = corrected_assignment(exons, ordered, make_params(fl_data=True), info)
            assert assignment.corrected_exons == expected
            assert assignment.corrected_polya_info.external_polya_pos == (709 if restore_right else 601)

    @pytest.mark.parametrize("correct_fake", [True, False])
    def test_drops_fake_terminal_exon_once(self, correct_fake):
        # polyA aligned as a short fake exon after the clipped real one
        read_exons = [(150, 200), (300, 400), (450, 460)]
        fake = MatchEvent(MatchEventSubtype.fake_terminal_exon_right, SupplementaryMatchConstants.extra_right_region,
                          (1, 1))
        events = verified_events(read_exons, PolyAInfo(452, -1, -1, -1), "plus", [fake])
        assert missed_events(events)
        params = make_params(correct_fake_terminal_exons=correct_fake)
        assert correct(read_exons, [("plus", events)], params) == [(150, 200), (300, 400), (500, 508)]

    @pytest.mark.parametrize("transcript,exons,info,fake,expected", [
        ("plus", [(150, 200), (300, 390), (420, 425), (450, 460)], PolyAInfo(452, -1, -1, -1),
         MatchEvent(MatchEventSubtype.fake_terminal_exon_right, SupplementaryMatchConstants.extra_right_region,
                    (2, 2)), [(150, 200), (300, 390), (420, 425)]),
        ("minus", [(140, 150), (175, 180), (210, 300), (400, 450)], PolyAInfo(-1, 148, -1, -1),
         MatchEvent(MatchEventSubtype.fake_terminal_exon_left, SupplementaryMatchConstants.extra_left_region,
                    (0, 0)), [(175, 180), (210, 300), (400, 450)]),
    ])
    def test_removed_fake_exon_cannot_justify_dropping_another_intron(self, transcript, exons, info, fake, expected):
        events = verified_events(exons, info, transcript, [fake])
        assert missed_events(events)
        params = make_params(correct_fake_terminal_exons=True)
        assignment = corrected_assignment(exons, [(transcript, events)], params, info)
        assert assignment.corrected_exons == expected
        assert assignment.corrected_polya_info is info

    @pytest.mark.parametrize("transcript,exons,info", [
        ("plus", [(150, 200), (300, 350), (401, 405)], PolyAInfo(406, -1, -1, -1)),
        ("minus", [(195, 199), (250, 300), (400, 450)], PolyAInfo(-1, 194, -1, -1)),
    ])
    def test_rescue_requires_an_exon_between_introns(self, transcript, exons, info):
        events = verified_events(exons, info, transcript)
        assert missed_events(events)
        assignment = corrected_assignment(exons, [(transcript, events)], make_params(), info)
        assert assignment.corrected_exons == exons
        assert assignment.corrected_polya_info is info

    def test_keeps_read_with_unexplained_extra_intron(self):
        read_exons = [(150, 200), (300, 400), (450, 460)]
        missed = MatchEvent(MatchEventSubtype.terminal_exon_misalignment_right, (1, 1),
                            SupplementaryMatchConstants.missed_terminal_region)
        assert correct(read_exons, [("plus", [missed])], make_params()) == read_exons

    @pytest.mark.parametrize("transcript,exons,raw,expected", [
        ("plus", [(150, 200), (300, 400)], (401, -1, 396, -1), (509, -1, -1, -1)),
        ("minus", [(200, 300), (400, 450)], (-1, 199, -1, 204), (-1, 91, -1, -1)),
        ("minus", [(200, 300), (400, 450)], (-1, 199, -1, -1), (-1, 91, -1, -1)),
        ("plus", [(150, 200), (300, 400)], (-1, -1, 396, -1), (509, -1, -1, -1)),
        ("minus", [(200, 300), (400, 450)], (-1, -1, -1, 204), (-1, 91, -1, -1)),
    ])
    def test_tail_coordinates_after_rescue(self, transcript: str, exons: Exons,
                                          raw: tuple[int, ...], expected: tuple[int, ...]) -> None:
        info = PolyAInfo(*raw)
        events = verified_events(exons, info, transcript)
        assignment = corrected_assignment(exons, [(transcript, events)], make_params(), info)
        assert vars(assignment.corrected_polya_info) == vars(PolyAInfo(*expected))
        assert vars(assignment.polya_info) == vars(PolyAInfo(*raw))

    @pytest.mark.parametrize("transcript,exons,info,event_type,site,end", [
        ("plus", [(150, 200), (300, 400)], PolyAInfo(401, -1, -1, -1),
         MatchEventSubtype.correct_polya_site_right, 509, 508),
        ("minus", [(200, 300), (400, 450)], PolyAInfo(-1, 199, -1, -1),
         MatchEventSubtype.correct_polya_site_left, 91, 92),
        ("plus", [(150, 200), (300, 400)], PolyAInfo(-1, -1, 396, -1),
         MatchEventSubtype.correct_polya_site_right, 509, 508),
        ("minus", [(200, 300), (400, 450)], PolyAInfo(-1, -1, -1, 204),
         MatchEventSubtype.correct_polya_site_left, 91, 92),
    ])
    def test_rescued_site_and_inclusive_model_end(self, transcript, exons, info, event_type, site, end):
        events = verified_events(exons, info, transcript)
        assert [e.event_info for e in events if e.event_type == event_type] == [site]
        assignment = corrected_assignment(exons, [(transcript, events)], make_params(), info)
        assignment.strand = STRANDS[transcript]
        assignment.polyA_found = True
        counter = PolyACounter.__new__(PolyACounter)
        assert counter._extract_position(assignment) == site
        assert TranscriptEndProcessor._confirmed_polya_end(assignment, assignment.strand) == end

    @pytest.mark.parametrize("info", [PolyAInfo(401, -1, -1, -1), PolyAInfo(-1, -1, 396, -1)])
    def test_unrestored_end_keeps_original_tail(self, info: PolyAInfo) -> None:
        exons = [(150, 200), (300, 400)]
        events = verified_events(exons, info, "plus")
        assignment = corrected_assignment(exons, [("plus", events)], make_params(correct=False), info)
        assert assignment.corrected_polya_info is info
        other = verified_events(exons, info, "plus_long_end")
        assignment = corrected_assignment(exons, [("plus", events), ("plus_long_end", other)], make_params(), info)
        assert assignment.corrected_polya_info is info
