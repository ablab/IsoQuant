############################################################################
# Copyright (c) 2022-2026 University of Helsinki
# # All Rights Reserved
# See file LICENSE for details.
############################################################################

"""Unit tests for intron-graph terminal-vertex refinement
(``IntronGraph._refine_positions`` / ``_attach_side``) on branch
``transcript_model_ends``.

The graph is heavy to build, so the methods under test run on a bare instance
created with ``__new__`` plus the few attributes/stubs they touch.
"""

import types
from collections import defaultdict

from isoquant_lib.model_construction.intron_graph import IntronGraph, TerminalVertex


def _bare_graph(apa_delta=10, polya_predictions=None, tss_predictions=None,
                transcript_introns=None, gene_id_map=None):
    g = IntronGraph.__new__(IntronGraph)
    g.params = types.SimpleNamespace(
        apa_delta=apa_delta,
        terminal_position_abs=1,
        terminal_position_rel=0.0,
        terminal_internal_position_rel=0.0,
    )
    # Predictions are (transcript_id, position); admissibility resolves the
    # transcript to its gene and that gene's terminal introns.
    g.polya_predictions = polya_predictions
    g.tss_predictions = tss_predictions
    g.gene_info = types.SimpleNamespace(
        all_isoforms_introns=transcript_introns or {},
        gene_id_map=gene_id_map or {},
    )
    g.outgoing_edges = defaultdict(set)
    g.incoming_edges = defaultdict(set)
    return g


# -- _refine_positions --------------------------------------------------------

def test_refine_positions_snaps_within_delta():
    g = _bare_graph(apa_delta=10)
    assert g._refine_positions({105: 3}, [100, 500]) == {100: 3}


def test_refine_positions_leaves_when_far():
    g = _bare_graph(apa_delta=10)
    assert g._refine_positions({130: 3}, [100, 500]) == {130: 3}


def test_refine_positions_merges_counts_on_collision():
    g = _bare_graph(apa_delta=10)
    assert g._refine_positions({98: 2, 103: 5}, [100]) == {100: 7}


def test_refine_positions_identity_without_predictions():
    g = _bare_graph(apa_delta=10)
    assert g._refine_positions({105: 3}, None) == {105: 3}
    assert g._refine_positions({105: 3}, []) == {105: 3}


# -- _attach_side side-selection (regression for review fix #1) ----------------

def _one_gene_graph(intron, apa_delta=10, polya_predictions=None, tss_predictions=None):
    # Single gene G whose only isoform ends (both sides) at `intron`, so every
    # prediction of G is admissible on it.
    g = _bare_graph(apa_delta=apa_delta,
                    polya_predictions=polya_predictions,
                    tss_predictions=tss_predictions,
                    transcript_introns={"T": [intron]},
                    gene_id_map={"T": "G"})
    g.intron_collector = types.SimpleNamespace(clustered_introns={intron: 10},
                                               substitute=lambda v: v)
    return g


def test_attach_side_3prime_readend_refines_with_polya_not_tss():
    # read_end=True is the genomic 3' side: a TerminalVertex.read_end position must be
    # refined toward the polyA predictions, never the (5') TSS predictions.
    # Place the read-end cluster at 1005, equidistant from the exon end (polyA site 1001) and tss
    # (1010); the chosen target tells us which set was used.
    intron = (100, 200)
    g = _one_gene_graph(intron, apa_delta=10,
                        polya_predictions=[("T", 1001)], tss_predictions=[("T", 1010)])
    # No polyA-confirmed vertices; one read-end cluster at 1005.
    g.cluster_polya_positions = lambda positions, i, read_end: {}
    g.cluster_terminal_positions = lambda extra, read_end, cutoff: {1005: 4}

    polya_confirmed = {intron: {}}
    read_terminal = {intron: {1005: 4}}
    g._attach_side([intron], polya_confirmed, read_terminal, read_end=True)

    vertices = g.outgoing_edges[intron]
    assert (TerminalVertex.read_end, 1000) in vertices    # snapped to polyA prediction
    assert (TerminalVertex.read_end, 1010) not in vertices  # NOT the TSS prediction
    assert (TerminalVertex.read_end, 1005) not in vertices  # and it was refined, not left raw


def test_polyt_prediction_at_zero_refines_to_first_exon_base():
    intron = (100, 200)
    g = _one_gene_graph(intron, polya_predictions=[("T", 0)])
    g.cluster_polya_positions = lambda positions, i, read_end: {5: 4}
    g.cluster_terminal_positions = lambda extra, read_end, cutoff: {}
    g._attach_side([intron], {intron: {5: 4}}, {intron: {}}, read_end=False)
    assert g.incoming_edges[intron] == {(TerminalVertex.polyt, 1)}


# -- prediction admissibility (regression for issue #415) ----------------------

def test_attach_side_uses_own_gene_tss_prediction():
    # A TSS prediction of this intron's own gene creates a tss_right vertex for
    # the read termini that sit at it.
    intron = (100, 200)
    g = _one_gene_graph(intron, apa_delta=10, tss_predictions=[("T", 1000)])
    g.cluster_polya_positions = lambda positions, i, read_end: {}
    g.cluster_terminal_positions = lambda extra, read_end, cutoff: {}

    g._attach_side([intron], {intron: {}}, {intron: {1005: 2}}, read_end=True)
    assert (TerminalVertex.tss_right, 1000) in g.outgoing_edges[intron]


def test_attach_side_ignores_neighbouring_gene_tss_prediction():
    # Issue #415: a neighbouring gene's TSS (here RAG1's, next to TRAF6) must not
    # spawn a terminal vertex on this gene's intron -- it would sit past the
    # dominant read-end cluster and disqualify all of its reads in thread_ends.
    intron = (100, 200)
    g = _bare_graph(apa_delta=10, tss_predictions=[("OTHER_T", 1000)],
                    transcript_introns={"T": [intron], "OTHER_T": [(5000, 6000)]},
                    gene_id_map={"T": "G", "OTHER_T": "OTHER_G"})
    g.intron_collector = types.SimpleNamespace(clustered_introns={intron: 10},
                                               substitute=lambda v: v)
    g.cluster_polya_positions = lambda positions, i, read_end: {}
    g.cluster_terminal_positions = lambda extra, read_end, cutoff: {1005: 2}

    g._attach_side([intron], {intron: {}}, {intron: {1005: 2}}, read_end=True)
    vertices = g.outgoing_edges[intron]
    assert not any(v[0] == TerminalVertex.tss_right for v in vertices)
    # the reads stay in the ordinary clustering path instead
    assert (TerminalVertex.read_end, 1005) in vertices


def test_attach_side_accepts_sibling_isoform_tss_prediction():
    # Predictions are computed per reference isoform but a TSS is usually shared
    # by the gene's other isoforms, whose terminal introns differ -- a sibling's
    # terminal intron must still be able to use it.
    intron, sibling_intron = (100, 200), (100, 250)
    g = _bare_graph(apa_delta=10, tss_predictions=[("T2", 1000)],
                    transcript_introns={"T1": [intron], "T2": [sibling_intron]},
                    gene_id_map={"T1": "G", "T2": "G"})
    g.intron_collector = types.SimpleNamespace(clustered_introns={intron: 10},
                                               substitute=lambda v: v)
    g.cluster_polya_positions = lambda positions, i, read_end: {}
    g.cluster_terminal_positions = lambda extra, read_end, cutoff: {}

    g._attach_side([intron], {intron: {}}, {intron: {1005: 2}}, read_end=True)
    assert (TerminalVertex.tss_right, 1000) in g.outgoing_edges[intron]


def test_attach_side_drops_bare_termini_inward_of_a_confirmed_tss():
    # Symmetric to the polyA rule: a terminus that is neither confirmed itself
    # nor beyond every confirmed site on this side is a truncated version of one
    # of them, so it must not seed a bare read-end vertex of its own.
    intron = (100, 200)
    g = _one_gene_graph(intron, apa_delta=10, tss_predictions=[("T", 1000)])
    g.cluster_polya_positions = lambda positions, i, read_end: {}
    captured = {}

    def fake_cluster(extra, read_end, cutoff):
        captured["extra"] = dict(extra)
        return {}

    g.cluster_terminal_positions = fake_cluster
    # 1005 snaps to the TSS; 800 is inward of it; 1200 is a genuine extension.
    g._attach_side([intron], {intron: {}},
                   {intron: {1005: 6, 800: 4, 1200: 2}}, read_end=True)

    assert 800 not in captured["extra"]
    assert 1200 in captured["extra"]
    assert 1005 not in captured["extra"]  # consumed by the TSS bucket


def test_attach_side_tss_peak_raises_cutoff_for_bare_termini():
    intron = (100, 200)
    g = _one_gene_graph(intron, apa_delta=10, tss_predictions=[("T", 1000)])
    g.params.terminal_position_rel = 0.5
    g.cluster_polya_positions = lambda positions, i, read_end: {}
    captured = {}

    def fake_cluster(extra, read_end, cutoff):
        captured["cutoff"] = cutoff
        return {}

    g.cluster_terminal_positions = fake_cluster
    g._attach_side([intron], {intron: {}}, {intron: {1005: 6, 1200: 2}}, read_end=True)

    assert captured["cutoff"] == 3.0  # 6 reads at the TSS peak * 0.5


def test_attach_side_ignores_prediction_inside_the_intron():
    # A predicted position must lie beyond the intron, inside the terminal exon.
    intron = (100, 2000)
    g = _one_gene_graph(intron, apa_delta=10, tss_predictions=[("T", 1000)])
    g.cluster_polya_positions = lambda positions, i, read_end: {}
    g.cluster_terminal_positions = lambda extra, read_end, cutoff: {2005: 2}

    g._attach_side([intron], {intron: {}}, {intron: {2005: 2}}, read_end=True)
    assert not any(v[0] == TerminalVertex.tss_right for v in g.outgoing_edges[intron])


# -- collect_terminal_positions: trusted 5' ends (--fl_data) ------------------

INNER_INTRON = (1000, 2000)
UPSTREAM_INTRON = (400, 600)
DOWNSTREAM_INTRON = (2500, 2700)


def _terminal_graph(read_assignments, tss_positions, fl_data=False, upstream=UPSTREAM_INTRON,
                    downstream=DOWNSTREAM_INTRON, known_introns=(), coverage=None):
    # intron (1000, 2000) with an upstream intron entering it and a downstream one leaving it, so both
    # read termini below lie inside exons that other reads splice through; introns have 100 reads unless
    # coverage says otherwise
    g = _bare_graph(apa_delta=50)
    g.params.delta = 5
    g.params.fl_data = fl_data
    g.params.min_novel_count = 3
    g.params.min_novel_count_rel = 0.02
    g.read_assignments = read_assignments
    g.predicted_tss_positions = sorted(tss_positions)
    clustered_introns = defaultdict(int, {INNER_INTRON: 100, upstream: 100, downstream: 100})
    clustered_introns.update(coverage or {})
    g.intron_collector = types.SimpleNamespace(substitute=lambda v: v, discarded_introns=set(),
                                               known_introns=set(known_introns),
                                               clustered_introns=clustered_introns)
    g.incoming_edges[INNER_INTRON] = {upstream}
    g.outgoing_edges[INNER_INTRON] = {downstream}
    return g


def _terminal_read(strand: str):
    return types.SimpleNamespace(multimapper=False, strand=strand, corrected_introns=[INNER_INTRON],
                                 corrected_exons=[(700, 999), (2001, 2300)],
                                 polya_info=types.SimpleNamespace(external_polya_pos=-1, internal_polya_pos=-1,
                                                                  external_polyt_pos=-1, internal_polyt_pos=-1))


def _collect(strand: str, tss_positions=(), **graph_options):
    graph = _terminal_graph([_terminal_read(strand)], tss_positions, **graph_options)
    _, read_ends, _, read_starts = graph.collect_terminal_positions()
    return dict(read_starts[INNER_INTRON]), dict(read_ends[INNER_INTRON])


def test_is_at_predicted_tss():
    g = _terminal_graph([], [300, 900, 5000])
    assert g.is_at_predicted_tss(900) and g.is_at_predicted_tss(850) and g.is_at_predicted_tss(950)
    assert g.is_at_predicted_tss(260) and g.is_at_predicted_tss(5040)
    assert not g.is_at_predicted_tss(600) and not g.is_at_predicted_tss(5051) and not g.is_at_predicted_tss(0)
    assert not _terminal_graph([], []).is_at_predicted_tss(900)


def test_collect_terminal_positions_keeps_five_prime_ends_at_a_predicted_tss():
    # the prediction may belong to any transcript, e.g. reads whose first exons were left unaligned
    assert _collect('+', [690]) == ({700: 1}, {})   # 5' end kept, untailed 3' end still internal
    assert _collect('-', [2310]) == ({}, {2300: 1})


def test_collect_terminal_positions_drops_other_internal_termini():
    # without --fl_data only a predicted TSS makes a 5' end trusted
    for strand in ('+', '-'):
        assert _collect(strand) == ({}, {})
        # predictions further than apa_delta (50) away
        assert _collect(strand, [640, 2360]) == ({}, {})
    # a TSS prediction does not keep a 3' end
    assert _collect('-', [700]) == ({}, {})
    assert _collect('+', [2300]) == ({}, {})


def test_fl_data_internal_five_prime_ends_do_not_join_an_outer_cluster():
    # a read retaining the upstream (downstream) intron starts (ends) outside the exon: the intron's single
    # vertex sits at that terminus, and the trusted 5' ends inside the exon, never threaded to it, do not count
    outer = _terminal_read('+')
    outer.corrected_exons = [(300, 999), (2001, 2300)]
    _, _, _, read_starts = _terminal_graph([_terminal_read('+'), outer], [], fl_data=True).collect_terminal_positions()
    assert dict(read_starts[INNER_INTRON]) == {300: 1}
    outer = _terminal_read('-')
    outer.corrected_exons = [(700, 999), (2001, 2800)]
    _, read_ends, _, _ = _terminal_graph([_terminal_read('-'), outer], [], fl_data=True).collect_terminal_positions()
    assert dict(read_ends[INNER_INTRON]) == {2800: 1}


def test_fl_data_five_prime_ends_inside_an_exon_only_by_a_rare_intron_join_the_outer_cluster():
    # (SIRV108) a 1-read intron ends 5 bp before the 5' ends: they count as outside the exon
    outer = _terminal_read('+')
    outer.corrected_exons = [(689, 999), (2001, 2300)]
    graph = _terminal_graph([_terminal_read('+'), outer], [], fl_data=True, upstream=(400, 695),
                            coverage={(400, 695): 1})
    _, _, _, read_starts = graph.collect_terminal_positions()
    assert dict(read_starts[INNER_INTRON]) == {689: 1, 700: 1}
    outer = _terminal_read('-')
    outer.corrected_exons = [(700, 999), (2001, 2311)]
    graph = _terminal_graph([_terminal_read('-'), outer], [], fl_data=True, downstream=(2305, 2700),
                            coverage={(2305, 2700): 1})
    _, read_ends, _, _ = graph.collect_terminal_positions()
    assert dict(read_ends[INNER_INTRON]) == {2300: 1, 2311: 1}


# introns whose acceptors lie 19 bp from the read 5' ends: 681 vs 700 ('+'), 2319 vs 2300 ('-')
NEAR_UPSTREAM_INTRON = (400, 680)
NEAR_DOWNSTREAM_INTRON = (2320, 2700)


def _collect_near(strand: str, tss_positions=(), **graph_options):
    return _collect(strand, tss_positions, fl_data=True, upstream=NEAR_UPSTREAM_INTRON,
                    downstream=NEAR_DOWNSTREAM_INTRON, **graph_options)


def test_fl_data_keeps_five_prime_ends_away_from_acceptors():
    # acceptors 601 and 2499 are 99 and 199 bp away; untailed 3' ends stay internal
    assert _collect('+', fl_data=True) == ({700: 1}, {})
    assert _collect('-', fl_data=True) == ({}, {2300: 1})


def test_fl_data_drops_five_prime_ends_at_a_supported_acceptor():
    # a read whose short first exon was soft-clipped starts at the acceptor of the exon it skipped
    assert _collect_near('+') == ({}, {})
    assert _collect_near('-') == ({}, {})
    # an annotated intron counts whatever its coverage
    rare = {NEAR_UPSTREAM_INTRON: 1, NEAR_DOWNSTREAM_INTRON: 1}
    assert _collect_near('+', known_introns=[NEAR_UPSTREAM_INTRON], coverage=rare) == ({}, {})
    assert _collect_near('-', known_introns=[NEAR_DOWNSTREAM_INTRON], coverage=rare) == ({}, {})
    # a predicted TSS still wins
    assert _collect_near('+', [700]) == ({700: 1}, {})
    assert _collect_near('-', [2300]) == ({}, {2300: 1})


def test_fl_data_ignores_rare_novel_introns():
    # below min_novel_count (3)
    rare = {NEAR_UPSTREAM_INTRON: 2, NEAR_DOWNSTREAM_INTRON: 2}
    assert _collect_near('+', coverage=rare) == ({700: 1}, {})
    assert _collect_near('-', coverage=rare) == ({}, {2300: 1})
    # below min_novel_count_rel (2%) of the read's intron coverage
    relative = {INNER_INTRON: 1000, NEAR_UPSTREAM_INTRON: 10, NEAR_DOWNSTREAM_INTRON: 19}
    assert _collect_near('+', coverage=relative) == ({700: 1}, {})
    assert _collect_near('-', coverage=relative) == ({}, {2300: 1})
    relative = {INNER_INTRON: 1000, NEAR_UPSTREAM_INTRON: 20, NEAR_DOWNSTREAM_INTRON: 20}
    assert _collect_near('+', coverage=relative) == ({}, {})
    assert _collect_near('-', coverage=relative) == ({}, {})


def test_is_trusted_five_prime_window_is_apa_delta():
    for acceptor_offset, trusted in ((50, False), (51, True)):
        upstream = (400, 700 - acceptor_offset - 1)
        downstream = (2300 + acceptor_offset + 1, 2700)
        g = _terminal_graph([], [], fl_data=True, upstream=upstream, downstream=downstream)
        assert g.is_trusted_five_prime(INNER_INTRON, 700, is_genomic_forward=True) is trusted
        assert g.is_trusted_five_prime(INNER_INTRON, 2300, is_genomic_forward=False) is trusted
