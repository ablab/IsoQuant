############################################################################
# Copyright (c) 2022-2026 University of Helsinki
# Copyright (c) 2021-2022 Saint Petersburg State University
# # All Rights Reserved
# See file LICENSE for details.
############################################################################

import bisect
import logging
import queue
from collections import defaultdict

from isoquant_lib.common import find_closest, overlaps

logger = logging.getLogger('IsoQuant')


class TerminalVertex:
    # Terminal (read-terminus) vertex type codes stored as tuple[0] in (code, position).
    # genomic-right (read-end) side:
    polya = -10        # confirmed 3' polyA (polyA tail)                (+ strand 3')
    read_end = -11     # bare read end (no tail / TSS evidence)
    tss_right = -12    # confirmed 5' TSS (TSS prediction)             (- strand 5')
    # genomic-left (read-start) side:
    polyt = -20        # confirmed 3' polyA (polyT tail)                (- strand 3')
    read_start = -21   # bare read start (no tail / TSS evidence)
    tss_left = -22     # confirmed 5' TSS (TSS prediction)             (+ strand 5')

    right = (polya, read_end, tss_right)   # genomic-right terminal vertices
    left = (polyt, read_start, tss_left)   # genomic-left terminal vertices


def is_terminal_vertex(v):
    return v[0] in TerminalVertex.right


def is_starting_vertex(v):
    return v[0] in TerminalVertex.left


class IntronCollector:
    def __init__(self, gene_info, delta=0):
        self.gene_info = gene_info
        self.known_introns = set(self.gene_info.intron_profiles.features)
        self.delta = delta
        # all intron counts
        # clustered intron counts
        self.clustered_introns = defaultdict(int)
        # how introns were corrected after clustering
        self.intron_correction_map = {}
        self.discarded_introns = set()

    def collect_introns(self, read_assignments):
        all_introns = defaultdict(int)
        for assignment in read_assignments:
            if not assignment.corrected_introns or assignment.multimapper:
                continue
            for intron in assignment.corrected_introns:
                all_introns[intron] += 1
        return all_introns

    def construct_similar_intron_map(self, all_introns):
        ordered_introns = sorted(all_introns.keys())
        similar_intron_map = defaultdict(list)
        # create a dict of similar introns
        for i, intron in enumerate(ordered_introns):
            j = i + 1
            while j < len(ordered_introns) and abs(ordered_introns[j][0] - intron[0]) <= self.delta:
                if abs(ordered_introns[j][1] - intron[1]) <= self.delta:
                    similar_intron_map[intron].append(ordered_introns[j])
                    similar_intron_map[ordered_introns[j]].append(intron)
                j += 1
        return similar_intron_map

    def cluster_introns(self, all_introns, min_count):
        similar_intron_map = self.construct_similar_intron_map(all_introns)
        introns_sorted_by_counts = sorted([(v, k) for k, v in all_introns.items()], reverse=True)
        for count, intron in introns_sorted_by_counts:
            if intron in self.known_introns:
                # known intron is always added as trustworthy
                self.clustered_introns[intron] = count
            elif intron in similar_intron_map:
                # intron has a similar intron
                similar_introns = []
                for similar_intron in similar_intron_map[intron]:
                    if similar_intron in self.clustered_introns:
                        # if similar intron was already added to the cluster with the higher count
                        similar_introns.append((count, similar_intron))

                if similar_introns:
                    # take the best one as a substitute
                    substitute_intron = sorted(similar_introns, reverse=True)[0]
                    self.clustered_introns[substitute_intron[1]] += substitute_intron[0]
                    self.intron_correction_map[intron] = substitute_intron[1]
                else:
                    # no introns were found
                    self.clustered_introns[intron] = count
            elif count < min_count:
                self.discarded_introns.add(intron)
                continue
            else:
                self.clustered_introns[intron] = count

    def process(self, read_assignments, min_count):
        logger.debug("Processing introns")
        all_introns = self.collect_introns(read_assignments)
        logger.debug(all_introns)
        self.cluster_introns(all_introns, min_count)
        logger.debug(self.clustered_introns)

    def add_substitute(self, original_intron, substitute_intron):
        self.clustered_introns[substitute_intron] += self.clustered_introns[original_intron]
        del self.clustered_introns[original_intron]
        self.intron_correction_map[original_intron] = substitute_intron

    def discard(self, intron):
        self.discarded_introns.add(intron)
        if intron in self.clustered_introns:
            del self.clustered_introns[intron]

    def substitute(self, v):
        if v in self.intron_correction_map:
            v = self.intron_correction_map[v]
        return v

    def simplify_correction_map(self):
        all_introns = sorted(self.intron_correction_map.keys())
        to_remove = set()
        for intron in all_introns:
            subs = self.intron_correction_map[intron]
            if subs in self.discarded_introns:
                to_remove.add(intron)
                continue
            if subs not in self.intron_correction_map:
                continue
            while subs in self.intron_correction_map:
                subs = self.intron_correction_map[subs]
            if subs in self.discarded_introns:
                to_remove.add(intron)
                continue
            self.intron_correction_map[intron] = subs

        for intron in to_remove:
            self.discard(intron)
            del self.intron_correction_map[intron]


class IntronGraph:
    def __init__(self, params, gene_info, read_assignments,
                 polya_predictions: list[tuple[str, int]] | None = None,
                 tss_predictions: list[tuple[str, int]] | None = None):
        self.params = params
        self.gene_info = gene_info
        self.read_assignments = read_assignments

        # Predicted polyA / TSS sites for this gene as (transcript_id, genomic
        # position), reused from the per-gene terminal-position counters.
        # Clustering stays the terminal-vertex SOURCE; these only refine vertex
        # coordinates (snap to the nearest predicted site). None when
        # unavailable (no annotation for polyA, no --fl_data for TSS) -> no
        # refinement, pure clustering. The transcript id matters because a gene
        # block spans several genes on both strands: a prediction is admitted
        # only on its own transcript's terminal intron for the side in question
        # (see _admissible_predictions).
        self.polya_predictions = polya_predictions
        self.tss_predictions = tss_predictions
        # Every predicted TSS in the block, whichever transcript it was predicted for: a read 5' end
        # at one of them is a transcription start (or a reproducible alignment start, e.g. a first exon
        # behind a long intron left unaligned) rather than a random truncation point.
        self.predicted_tss_positions: list[int] = \
            sorted({int(position) for _, position in tss_predictions}) if tss_predictions else []

        self.incoming_edges = defaultdict(set)
        self.outgoing_edges = defaultdict(set)
        self.intron_collector = IntronCollector(gene_info, params.delta)
        self.max_coverage = 0
        self.edge_weights = defaultdict(int)

        self.starting_known_positions = defaultdict(list)
        self.terminal_known_positions = defaultdict(list)
        for t, introns in self.gene_info.all_isoforms_introns.items():
            if not introns:
                continue
            self.starting_known_positions[introns[0]].append(self.gene_info.all_isoforms_exons[t][0][0])
            self.terminal_known_positions[introns[-1]].append(self.gene_info.all_isoforms_exons[t][-1][1])

        # logger.debug("Collecting introns for %s" % self.gene_info.gene_db_list[0].id)
        self.intron_collector.process(read_assignments, self.params.min_novel_intron_count)
        self.construct()
        if self.params.debug:
            self.print_graph()
        self.simplify()
        self.attach_terminal_positions()
        if self.params.debug:
            self.print_graph()

    def add_edge(self, v1, v2):
        if v1 in self.intron_collector.intron_correction_map:
            v1 = self.intron_collector.intron_correction_map[v1]
        if v2 in self.intron_collector.intron_correction_map:
            v2 = self.intron_collector.intron_correction_map[v2]
        self.outgoing_edges[v1].add(v2)
        self.incoming_edges[v2].add(v1)
        self.edge_weights[(v1, v2)] += 1

    def is_isolated(self, v):
        return not self.outgoing_edges[v] and not self.incoming_edges[v]

    def is_monointron(self, v):
        no_outgoing = not self.outgoing_edges[v] or \
                      (all(is_terminal_vertex(x) for x in self.outgoing_edges[v]))
        no_incoming = not self.incoming_edges[v] or (
            all(is_starting_vertex(x) for x in self.incoming_edges[v]))
        return no_incoming and no_outgoing

    def signleton_dead_end(self, v):
        path = set()
        while self.intron_collector.clustered_introns[v] == 1:
            path.add(v)
            if len(self.outgoing_edges[v]) != 1:
                break
            v = list(self.outgoing_edges[v])[0]

        if len(self.outgoing_edges[v]) == 0:
            return path
        return set()

    def signleton_dead_start(self, v):
        path = set()
        while self.intron_collector.clustered_introns[v] == 1:
            path.add(v)
            if len(self.incoming_edges[v]) != 1:
                break
            v = list(self.incoming_edges[v])[0]

        if len(self.incoming_edges[v]) == 0:
            return path
        return set()

    def get_outgoing(self, intron, v_type=None):
        res = []
        if intron not in self.outgoing_edges:
            return res
        if v_type is None:
            for v in self.outgoing_edges[intron]:
                if v[0] >= 0:
                    res.append(v)
        else:
            for v in self.outgoing_edges[intron]:
                if v[0] == v_type:
                    res.append(v)
        return sorted(res)

    def get_incoming(self, intron, v_type=None):
        res = []
        if intron not in self.incoming_edges:
            return res
        if v_type is None:
            for v in self.incoming_edges[intron]:
                if v[0] >= 0:
                    res.append(v)
        else:
            for v in self.incoming_edges[intron]:
                if v[0] == v_type:
                    res.append(v)
        return sorted(res)

    # merge vertex to its substitute, remove if isolated
    def collapse_vertex(self, to_collapse, substitute_vertex):
        self.outgoing_edges[substitute_vertex].update(self.outgoing_edges[to_collapse])
        for i in self.outgoing_edges[to_collapse]:
            self.incoming_edges[i].remove(to_collapse)
            self.incoming_edges[i].add(substitute_vertex)

        self.incoming_edges[substitute_vertex].update(self.incoming_edges[to_collapse])
        for i in self.incoming_edges[to_collapse]:
            self.outgoing_edges[i].remove(to_collapse)
            self.outgoing_edges[i].add(substitute_vertex)

        self.intron_collector.add_substitute(to_collapse, substitute_vertex)

    def construct(self):
        logger.debug("Constructing for %d" % self.gene_info.start)
        for assignment in self.read_assignments:
            if assignment.multimapper or any(intron in self.intron_collector.discarded_introns for intron in assignment.corrected_introns):
                continue

            for i in range(len(assignment.corrected_introns) - 1):
                intron1 = assignment.corrected_introns[i]
                intron2 = assignment.corrected_introns[i + 1]
                self.add_edge(intron1, intron2)

        self.max_coverage = max(self.intron_collector.clustered_introns.values()) if self.intron_collector.clustered_introns else 0

    def simplify(self):
        logger.debug("Simplifying graph")
        self.clean_tips_and_bulges()
        self.remove_singleton_dead_ends()
        self.remove_isolates()
        self.intron_collector.simplify_correction_map()

    def clean_tips_and_bulges(self):
        # check all outgoing edges
        to_remove = set()
        logger.debug("Removing outgoing tips and bulges")
        for current_intron in sorted(self.outgoing_edges.keys()):
            out_introns = self.outgoing_edges[current_intron]
            substitute_dict = self.collapse_vertex_set(out_introns)
            for i in sorted(substitute_dict.keys()):
                if i in to_remove:
                    continue
                to_remove.add(i)
                self.collapse_vertex(i, substitute_dict[i])

        for i in to_remove:
            del self.outgoing_edges[i]
            del self.incoming_edges[i]
        to_remove.clear()

        # check all incoming edges
        logger.debug("Removing incoming tips and bulges")
        for current_intron in sorted(self.incoming_edges.keys()):
            inc_introns = self.incoming_edges[current_intron]
            substitute_dict = self.collapse_vertex_set(inc_introns)
            for i in sorted(substitute_dict.keys()):
                if i in to_remove:
                    continue
                to_remove.add(i)
                self.collapse_vertex(i, substitute_dict[i])

        for i in to_remove:
            del self.outgoing_edges[i]
            del self.incoming_edges[i]

    def remove_singleton_dead_ends(self):
        to_clean = {}
        for current_intron in sorted(self.outgoing_edges.keys()):
            if self.intron_collector.clustered_introns[current_intron] < self.params.singleton_adjacent_cov:
                # singleton removal can only be used for high-covered introns
                continue
            # collect singleton paths (coverage 1, only one outgoing edge)
            outgoing_paths = [self.signleton_dead_end(i) for i in self.outgoing_edges[current_intron]]
            if any(len(p) == 0 for p in outgoing_paths):
                continue
            to_clean[current_intron] = set()
            for p in outgoing_paths:
                to_clean[current_intron].update(p)

        for intron in to_clean.keys():
            self.outgoing_edges[intron] = set()
            for i in to_clean[intron]:
                if i in self.outgoing_edges:
                    del self.outgoing_edges[i]
                if i in self.incoming_edges:
                    del self.incoming_edges[i]

        to_clean = {}
        for current_intron in sorted(self.incoming_edges.keys()):
            if self.intron_collector.clustered_introns[current_intron] < self.params.singleton_adjacent_cov:
                # singleton removal can only be used for high-covered introns
                continue
            incoming_paths = [self.signleton_dead_start(i) for i in self.incoming_edges[current_intron]]
            if any(len(p) == 0 for p in incoming_paths):
                continue
            to_clean[current_intron] = set()
            for p in incoming_paths:
                to_clean[current_intron].update(p)

        for intron in to_clean.keys():
            self.incoming_edges[intron] = set()
            for i in to_clean[intron]:
                if i in self.outgoing_edges:
                    del self.outgoing_edges[i]
                if i in self.incoming_edges:
                    del self.incoming_edges[i]

    def remove_isolates(self):
        to_remove = set()
        # check all isolated vertices
        isolated = set()
        logger.debug("Collapsing isolated introns")
        for intron in self.intron_collector.clustered_introns.keys():
            if self.is_isolated(intron):
                isolated.add(intron)
        substitute_dict = self.collapse_vertex_set(isolated)
        for i in sorted(substitute_dict.keys()):
            to_remove.add(i)
            self.collapse_vertex(i, substitute_dict[i])

        for i in to_remove:
            del self.outgoing_edges[i]
            del self.incoming_edges[i]
        to_remove.clear()
        # self.print_graph()

        # remove low covered isolated vertices
        logger.debug("Removing isolated introns")
        count_cutoff = self.params.min_novel_isolated_intron_abs
        for intron in isolated:
            if intron not in self.intron_collector.clustered_introns or intron in self.intron_collector.known_introns:
                # already removed or known
                continue
            if self.intron_collector.clustered_introns[intron] < count_cutoff:
                logger.debug("Removing isolated %s : %d" % (str(intron), self.intron_collector.clustered_introns[intron]))
                self.intron_collector.discard(intron)
                to_remove.add(intron)

        for i in to_remove:
            del self.outgoing_edges[i]
            del self.incoming_edges[i]

    def collapse_vertex_set(self, vertex_set):
        if len(vertex_set) <= 1:
            return {}

        approved_set = set()
        substitute_dict = {}
        known_introns = self.intron_collector.known_introns
        # get counts
        vertex_counts = sorted([(self.intron_collector.clustered_introns[i], i) for i in vertex_set], reverse=True)
        for count, vertex in vertex_counts:
            similar_vertices = []
            for i in sorted(approved_set):
                if vertex in known_introns and i in known_introns:
                    # two annotated introns a few bases apart (e.g. NAGNAG acceptors) are distinct
                    # splice sites, never alignment noise: merging them makes their isoforms
                    # thread to one graph path and one of the isoforms is lost
                    continue
                start_dist = abs(i[0] - vertex[0])
                end_dist = abs(i[1] - vertex[1])
                if start_dist < self.params.graph_clustering_distance and \
                        end_dist < self.params.graph_clustering_distance and \
                        count < self.intron_collector.clustered_introns[i] * self.params.graph_clustering_ratio:
                    # found similar intron among approved
                    similar_vertices.append((start_dist + end_dist, i))

            if not similar_vertices:
                # no similar introns
                approved_set.add(vertex)
            else:
                # selecting the most similar intron among approved
                substitute_vertex = sorted(similar_vertices)[0][1]
                substitute_dict[vertex] = substitute_vertex

        return substitute_dict

    def attach_terminal_positions(self):
        # logger.debug("Setting terminal positions paths for %s" % self.gene_info.gene_db_list[0].id)
        polya_ends, read_ends, polyt_starts, read_starts = self.collect_terminal_positions()
        introns = sorted(self.intron_collector.clustered_introns)
        self._attach_side(introns, polya_ends, read_ends, read_end=True)
        self._attach_side(introns, polyt_starts, read_starts, read_end=False)

    def _gene_terminal_introns(self, read_end: bool) -> dict:
        """gene_id -> the graph introns that are terminal, on this genomic side,
        for at least one of the gene's annotated isoforms."""
        gene_terminals = defaultdict(set)
        for transcript_id, transcript_introns in self.gene_info.all_isoforms_introns.items():
            if not transcript_introns:
                # mono-exon transcript: no intron to hang a terminal vertex on
                continue
            gene_id = self.gene_info.gene_id_map.get(transcript_id)
            if gene_id is None:
                continue
            terminal_intron = tuple(transcript_introns[-1] if read_end else transcript_introns[0])
            gene_terminals[gene_id].add(self.intron_collector.substitute(terminal_intron))
        return gene_terminals

    def _admissible_predictions(self, introns: list,
                                predictions: list[tuple[str, int]] | None,
                                read_end: bool, is_polya: bool = False) -> dict:
        """Map each graph intron to the predicted terminal positions it may use.

        A prediction was computed for one reference transcript, but a gene block
        spans several genes (usually both strands), so the raw position list is
        shared by every intron in the block -- that is how a neighbouring gene's
        TSS could be attached as a terminal vertex of an unrelated transcript
        (issue #415: RAG1's TSS landing on TRAF6's last intron).

        A prediction is admitted for intron I on this genomic side only when I is
        a terminal intron, on that side, of some isoform of the prediction's own
        GENE: the last intron for the genomic-right side, the first for the
        genomic-left one. Gene rather than transcript scope, because reads are
        assigned to one reference isoform while the site itself is usually shared
        by its siblings, whose terminal introns differ -- restricting to the
        predicting transcript alone discards those legitimate matches (measurably
        so on dense overlapping isoform sets such as SIRVs).

        The side rule is purely positional and needs no strand test: a '+'
        transcript's TSS is genomic-left and so can only ever match via a first
        intron, a '-' transcript's via a last one. Reference introns are mapped
        through the collector's correction map because graph introns are
        clustered.
        """
        admissible = defaultdict(set)
        if not predictions:
            return defaultdict(list)
        intron_set = set(introns)
        gene_terminals = self._gene_terminal_introns(read_end)
        for transcript_id, position in predictions:
            # Graph vertices are inclusive exon bases. TSS predictions already
            # use this convention, polyA/T predictions are one base outside.
            if is_polya:
                position += -1 if read_end else 1
            gene_id = self.gene_info.gene_id_map.get(transcript_id)
            if gene_id is None:
                continue
            for graph_intron in gene_terminals[gene_id]:
                if graph_intron not in intron_set:
                    continue
                # the terminal position must lie beyond the intron, inside the
                # isoform's terminal exon
                if read_end and position <= graph_intron[1]:
                    continue
                if not read_end and position >= graph_intron[0]:
                    continue
                admissible[graph_intron].add(int(position))
        return defaultdict(list, {k: sorted(v) for k, v in admissible.items()})

    def _attach_side(self, introns: list, polya_confirmed_positions: dict,
                     read_terminal_positions: dict, read_end: bool) -> None:
        # Clustering stays the vertex SOURCE (recall identical to the ad-hoc
        # method); the predicted polyA / TSS sites (reused from the per-gene
        # terminal-position counters) only REFINE vertex coordinates, so we
        # never emit fewer terminal vertices than clustering alone.

        # Predictions usable per intron on this side (see _admissible_predictions).
        polya_admissible = self._admissible_predictions(introns, self.polya_predictions, read_end, is_polya=True)
        tss_admissible = self._admissible_predictions(introns, self.tss_predictions, read_end)

        # Step 1: polyA / polyT confirmed terminal positions per intron.
        polya_positions = {}
        for intron in introns:
            clustered = self.cluster_polya_positions(polya_confirmed_positions[intron], intron, read_end)
            polya_positions[intron] = self._refine_positions(clustered, polya_admissible[intron])

        # Step 1.5: TSS-prediction-confirmed terminal positions. Symmetric to the
        # tail-confirmed polyA vertices above: a read terminus at a predicted TSS is
        # attached ALWAYS (no read-count cutoff), so a base-isoform TSS supported by
        # few reads keeps its own vertex instead of being absorbed into a dominant
        # alt-TSS peak. TSS is genomic-left for '+' and genomic-right for '-', so
        # tss_predictions are honoured on both sides; confirmed positions are pulled
        # out of the cutoff path. Inert without --fl_data (tss_predictions is None).
        # Only this intron's own transcript's TSS predictions are eligible, so a
        # neighbouring gene's site cannot spawn a vertex here.
        tss_positions = {}
        remaining_terminal_positions = {}
        for intron in introns:
            confirmed = {}
            remaining = {}
            intron_tss = tss_admissible[intron]
            for position, count in read_terminal_positions[intron].items():
                nearest, diff = (find_closest(position, intron_tss)
                                 if intron_tss else (None, None))
                if nearest is not None and diff <= self.params.apa_delta:
                    confirmed[nearest] = confirmed.get(nearest, 0) + count  # snap to prediction
                else:
                    remaining[position] = count
            tss_positions[intron] = confirmed
            remaining_terminal_positions[intron] = remaining

        # Step 2: per-intron read-end cutoff and the extra (non-polyA) positions.
        cutoffs = {}
        extra_positions = {}
        for intron in introns:
            clustered_polyas = polya_positions[intron]
            clustered_tss = tss_positions[intron]
            cutoff = self.params.terminal_position_abs
            # Confirmed termini on this side, whichever evidence confirmed them:
            # a polyA/polyT tail (per-read) or a TSS peak (per-transcript). Both
            # raise the cutoff for the leftover bare termini and both push the
            # "beyond the furthest confirmed site" boundary outward -- a read that
            # neither carries its own evidence nor extends past every confirmed
            # site is a truncated version of one of them, not a new terminus.
            confirmed = dict(clustered_polyas)
            for position, count in clustered_tss.items():
                confirmed[position] = confirmed.get(position, 0) + count
            if confirmed:
                cutoff = max(cutoff, max(confirmed.values()) * self.params.terminal_position_rel)
                extra = {}
                furthest = max(confirmed.keys()) if read_end else min(confirmed.keys())
                for position, count in remaining_terminal_positions[intron].items():
                    if read_end and position >= furthest + self.params.apa_delta:
                        extra[position] = count
                    elif not read_end and position <= furthest - self.params.apa_delta:
                        extra[position] = count
            else:
                extra = remaining_terminal_positions[intron]

            neighbors = self.outgoing_edges if read_end else self.incoming_edges
            if intron in neighbors and len(neighbors[intron]) > 0:
                # intron has neighboring edges -> hard cutoff relative to their coverage
                neighboring_cov = max(self.intron_collector.clustered_introns[i] for i in neighbors[intron])
                cutoff = max(cutoff, neighboring_cov * self.params.terminal_internal_position_rel)

            cutoffs[intron] = cutoff
            extra_positions[intron] = extra

        # Step 3: read-end / TSS terminal positions per intron. Refine toward
        # the prediction set for THIS genomic side: polyA (3') for read ends
        # (read_end=True), TSS (5') for read starts (read_end=False). Using TSS
        # for both sides would snap 3' read ends onto 5' sites.
        terminal_admissible = polya_admissible if read_end else tss_admissible
        terminal_positions = {}
        for intron in introns:
            clustered = self.cluster_terminal_positions(extra_positions[intron],
                                                        read_end=read_end, cutoff=cutoffs[intron])
            terminal_positions[intron] = self._refine_positions(clustered, terminal_admissible[intron])

        # Step 4: attach terminal vertices.
        polya_vertex = TerminalVertex.polya if read_end else TerminalVertex.polyt
        read_vertex = TerminalVertex.read_end if read_end else TerminalVertex.read_start
        tss_vertex = TerminalVertex.tss_right if read_end else TerminalVertex.tss_left
        edges = self.outgoing_edges if read_end else self.incoming_edges
        for intron in introns:
            for pos in polya_positions[intron].keys():
                edges[intron].add((polya_vertex, pos))
            for pos in tss_positions[intron].keys():
                edges[intron].add((tss_vertex, pos))
            for pos in terminal_positions[intron].keys():
                edges[intron].add((read_vertex, pos))

    def _refine_positions(self, clustered: dict[int, int],
                          predicted_positions: list[int] | None) -> dict[int, int]:
        # Snap each clustered terminal position to the nearest predicted polyA /
        # TSS site within apa_delta. Keeps every clustering vertex (recall-safe),
        # only nudging coordinates toward the predicted site.
        if not clustered or not predicted_positions:
            return clustered
        refined = {}
        for pos, count in clustered.items():
            nearest, diff = find_closest(pos, predicted_positions)
            new_pos = nearest if (nearest is not None and diff <= self.params.apa_delta) else pos
            refined[new_pos] = refined.get(new_pos, 0) + count
        return refined

    def collect_terminal_positions(self):
        polya_ends = defaultdict(lambda: defaultdict(int))
        read_ends = defaultdict(lambda: defaultdict(int))
        polyt_starts = defaultdict(lambda: defaultdict(int))
        read_starts = defaultdict(lambda: defaultdict(int))
        # trusted 5' ends inside an exon that other reads splice into (alternative first exon,
        # read-through transcript upstream)
        internal_read_ends = defaultdict(lambda: defaultdict(int))
        internal_read_starts = defaultdict(lambda: defaultdict(int))

        for assignment in self.read_assignments:
            if assignment.multimapper or not assignment.corrected_introns:
                continue
            if any(intron in self.intron_collector.discarded_introns for intron in
                   assignment.corrected_introns):
                continue

            starting_intron = self.intron_collector.substitute(assignment.corrected_introns[0])
            read_start = assignment.corrected_exons[0][0]
            if read_start >= starting_intron[0]:
                # corner case when substituted intron appears to be shifted to the left
                continue
            polyt_detected = assignment.strand == '-' and \
                (assignment.polya_info.external_polyt_pos != -1 or
                 assignment.polya_info.internal_polyt_pos != -1)
            if polyt_detected:
                polyt_starts[starting_intron][read_start] += 1
            elif not self.is_start_internal(starting_intron, read_start):
                read_starts[starting_intron][read_start] += 1
            elif assignment.strand == '+' and \
                    self.is_trusted_five_prime(starting_intron, read_start, is_genomic_forward=True):
                if self.five_prime_vertex_limit(starting_intron, read_start, is_genomic_forward=True) is None:
                    # inside the exon only by rare novel introns
                    read_starts[starting_intron][read_start] += 1
                else:
                    internal_read_starts[starting_intron][read_start] += 1

            terminating_intron = self.intron_collector.substitute(assignment.corrected_introns[-1])
            read_end = assignment.corrected_exons[-1][1]
            if read_end <= terminating_intron[1]:
                # corner case when substituted intron appears to be shifted to the right
                continue
            polya_detected = assignment.strand == '+' and \
                (assignment.polya_info.external_polya_pos != -1 or
                 assignment.polya_info.internal_polya_pos != -1)
            if polya_detected:
                polya_ends[terminating_intron][read_end] += 1
            elif not self.is_end_internal(terminating_intron, read_end):
                read_ends[terminating_intron][read_end] += 1
            elif assignment.strand == '-' and \
                    self.is_trusted_five_prime(terminating_intron, read_end, is_genomic_forward=False):
                if self.five_prime_vertex_limit(terminating_intron, read_end, is_genomic_forward=False) is None:
                    read_ends[terminating_intron][read_end] += 1
                else:
                    internal_read_ends[terminating_intron][read_end] += 1

        # an intron gets one read start/end vertex, at the outermost terminus; trusted 5' ends inside the exon
        # make it only when no read starts (ends) outside the exon, since they are never threaded to a vertex
        # past the annotated or well-supported intron entering (leaving) the exon (five_prime_vertex_limit)
        for intron, positions in internal_read_starts.items():
            if intron not in read_starts:
                read_starts[intron] = positions
        for intron, positions in internal_read_ends.items():
            if intron not in read_ends:
                read_ends[intron] = positions

        # self.print_terminal(read_starts, "Read starts")
        # self.print_terminal(polyt_starts, "Read polyT")
        # self.print_terminal(read_ends, "Read ends")
        # self.print_terminal(polya_ends, "Read polyA")

        return polya_ends, read_ends, polyt_starts, read_starts

    def cluster_polya_positions(self, position_dict, intron, read_end):
        clustered_counts = {}
        if not position_dict:
            return clustered_counts

        known_positions = self.terminal_known_positions[intron] if read_end else self.starting_known_positions[intron]
        while position_dict:
            best_pair = max(position_dict.items(), key=lambda x: x[1])
            top_position = best_pair[0]
            nearest_position, diff_to_nearest_position = find_closest(top_position, known_positions)
            if nearest_position and diff_to_nearest_position <= self.params.apa_delta:
                logger.debug("Using reference TSS/TES: %d -> %d" % (top_position, nearest_position))
                top_position = nearest_position
            if read_end:
                assert top_position > intron[1]
            else:
                assert top_position < intron[0]
            total_count = 0
            for pos in range(top_position - self.params.apa_delta, top_position + self.params.apa_delta + 1):
                if pos in position_dict:
                    total_count += position_dict[pos]
                    del position_dict[pos]
            clustered_counts[top_position] = total_count

        max_count = max(clustered_counts.values())
        if max_count == self.params.terminal_position_abs:
            return clustered_counts
        cutoff = max(max_count * self.params.terminal_position_rel, self.params.terminal_position_abs)
        result = {}
        for k, v in clustered_counts.items():
            if v >= cutoff:
                result[k] = v
        return result

    def cluster_terminal_positions(self, position_dict, read_end, cutoff=0):
        # simple solution for now
        if not position_dict:
            return {}

        total_count = sum(position_dict.values())
        pos = max(position_dict.keys()) if read_end else min(position_dict.keys())
        if total_count < cutoff:
            return {}
        return {pos: total_count}

    def is_at_predicted_tss(self, position: int) -> bool:
        # TSS predictions exist only with --fl_data
        i = bisect.bisect_left(self.predicted_tss_positions, position)
        return any(abs(self.predicted_tss_positions[j] - position) <= self.params.apa_delta
                   for j in (i - 1, i) if 0 <= j < len(self.predicted_tss_positions))

    def is_trusted_five_prime(self, intron: tuple[int, int], position: int, is_genomic_forward: bool) -> bool:
        # a 5' end at a predicted TSS is a transcription start; with --fl_data so is any other 5' end,
        # except near the acceptor of an annotated or well-supported intron entering this exon, where reads
        # whose short first exon was soft-clipped by the aligner start;
        # is_genomic_forward: '+' strand read, its 5' end is the read start (smaller coordinate),
        # otherwise '-' strand read, its 5' end is the read end
        if self.is_at_predicted_tss(position):
            return True
        if not getattr(self.params, 'fl_data', False):
            return False
        for v in self.supported_neighbours(intron, is_genomic_forward):
            acceptor = v[1] + 1 if is_genomic_forward else v[0] - 1
            if abs(position - acceptor) <= self.params.apa_delta:
                return False
        return True

    def supported_neighbours(self, intron: tuple[int, int], is_genomic_forward: bool) -> list[tuple[int, int]]:
        # annotated or well-supported introns entering (is_genomic_forward) or leaving the exon next to intron;
        # rare novel introns are alignment noise and do not bound the exon
        collector = self.intron_collector
        min_coverage = max(self.params.min_novel_count,
                           self.params.min_novel_count_rel * collector.clustered_introns[intron])
        neighbours = self.get_incoming(intron) if is_genomic_forward else self.get_outgoing(intron)
        return [v for v in neighbours if v in collector.known_introns or collector.clustered_introns[v] >= min_coverage]

    def five_prime_vertex_limit(self, intron: tuple[int, int], position: int,
                                is_genomic_forward: bool) -> int | None:
        # a trusted 5' end inside the exon that a supported intron enters (leaves) takes only a vertex inside
        # that exon: the outermost vertex position it may take, with the bound of is_start_internal
        # (is_end_internal); None when no supported intron makes the end internal
        boundaries = [v[1] if is_genomic_forward else v[0]
                      for v in self.supported_neighbours(intron, is_genomic_forward)]
        if not boundaries:
            return None
        if is_genomic_forward:
            limit = min(boundaries) - self.params.delta
            return limit if position >= limit else None
        limit = max(boundaries) + self.params.delta
        return limit if position <= limit else None

    def is_start_internal(self, intron, read_start):
        is_internal = False
        # checking previous introns
        for inc in self.incoming_edges[intron]:
            if inc[1] - self.params.delta <= read_start:
                is_internal = True
                break
        return is_internal

    def is_end_internal(self, intron, read_end):
        is_internal = False
        # checking previous introns
        for out in self.outgoing_edges[intron]:
            if out[0] + self.params.delta >= read_end:
                is_internal = True
                break
        return is_internal

    def get_connected_component(self, path):
        intron_queue = queue.Queue()
        processed_set = set()
        for intron in path:
            if intron[0] < 0:
                continue
            intron_queue.put_nowait(intron)
            processed_set.add(intron)

        while not intron_queue.empty():
            intron = intron_queue.get_nowait()
            for i in self.outgoing_edges[intron]:
                if i[0] >= 0 and i not in processed_set:
                    processed_set.add(i)
                    intron_queue.put_nowait(i)
            for i in self.incoming_edges[intron]:
                if i[0] >= 0 and i not in processed_set:
                    processed_set.add(i)
                    intron_queue.put_nowait(i)
        return processed_set

    def get_max_component_coverage(self, path):
        component = self.get_connected_component(path)
        if not component:
            return 0
        return max(self.intron_collector.clustered_introns[i] for i in component)

    def get_overlapping_component_max_coverage(self, coordinates):
        processed_introns = set()
        all_vertices = set(self.outgoing_edges.keys())
        all_vertices.update(self.incoming_edges.keys())
        for intron in all_vertices:
            if intron in processed_introns:
                continue

            max_right_pos = intron[1]
            for v in self.outgoing_edges[intron]:
                if is_terminal_vertex(v):
                    max_right_pos = max(max_right_pos, v[1])
                else:
                    max_right_pos = max(max_right_pos, v[0])
            min_left_pos = intron[0]
            for v in self.incoming_edges[intron]:
                min_left_pos = min(min_left_pos, v[1])

            if overlaps(coordinates, (min_left_pos, max_right_pos)):
                processed_introns.update(self.get_connected_component([intron]))

        if not processed_introns:
            return 0
        return max(self.intron_collector.clustered_introns[i] for i in processed_introns)

    def print_graph(self):
        logger.debug("Printing graph")
        logger.debug("Vertices: %d, substituted: %d, discarded: %d" % (len(self.intron_collector.clustered_introns),
                                                                       len(self.intron_collector.intron_correction_map),
                                                                       len(self.intron_collector.discarded_introns)))
        logger.debug("Outgoing: %d, incoming %d" % (len(self.incoming_edges), len(self.outgoing_edges)))
        logger.debug("Discarded")
        logger.debug(self.intron_collector.discarded_introns)
        logger.debug("Collected")
        logger.debug(self.intron_collector.clustered_introns)
        logger.debug("Substituted")
        logger.debug(self.intron_collector.intron_correction_map)
        for intron in sorted(self.intron_collector.clustered_introns.keys()):
            logger.debug("Intron %s, count %d -> %s" % (str(intron), self.intron_collector.clustered_introns[intron],
                                                        ",".join([str(x) + ":" + str(self.edge_weights[(intron, x)])
                                                                  for x in self.outgoing_edges[intron]])))

        for intron in sorted(self.intron_collector.clustered_introns.keys()):
            logger.debug("Intron %s, count %d <- %s" % (str(intron), self.intron_collector.clustered_introns[intron],
                                                        ",".join([str(x) for x in self.incoming_edges[intron]])))

    def print_terminal(self, pos_dict, s=""):
        logger.debug(s)
        for intron in pos_dict:
            logger.debug("Intron %s -> %s" % (str(intron),
                                              ",".join([str(x) + ":" + str(pos_dict[intron][x])
                                                        for x in sorted(pos_dict[intron].keys())])))
