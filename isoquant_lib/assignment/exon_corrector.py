############################################################################
# Copyright (c) 2022-2026 University of Helsinki
# Copyright (c) 2020-2022 Saint Petersburg State University
# # All Rights Reserved
# See file LICENSE for details.
############################################################################

import logging
from functools import partial

from isoquant_lib.common import equal_ranges, junctions_from_blocks, contains_well_inside
from .isoform_assignment import (ReadAssignmentType, MatchEventSubtype, SupplementaryMatchConstants, IsoformMatch,
                                 ReadAssignment)
from .long_read_profiles import OverlappingFeaturesProfileConstructor

logger = logging.getLogger('IsoQuant')


class ExonCorrector:
    def __init__(self, gene_info, params, chr_record):
        self.gene_info = gene_info
        self.chr_record = chr_record
        self.params = params
        self.delta = self.params.delta
        self.intron_profile_constructor = \
            OverlappingFeaturesProfileConstructor(self.gene_info.intron_profiles.features,
                                                  (self.gene_info.start, self.gene_info.end),
                                                  comparator=partial(equal_ranges, delta=self.params.delta))

    def correct_assigned_read(self, alignment_info, read_assignment):
        # A strand change can cause the same read to be assigned and corrected again.
        read_assignment.additional_attributes.pop("corrected_polya_pos", None)
        read_assignment.additional_attributes.pop("corrected_polyt_pos", None)
        if len(alignment_info.read_exons) == 1 or \
                read_assignment.assignment_type == ReadAssignmentType.noninformative or \
                not read_assignment.isoform_matches:
            return alignment_info.read_exons

        read_region, new_introns = self.correct_misalignments(alignment_info, read_assignment)
        if new_introns:
            corrected_exons = [(read_region[0], new_introns[0][0] - 1)]
            corrected_exons += junctions_from_blocks(new_introns)
            corrected_exons += [(new_introns[-1][1] + 1, read_region[1])]
        else:
            corrected_exons = [(read_region[0], read_region[1])]
        return corrected_exons

    def correct_fuzzy_junctions(self, alignment_info, read_assignment):
        intron_profile = alignment_info.combined_profile.read_intron_profile
        isoform_id = read_assignment.isoform_matches[0].assigned_transcript
        isofrom_profile = self.gene_info.intron_profiles.profiles[isoform_id]
        ref_introns = self.gene_info.intron_profiles.features

        # logger.debug("Correcting fuzzy junctions in the following profiles")
        # logger.debug(intron_profile.read_profile)
        # logger.debug(intron_profile.gene_profile)
        # logger.debug(isofrom_profile)

        new_introns = []
        read_pos, ref_pos = self.find_next(intron_profile, -1, -1)
        while read_pos < len(intron_profile.read_profile) and ref_pos < len(intron_profile.gene_profile):
            if isofrom_profile[ref_pos] != 1:
                # if intron match is ambiguous, we have to choose the one that belongs to the assigned isoform
                ref_pos += 1
            assert isofrom_profile[ref_pos] == 1

            read_intron = intron_profile.read_features[read_pos]
            ref_intron = ref_introns[ref_pos]
            assert equal_ranges(ref_intron, read_intron, self.delta)
            # TODO: check for reliability of splice sites
            new_introns.append(ref_intron)
            read_pos, ref_pos = self.find_next(intron_profile, read_pos, ref_pos)
        return (alignment_info.read_start, alignment_info.read_end), new_introns

    def find_next(self, intron_profile, read_pos, ref_pos):
        try:
            # first matched read intron
            read_pos = intron_profile.read_profile.index(1, read_pos + 1)
            # first matched isoform intron
            ref_pos = intron_profile.gene_profile.index(1, ref_pos + 1)
        except ValueError:
            read_pos = len(intron_profile.read_profile)
            ref_pos = len(intron_profile.gene_profile)
        return read_pos, ref_pos

    def correct_misalignments(self, alignment_info, read_assignment):
        event_map = {}
        has_missed_terminal_exons = False
        for e in read_assignment.isoform_matches[0].match_subclassifications:
            if e.read_region == SupplementaryMatchConstants.undefined_region:
                continue
            if e.read_region[0] == SupplementaryMatchConstants.absent_position:
                if e.read_region == SupplementaryMatchConstants.missed_terminal_region:
                    has_missed_terminal_exons = True
                elif e.event_type == MatchEventSubtype.fake_micro_intron_retention and \
                        self.params.correct_microintron_retention:
                    event_map[-e.read_region[1]-1] = e
            else:
                event_map[e.read_region[0]] = e

        intron_profile = alignment_info.combined_profile.read_intron_profile
        read_introns = intron_profile.read_features
        read_region = (alignment_info.read_start, alignment_info.read_end)
        isoform_id = read_assignment.isoform_matches[0].assigned_transcript
        isoform_region = self.gene_info.transcript_region(isoform_id)
        isoform_introns = self.gene_info.all_isoforms_introns[isoform_id]
        read_region, new_introns = self.process_events(alignment_info, event_map, read_region, read_introns,
                                                       isoform_region, isoform_introns)
        # Consensus is impossible if the first match has no missed terminal exon.
        if has_missed_terminal_exons and getattr(self.params, "correct_missed_terminal_exons", False):
            read_region, new_introns = self.add_missed_terminal_introns(read_assignment, read_region, new_introns)
        return read_region, new_introns

    @staticmethod
    def missed_terminal_intron_indices(match: IsoformMatch) -> tuple[list[int], list[int]]:
        # isoform introns the read lacks at its genomic left / right end, as found by read end verification
        left: list[int] = []
        right: list[int] = []
        for e in match.match_subclassifications:
            if e.read_region != SupplementaryMatchConstants.missed_terminal_region:
                continue
            if e.event_type == MatchEventSubtype.terminal_exon_misalignment_left:
                left.append(e.isoform_region[0])
            elif e.event_type == MatchEventSubtype.terminal_exon_misalignment_right:
                right.append(e.isoform_region[0])
        return sorted(left), sorted(right)

    def add_missed_terminal_introns(self, read_assignment: ReadAssignment, read_region: tuple[int, int],
                                    read_introns: list[tuple[int, int]]) -> tuple[tuple[int, int], list[tuple[int, int]]]:
        # The read's polyA/T, or the 5' end of a full-length read, sits at the inner end of the isoform's short
        # terminal exon(s), which the aligner clipped: add the isoform's terminal intron(s) and extend the read to the
        # isoform end.
        # Each corrected end must agree across all matches on both the introns and the terminal coordinate.
        missed_left: list[tuple[int, int]] | None = None
        missed_right: list[tuple[int, int]] | None = None
        isoform_region: tuple[int, int] | None = None
        for match in read_assignment.isoform_matches:
            if match.assigned_transcript is None:
                return read_region, read_introns
            left_indices, right_indices = self.missed_terminal_intron_indices(match)
            isoform_introns = self.gene_info.all_isoforms_introns[match.assigned_transcript]
            left = [isoform_introns[i] for i in left_indices]
            right = [isoform_introns[i] for i in right_indices]
            region = self.gene_info.transcript_region(match.assigned_transcript)
            if isoform_region is None:
                missed_left, missed_right = left, right
                isoform_region = region
            else:
                if left != missed_left or region[0] != isoform_region[0]:
                    missed_left = []
                if right != missed_right or region[1] != isoform_region[1]:
                    missed_right = []
            if not missed_left and not missed_right:
                return read_region, read_introns

        # process_events may already have removed fake terminal exons. Only trim any that remain,
        # and require at least one exonic base between the retained and restored introns.
        if missed_right:
            trim = self.remaining_fake_exons(read_assignment, MatchEventSubtype.fake_terminal_exon_right)
            kept_introns = read_introns[:-trim] if trim else read_introns
            exon_start = kept_introns[-1][1] + 1 if kept_introns else read_region[0]
            if exon_start < missed_right[0][0]:
                read_introns = kept_introns + missed_right
                read_region = (read_region[0], isoform_region[1])
                if all(m.transcript_strand == "+" for m in read_assignment.isoform_matches):
                    read_assignment.set_additional_attribute("corrected_polya_pos", read_region[1] + 1)
            else:
                logger.debug("Missed terminal introns %s are inconsistent with read introns %s" %
                             (str(missed_right), str(read_introns)))
        if missed_left:
            trim = self.remaining_fake_exons(read_assignment, MatchEventSubtype.fake_terminal_exon_left)
            kept_introns = read_introns[trim:]
            exon_end = kept_introns[0][0] - 1 if kept_introns else read_region[1]
            if exon_end > missed_left[-1][1]:
                read_introns = missed_left + kept_introns
                read_region = (isoform_region[0], read_region[1])
                if all(m.transcript_strand == "-" for m in read_assignment.isoform_matches):
                    read_assignment.set_additional_attribute("corrected_polyt_pos", read_region[0] - 1)
            else:
                logger.debug("Missed terminal introns %s are inconsistent with read introns %s" %
                             (str(missed_left), str(read_introns)))
        return read_region, read_introns

    def remaining_fake_exons(self, read_assignment: ReadAssignment, event_type: MatchEventSubtype) -> int:
        if self.params.correct_fake_terminal_exons:
            return 0
        # Only discard terminal exons identified as fake by every assigned transcript.
        return min(sum(e.event_type == event_type for e in match.match_subclassifications)
                   for match in read_assignment.isoform_matches)

    def process_events(self, alignment_info, event_map, read_region, read_introns, isoform_region, isoform_introns):
        if self.params.correct_fuzzy_junctions:
            # logger.debug("*** Correcting fuzzy junctions")
            potential_introns = self.intron_profile_constructor.match_genomic_features(read_introns)
            # logger.debug(potential_introns)
            corrected_introns = []
            assert len(potential_introns) == len(read_introns)
            for i in range(len(read_introns)):
                read_intron = read_introns[i]
                ref_intron = potential_introns[i]

                if read_intron[0] == ref_intron[0]:
                    left_site = read_intron[0]
                    # logger.debug("Equal left sites %d" % read_intron[0])
                else:
                    start = min(read_intron[0], ref_intron[0])
                    end = max(read_intron[0], ref_intron[0]) - 1
                    # logger.debug("Unequal left sites %d - %d" % (start, end))
                    indel_count, mm_count = alignment_info.get_error_count(start, end, intron_index=i,
                                                                           left_site=True, chr_record=self.chr_record)
                    # TODO: check condition
                    left_site = read_intron[0] if indel_count == 0 and mm_count <= 1 else ref_intron[0]
                    # logger.debug("Errors: %d, %d; res: %d" % (indel_count, mm_count, left_site))

                if read_intron[1] == ref_intron[1]:
                    right_site = read_intron[1]
                    # logger.debug("Equal right sites %d" % right_site)
                else:
                    start = min(read_intron[1], ref_intron[1]) + 1
                    end = max(read_intron[1], ref_intron[1])
                    # logger.debug("Unequal right sites %d - %d" % (start, end))
                    indel_count, mm_count = alignment_info.get_error_count(start, end, intron_index=i,
                                                                           left_site=False, chr_record=self.chr_record)
                    # TODO: check condition
                    right_site = read_intron[1] if indel_count == 0 and mm_count <= 1 else ref_intron[1]
                    # logger.debug("Errors: %d, %d; res: %d" % (indel_count, mm_count, left_site))

                corrected_introns.append((left_site, right_site))
        else:
            corrected_introns = read_introns

        assert len(corrected_introns) == len(read_introns)
        # logger.debug(read_introns)
        # logger.debug(corrected_introns)

        corrected_read_region = read_region
        new_introns = []
        i = 0

        while i < len(corrected_introns):
            if -i-1 in event_map:
                # special case for fake IR
                # logger.debug(event_map[-i-1].isoform_region)
                new_introns.append(isoform_introns[event_map[-i-1].isoform_region[0]])

            if i not in event_map:
                # TODO: check for reliability of splice sites
                new_introns.append(corrected_introns[i])
                i += 1
                continue

            misalignment_set = []
            if self.params.correct_intron_shifts:
                misalignment_set.append(MatchEventSubtype.intron_shift)
            if self.params.correct_skipped_exons:
                misalignment_set.append(MatchEventSubtype.exon_misalignment)

            event = event_map[i]
            if event.event_type == MatchEventSubtype.fake_terminal_exon_left and \
                    self.params.correct_fake_terminal_exons:
                assert event.read_region[0] == event.read_region[1]
                # fake terminal exon, skip it
                corrected_read_region = (read_introns[event.read_region[0]][1]+1, corrected_read_region[1])
            elif event.event_type == MatchEventSubtype.fake_terminal_exon_right and \
                    self.params.correct_fake_terminal_exons:
                assert event.read_region[0] == event.read_region[1]
                # fake terminal exon, skip it
                corrected_read_region = (corrected_read_region[0], read_introns[event.read_region[0]][0]-1)
            elif event.event_type == MatchEventSubtype.terminal_exon_misalignment_left and \
                    self.params.correct_terminal_exons:
                new_introns.append(isoform_introns[event.isoform_region[0]])
                corrected_read_region = (isoform_region[0], corrected_read_region[1])
            elif event.event_type == MatchEventSubtype.terminal_exon_misalignment_right and \
                    self.params.correct_terminal_exons:
                new_introns.append(isoform_introns[event.isoform_region[0]])
                corrected_read_region = (corrected_read_region[0], isoform_region[1])
            elif event.event_type in misalignment_set and \
                    contains_well_inside(read_region, (isoform_introns[event.isoform_region[0]][0],
                                                       isoform_introns[event.isoform_region[1]][1]), self.params.delta):
                # misalignments but inside read region
                assert event.read_region[0] == event.read_region[1]
                new_introns += [isoform_introns[i] for i in range(event.isoform_region[0], event.isoform_region[1] + 1)]
            elif event.event_type in {MatchEventSubtype.extra_intron_known,
                                      MatchEventSubtype.intron_alternation_known,
                                      MatchEventSubtype.intron_migration,
                                      MatchEventSubtype.exon_skipping_known,
                                      MatchEventSubtype.exon_merge_known,
                                      MatchEventSubtype.terminal_exon_shift_known,
                                      MatchEventSubtype.mutually_exclusive_exons_known,
                                      MatchEventSubtype.exon_gain_known,
                                      MatchEventSubtype.exon_detach_known,
                                      MatchEventSubtype.alternative_structure_known,
                                      MatchEventSubtype.alternative_structure_novel}:
                # add corrected read intron
                new_introns += [corrected_introns[i] for i in range(event.read_region[0], event.read_region[1] + 1)]
            else:
                # add as is
                new_introns += [read_introns[i] for i in range(event.read_region[0], event.read_region[1] + 1)]

            i = event.read_region[1] + 1

        return corrected_read_region, new_introns
