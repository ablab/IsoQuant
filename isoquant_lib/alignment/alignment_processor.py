############################################################################
# Copyright (c) 2024-2026 University of Helsinki
# # All Rights Reserved
# See file LICENSE for details.
############################################################################

import logging
import math
from typing import Dict, Optional
from collections import defaultdict
from queue import PriorityQueue

from isoquant_lib.common import interval_len, junctions_from_blocks, overlaps
from isoquant_lib.gene_info import GeneInfo, StrandDetector
from isoquant_lib.assignment.long_read_assigner import LongReadAssigner
from isoquant_lib.assignment.long_read_profiles import CombinedProfileConstructor
from isoquant_lib.assignment.isoform_assignment import (
    IsoformMatch,
    MatchClassification,
    MatchEvent,
    MatchEventSubtype,
    ReadAssignment,
    ReadAssignmentType,
)
from isoquant_lib.assignment.read_groups import DefaultReadGrouper
from isoquant_lib.terminal_prediction.polya_finder import PolyAFinder, PolyAInfo
from isoquant_lib.terminal_prediction.polya_verification import PolyAFixer
from isoquant_lib.terminal_prediction.external_polya import (
    ExternalPolyA,
    ExternalPolyAStatus,
    UNKNOWN,
    add_artificial_polya_site,
    external_polya_from_tag,
    has_any_polya,
    has_polya_on_strand,
    has_soft_clipped_polya_at_5_prime,
    remove_artificial_polya_site,
    resolve_external_strand,
)
from isoquant_lib.assignment.exon_corrector import ExonCorrector
from .alignment_info import AlignmentInfo
from .read_strand import ReadStrandPredictor
from isoquant_lib.assignment.illumina_exon_corrector import IlluminaExonCorrector, VoidExonCorrector
from isoquant_lib.model_construction.transcript_splice_site_corrector import extract_relevant_deletions
from isoquant_lib.utils.stats import EnumStats
from enum import Enum, unique

logger = logging.getLogger('IsoQuant')


@unique
class PolyATrimmed(Enum):
    none = 1
    all = 2
    stranded = 3
    # polyA status comes from an external source, sequence-based detection still runs
    tag = 4
    list = 5
    flnc = 6

    def uses_external_source(self) -> bool:
        return self in (PolyATrimmed.tag, PolyATrimmed.list, PolyATrimmed.flnc)

    def uses_read_table(self) -> bool:
        return self in (PolyATrimmed.list, PolyATrimmed.flnc)


@unique
class AlignmentType(Enum):
    primary = 1
    secondary = 2
    supplementary = 20
    unaligned = 255


def make_alignment_tuple(bam_index, alignment):
    return alignment.reference_start, alignment.reference_end, bam_index, alignment


class BAMOnlineMerger:
    # single interator for several bam files
    def __init__(self, bam_pairs, chr_id, start, end, multiple_iterators=False):
        self.bam_pairs = bam_pairs
        self.multiple_iterators = multiple_iterators
        self._set(chr_id, start, end)

    def _set(self, chr_id, start, end):
        self.chr_id = chr_id
        self.start = start
        self.end = end
        # fetch uses 0-based semi-closed interval
        self.alignment_iterators = [bp[0].fetch(self.chr_id, self.start, self.end + 1,
                                                multiple_iterators=self.multiple_iterators) for bp in self.bam_pairs]
        self.current_elements = PriorityQueue(len(self.alignment_iterators))
        for i, it in enumerate(self.alignment_iterators):
            try:
                self.current_elements.put_nowait(make_alignment_tuple(i, next(it)))
            except StopIteration:
                pass

    def get(self):
        while not self.current_elements.empty():
            alignment_tuple = self.current_elements.get_nowait()
            i = alignment_tuple[2]
            try:
                self.current_elements.put_nowait(make_alignment_tuple(i, next(self.alignment_iterators[i])))
            except StopIteration:
                pass
            yield i, alignment_tuple[3]

    def reset(self):
        for bp in self.bam_pairs:
            bp[0].reset()

    def reset_region(self, chr_id, start, end):
        self._set(chr_id, start, end)


class AbstractAlignmentStorage:
    COVERAGE_BIN = 256

    def __init__(self):
        self.coverage_dict = defaultdict(int)
        self.region = None

    def reset(self):
        self.coverage_dict = defaultdict(int)
        self.region = None

    def add_alignment(self, bam_index, alignment):
        bin_start = alignment.reference_start // AbstractAlignmentStorage.COVERAGE_BIN
        # closed interval, 0-based
        alignment_end = alignment.reference_end - 1
        bin_end = alignment_end // AbstractAlignmentStorage.COVERAGE_BIN
        for i in range(bin_start, bin_end + 1):
            self.coverage_dict[i] += 1
        if not self.region:
            self.region = (alignment.reference_start, alignment_end)
        else:
            self.region = (min(self.region[0], alignment.reference_start), max(self.region[1], alignment_end))

    def get_alignments(self, region=None):
        raise NotImplementedError()

    def get_read_count(self):
        raise NotImplementedError()

    def alignment_is_not_adjacent(self, alignment):
        return self.region is not None and \
            not overlaps(self.region, (alignment.reference_start, alignment.reference_end - 1))


class BAMAlignmentStorage(AbstractAlignmentStorage):
    def __init__(self, bam_merger):
        AbstractAlignmentStorage.__init__(self)
        self.bam_merger = bam_merger
        self.counter = 0

    def reset(self):
        AbstractAlignmentStorage.reset(self)
        self.counter = 0

    def add_alignment(self, bam_index, alignment):
        AbstractAlignmentStorage.add_alignment(self, bam_index, alignment)
        self.counter += 1

    def get_alignments(self, region=None):
        if not region:
            region = self.region
        return BAMOnlineMerger(self.bam_merger.bam_pairs, self.bam_merger.chr_id, region[0], region[1],
                               multiple_iterators=True).get()

    def get_read_count(self):
        return self.counter


class InMemoryAlignmentStorage(AbstractAlignmentStorage):
    def __init__(self):
        AbstractAlignmentStorage.__init__(self)
        self.alignment_start_index = {}
        self.alignment_end_index = {}
        self.counter = 0
        self.alignment_storage = []
        self.index_filled = False

    def reset(self):
        AbstractAlignmentStorage.reset(self)
        self.alignment_start_index = {}
        self.alignment_end_index = {}
        self.counter = 0
        self.alignment_storage = []
        self.index_filled = False

    def add_alignment(self, bam_index, alignment):
        AbstractAlignmentStorage.add_alignment(self, bam_index, alignment)
        bin_start_position = alignment.reference_start // self.COVERAGE_BIN
        if bin_start_position not in self.alignment_start_index:
            self.alignment_start_index[bin_start_position] = self.counter
        bin_end_position = (alignment.reference_end - 1) // self.COVERAGE_BIN
        if bin_end_position not in self.alignment_end_index:
            self.alignment_end_index[bin_end_position] = self.counter
        self.alignment_storage.append((bam_index, alignment))
        self.counter += 1
        self.index_filled = False

    def fill_index(self):
        if self.index_filled:
            return
        current_index = len(self.alignment_storage)
        current_bin_region_start = self.region[0] // AbstractAlignmentStorage.COVERAGE_BIN
        current_bin_region_end = self.region[1] // AbstractAlignmentStorage.COVERAGE_BIN
        for pos in range(current_bin_region_end + 1, current_bin_region_start - 1, -1):
            if pos not in self.alignment_start_index:
                self.alignment_start_index[pos] = current_index
            else:
                current_index = self.alignment_start_index[pos]
        current_index = len(self.alignment_storage)
        for pos in range(current_bin_region_end + 1, current_bin_region_start - 1, -1):
            if pos not in self.alignment_end_index or self.alignment_end_index[pos] > current_index:
                self.alignment_end_index[pos] = current_index
            else:
                current_index = self.alignment_end_index[pos]
        self.index_filled = True

    def get_alignments(self, region=None):
        if not region or region == self.region:
            for a in self.alignment_storage:
                yield a
            return

        self.fill_index()
        # first alignment among sorted that has its end inside the start_bin, e.g. close to region[0]
        start_bin = region[0] // self.COVERAGE_BIN
        start_index = self.alignment_end_index[start_bin]
        # first alignment that has its start after region[1]
        end_bin = region[1] // self.COVERAGE_BIN
        end_index = self.alignment_start_index[end_bin]

        for i in range(start_index, end_index):
            bam_index, alignment = self.alignment_storage[i]
            if overlaps(region, (alignment.reference_start, alignment.reference_end - 1)):
                yield bam_index, alignment

    def get_read_count(self):
        return len(self.alignment_storage)


class AlignmentCollector:
    """ class for aggregating all alignmnet information

    Parameters
    ----------
    bams : pair bam object, filename
    params
    printer
    counter
    """

    MIN_REGION_LEN = 32768
    MAX_REGION_LEN = 1048576
    MIN_READS_TO_SPLIT = 1024
    ABS_COV_VALLEY = 1
    REL_COV_VALLEY = 0.01

    SMALL_CHR_IDS = ['MT', 'chrM', 'chrMT']
    SMALL_CHR_LEN = 500000
    WARN_COVERAGE = 2000000

    def __init__(self, chr_id, bam_pairs, params, illumina_bam,
                 genedb=None, chr_record=None, read_groupper=DefaultReadGrouper(),
                 barcode_dict=None,
                 small_chr_max_coverage=1000000,
                 usual_gene_max_coverage=-1,
                 string_pools=None,
                 polya_read_dict: Optional[Dict[str, ExternalPolyA]] = None):
        self.chr_id = chr_id
        self.bam_pairs = bam_pairs
        self.params = params
        self.genedb = genedb
        self.chr_record = chr_record
        self.chr_len: Optional[int] = len(chr_record) if chr_record is not None else None
        self.illumina_bam = illumina_bam
        self.string_pools = string_pools

        self.bam_merger = BAMOnlineMerger(self.bam_pairs, self.chr_id, 0,
                                          self.bam_pairs[0][0].get_reference_length(self.chr_id),
                                          multiple_iterators=not self.params.high_memory)
        self.strand_detector = StrandDetector(self.chr_record)
        self.read_groupper = read_groupper
        self.barcode_dict = barcode_dict  # read_id -> (barcode, umi)
        self.polya_read_dict = polya_read_dict if polya_read_dict is not None else {}
        self.polya_tag = getattr(params, 'polya_trimmed_tag', None)
        self.barcode_tag = params.barcode_tag if getattr(params, 'barcoded_bam', False) else None
        self.umi_tag = params.umi_tag if getattr(params, 'barcoded_bam', False) else None
        self.strip_barcode_suffix = getattr(params, 'strip_barcode_suffix', False)
        self.small_chr_max_coverage = small_chr_max_coverage
        self.usual_gene_max_coverage = usual_gene_max_coverage
        self.polya_finder = PolyAFinder(self.params.polya_window, self.params.polya_fraction)
        self.polya_fixer = PolyAFixer(self.params)
        # self.cage_finder = CagePeakFinder(params.cage, params.cage_shift)
        self.alignment_stat_counter = EnumStats()

    def process(self):
        alignment_storage = BAMAlignmentStorage(self.bam_merger) if not self.params.high_memory else InMemoryAlignmentStorage()
        for bam_index, alignment in self.bam_merger.get():
            if alignment.is_secondary:
                self.alignment_stat_counter.add(AlignmentType.secondary)
            elif alignment.is_supplementary:
                self.alignment_stat_counter.add(AlignmentType.supplementary)
            elif alignment.reference_id != -1:
                self.alignment_stat_counter.add(AlignmentType.primary)

            if alignment_storage.alignment_is_not_adjacent(alignment):
                preceding_genes = self.get_genes_in_region(alignment_storage.region)
                next_genes = self.get_genes_in_region((alignment.reference_start, alignment.reference_end - 1))

                if len(preceding_genes.intersection(next_genes)) == 0:
                    for res in self.forward_alignments(alignment_storage):
                        yield res
                    alignment_storage.reset()

            alignment_storage.add_alignment(bam_index, alignment)

        if alignment_storage.region:
            for res in self.forward_alignments(alignment_storage):
                yield res

    def forward_alignments(self, alignment_storage):
        current_region = alignment_storage.region
        logger.debug("Splitting " + str(current_region))
        split_regions = AlignmentCollector.split_coverage_regions(current_region, alignment_storage)

        if len(split_regions) == 1:
            max_coverage = split_regions[0][1]
            yield self.process_alignments_in_region(current_region, alignment_storage.get_alignments(), max_coverage)
        else:
            for new_region, max_coverage in split_regions:
                alignments = alignment_storage.get_alignments(new_region)
                yield self.process_alignments_in_region(new_region, alignments, max_coverage)

    def process_alignments_in_region(self, current_region, alignment_storage, max_coverage):
        logger.debug("Processing region %s" % str(current_region))

        skip_read_fraction = 1
        chr_len = len(self.chr_record)
        if self.chr_id in self.SMALL_CHR_IDS or len(self.chr_record) < self.SMALL_CHR_LEN:
            coverage_cutoff = self.small_chr_max_coverage
            chromosome_description = "small "
            option_string = "max_coverage_small_chr"
        else:
            coverage_cutoff = self.usual_gene_max_coverage
            chromosome_description = ""
            option_string = "max_coverage_normal_chr"

        if max_coverage > coverage_cutoff > 0:
            skip_read_fraction = math.ceil(max_coverage / coverage_cutoff)
            logger.warning("Genomic region %d-%d on %schromosome %s (region length %d, chromosome length %d) "
                           "has coverage %d, which exceed coverage cutoff %d" %
                           (current_region[0], current_region[1], chromosome_description, self.chr_id,
                            current_region[1] - current_region[0], chr_len, max_coverage, coverage_cutoff))
            logger.warning("Large number of reads mapped to a single loci may significantly "
                           "increase running time and RAM consumption")
            logger.warning("IsoQuant will process only 1 read out of every %d, "
                           "use --%s to change the coverage limit for small chromosomes" % (skip_read_fraction, option_string))
        elif max_coverage > self.WARN_COVERAGE:
            logger.info("Genomic region %d-%d on %schromosome %s (region length %d) has high coverage %d" %
                        (current_region[0], current_region[1], chromosome_description, self.chr_id,
                         current_region[1] - current_region[0], max_coverage))
            logger.info("Large number of reads mapped to a single loci may significantly "
                        "increase running time and RAM consumption, maximum coverage threshold "
                        "can be set via --%s" % option_string)

        gene_info = self.get_gene_info_for_region(current_region)
        if gene_info.empty():
            assignment_storage = self.process_intergenic(alignment_storage, current_region, skip_read_fraction)
        else:
            assignment_storage = self.process_genic(alignment_storage, gene_info, current_region, skip_read_fraction)

        return gene_info, assignment_storage

    def process_intergenic(self, alignment_storage, region, skip_read_fraction=1):
        if self.illumina_bam is not None:
            corrector = IlluminaExonCorrector(self.chr_id, region[0], region[1], self.illumina_bam)
        else:
            corrector = VoidExonCorrector()

        counter = 0
        for bam_index, alignment in alignment_storage:
            if alignment.reference_id == -1 or alignment.is_supplementary or \
                    (not self.params.use_secondary and alignment.is_secondary):
                continue

            if self.params.min_mapq and alignment.mapping_quality < self.params.min_mapq:
                continue

            read_id = alignment.query_name
            alignment_info = AlignmentInfo(alignment)

            if not alignment_info.read_exons:
                logger.warning("Read %s has no aligned exons" % read_id)
                continue

            if len(alignment_info.read_exons) <= 2 and \
                    (alignment.is_secondary or alignment.mapping_quality < self.params.simple_alignments_mapq_cutoff):
                continue

            counter += 1
            if skip_read_fraction > 1 and counter % skip_read_fraction != 0:
                continue

            mapped_strand = "-" if alignment.is_reverse else "+"
            external_polya = self.get_external_polya(alignment, read_id)
            if self.params.polya_trimmed == PolyATrimmed.none or self.params.polya_trimmed.uses_external_source():
                self.add_polya_info(alignment_info, external_polya, mapped_strand)

            read_assignment = ReadAssignment(read_id, ReadAssignmentType.intergenic, self.string_pools,
                                             match=IsoformMatch(MatchClassification.intergenic, string_pools=self.string_pools))

            if alignment_info.exons_changed:
                read_assignment.add_match_attribute(MatchEvent(MatchEventSubtype.aligned_polya_tail))

            read_assignment.polya_info = alignment_info.polya_info
            read_assignment.cage_found = len(alignment_info.cage_hits) > 0
            read_assignment.genomic_region = region
            read_assignment.exons = alignment_info.read_exons
            read_assignment.boundary_deletions = extract_relevant_deletions(
                alignment.cigartuples, alignment_info.read_exons[0][0], alignment_info.read_exons)
            read_assignment.corrected_exons = corrector.correct_read(alignment_info)
            read_assignment.corrected_introns = junctions_from_blocks(read_assignment.corrected_exons)

            # Populate barcode and UMI first (needed by some groupers)
            if read_id in self.barcode_dict:
                read_assignment.barcode, read_assignment.umi = self.barcode_dict[read_id]
            elif self.barcode_tag and alignment.has_tag(self.barcode_tag):
                barcode = alignment.get_tag(self.barcode_tag)
                if self.strip_barcode_suffix and '-' in barcode:
                    barcode = barcode.rsplit('-', 1)[0]
                read_assignment.barcode = barcode
                read_assignment.umi = alignment.get_tag(self.umi_tag) if alignment.has_tag(self.umi_tag) else None
            # Get group ID(s) - pass read_assignment for groupers that need barcode
            group_ids = self.read_groupper.get_group_id(alignment, read_assignment, self.bam_merger.bam_pairs[bam_index][1])
            # Ensure read_group is always a list
            read_assignment.read_group = group_ids if isinstance(group_ids, list) else [group_ids]
            read_assignment.mapped_strand = mapped_strand
            read_assignment.strand = self.get_assignment_strand(read_assignment)
            read_assignment.chr_id = self.chr_id
            read_assignment.multimapper = alignment.is_secondary
            read_assignment.mapping_quality = alignment.mapping_quality

            self.set_artificial_polya_for_intergenic(read_assignment, external_polya)
            read_assignment.polyA_found = has_any_polya(alignment_info.polya_info)

            AlignmentCollector.import_bam_tags(alignment, read_assignment, self.params.bam_tags)
            yield read_assignment

    def process_genic(self, alignment_storage, gene_info, region, skip_read_fraction=1):
        assigner = LongReadAssigner(gene_info, self.params, self.string_pools)
        profile_constructor = CombinedProfileConstructor(gene_info, self.params)
        exon_corrector = ExonCorrector(gene_info, self.params, self.chr_record)
        # a polyA site the options add goes in before the profiles are built, on the predicted read strand
        strand_predictor = ReadStrandPredictor(gene_info, self.chr_record, getattr(self.params, 'stranded', None)) \
            if self.options_add_polya_sites() else None

        counter = 0
        for bam_index, alignment in alignment_storage:
            if alignment.reference_id == -1 or alignment.is_supplementary or \
                    (not self.params.use_secondary and alignment.is_secondary):
                continue

            if self.params.min_mapq and alignment.mapping_quality < self.params.min_mapq:
                continue

            counter += 1
            if skip_read_fraction > 1 and counter % skip_read_fraction != 0:
                continue

            read_id = alignment.query_name
            logger.debug("=== Processing read " + read_id + " ===")
            alignment_info = AlignmentInfo(alignment)

            if not alignment_info.read_exons:
                logger.warning("Read %s has no aligned exons" % read_id)
                continue

            mapped_strand = "-" if alignment.is_reverse else "+"
            external_polya = self.get_external_polya(alignment, read_id)
            self.add_polya_info(alignment_info, external_polya, mapped_strand)
            marked_strand = self.set_polya_before_assignment(strand_predictor, alignment_info, external_polya,
                                                             mapped_strand)
            # if self.params.cage:
            #    alignment_info.add_cage_info(self.cage_finder)
            alignment_info.construct_profiles(profile_constructor)
            read_assignment = assigner.assign_to_isoform(read_id, alignment_info.combined_profile)

            if self.is_low_mapq_inconsistent(read_assignment, alignment):
                continue

            if alignment_info.exons_changed:
                read_assignment.add_match_attribute(MatchEvent(MatchEventSubtype.aligned_polya_tail))

            read_assignment.polya_info = alignment_info.polya_info
            read_assignment.cage_found = len(alignment_info.cage_hits) > 0
            read_assignment.genomic_region = region
            read_assignment.exons = alignment_info.read_exons
            read_assignment.boundary_deletions = extract_relevant_deletions(
                alignment.cigartuples, alignment_info.read_exons[0][0], alignment_info.read_exons)
            read_assignment.corrected_exons = exon_corrector.correct_assigned_read(alignment_info,
                                                                                   read_assignment)
            read_assignment.corrected_introns = junctions_from_blocks(read_assignment.corrected_exons)

            # Populate barcode and UMI first (needed by some groupers)
            if read_id in self.barcode_dict:
                read_assignment.barcode, read_assignment.umi = self.barcode_dict[read_id]
            elif self.barcode_tag and alignment.has_tag(self.barcode_tag):
                barcode = alignment.get_tag(self.barcode_tag)
                if self.strip_barcode_suffix and '-' in barcode:
                    barcode = barcode.rsplit('-', 1)[0]
                read_assignment.barcode = barcode
                read_assignment.umi = alignment.get_tag(self.umi_tag) if alignment.has_tag(self.umi_tag) else None
            # Get group ID(s) - pass read_assignment for groupers that need barcode
            group_ids = self.read_groupper.get_group_id(alignment, read_assignment, self.bam_merger.bam_pairs[bam_index][1])
            # Ensure read_group is always a list
            read_assignment.read_group = group_ids if isinstance(group_ids, list) else [group_ids]
            read_assignment.mapped_strand = mapped_strand
            read_assignment.strand = self.get_assignment_strand(read_assignment)
            AlignmentCollector.check_antisense(read_assignment)
            AlignmentCollector.import_bam_tags(alignment, read_assignment, self.params.bam_tags)
            read_assignment.chr_id = gene_info.chr_id
            read_assignment.multimapper = alignment.is_secondary
            read_assignment.mapping_quality = alignment.mapping_quality

            if self.set_polya_after_assignment(read_assignment, alignment_info, external_polya, marked_strand) and \
                    AlignmentCollector.assign_again(assigner, profile_constructor, alignment_info, read_assignment):
                # the strand is not the same as it was before the assignment (the strand was not predicted or the read
                # was assigned to the other strand): the read was assigned again, redo the steps that depend on it
                if self.is_low_mapq_inconsistent(read_assignment, alignment):
                    continue
                if alignment_info.exons_changed:
                    read_assignment.add_match_attribute(MatchEvent(MatchEventSubtype.aligned_polya_tail))
                read_assignment.corrected_exons = exon_corrector.correct_assigned_read(alignment_info,
                                                                                       read_assignment)
                read_assignment.corrected_introns = junctions_from_blocks(read_assignment.corrected_exons)
                AlignmentCollector.check_antisense(read_assignment)
            read_assignment.polyA_found = has_any_polya(alignment_info.polya_info)

            if self.params.count_exons:
                read_assignment.exon_gene_profile = alignment_info.combined_profile.read_exon_profile.gene_profile
            # intron retention counting also needs the intron profile (spliced reads -> exclusion counts)
            if self.params.count_exons or self.params.count_intron_retentions:
                read_assignment.intron_gene_profile = alignment_info.combined_profile.read_intron_profile.gene_profile

            logger.debug("=== Finished read " + read_id + " ===")
            yield read_assignment

    def get_assignment_strand(self, read_assignment):
        if read_assignment.isoform_matches and read_assignment.assignment_type in \
                [ReadAssignmentType.unique, ReadAssignmentType.unique_minor_difference]:
            return read_assignment.isoform_matches[0].transcript_strand

        has_polya = read_assignment.polya_info.external_polya_pos != -1 or read_assignment.polya_info.internal_polya_pos != -1
        has_polyt = read_assignment.polya_info.external_polyt_pos != -1 or read_assignment.polya_info.internal_polyt_pos != -1
        if len(read_assignment.exons) == 1:
            if has_polya and not has_polyt:
                return '+'
            elif has_polyt and not has_polya:
                return '-'
            return '.'
        return self.strand_detector.get_strand(read_assignment.corrected_introns, has_polya, has_polyt)

    def count_indel_stats(self, alignment):
        cigar_event_count = len(alignment.cigartuples)
        indel_events = [1, 2]
        indel_count = 0
        intron_cigar_positions = []
        for i in range(cigar_event_count):
            cigar = alignment.cigartuples[i]
            if cigar[0] in indel_events:
                indel_count += 1
            elif cigar[0] == 3:
                intron_cigar_positions.append(i)

        junctions_with_indels = 0
        for i in intron_cigar_positions:
            # indel right near intron
            if (i > 0 and alignment.cigartuples[i - 1][0] in indel_events) or \
                    (i < cigar_event_count - 1 and alignment.cigartuples[i + 1][0] in indel_events):
                junctions_with_indels += 1

            # indel separated by at most 'indel_near_splice_site_dist' matches from intron
            if (i > 1 and alignment.cigartuples[i - 2][0] in indel_events and
                alignment.cigartuples[i - 1][0] in [0, 7, 8] and
                alignment.cigartuples[i - 1][1] <= self.params.indel_near_splice_site_dist) or \
                    (i < cigar_event_count - 2 and alignment.cigartuples[i + 2][0] in indel_events and
                     alignment.cigartuples[i + 1][0] in [0, 7, 8] and
                     alignment.cigartuples[i + 1][1] <= self.params.indel_near_splice_site_dist):
                junctions_with_indels += 1

        return indel_count, junctions_with_indels

    def get_genes_in_region(self, current_region):
        if not self.genedb:
            return set()
        return set(g.id for g in self.genedb.region(seqid=self.chr_id,
                                                    start=current_region[0],
                                                    end=current_region[1],
                                                    featuretype="gene"))

    def get_gene_info_for_region(self, current_region):
        if not self.genedb:
            return GeneInfo.from_region(self.chr_id, current_region[0], current_region[1],
                                        self.params.delta, self.chr_record)

        gene_list = list(self.genedb.region(seqid=self.chr_id, start=current_region[0],
                                            end=current_region[1], featuretype="gene"))
        if not gene_list:
            return GeneInfo.from_region(self.chr_id, current_region[0], current_region[1],
                                        self.params.delta, self.chr_record)
        gene_list = sorted(gene_list, key=lambda x: x.start)
        gene_info = GeneInfo(gene_list, self.genedb, self.params.delta)
        if self.params.needs_reference:
            gene_info.set_reference_sequence(current_region[0], current_region[1], self.chr_record)
        return gene_info

    def get_external_polya(self, alignment, read_id: str) -> ExternalPolyA:
        if self.params.polya_trimmed == PolyATrimmed.tag:
            return external_polya_from_tag(alignment, self.polya_tag)
        if self.params.polya_trimmed.uses_read_table():
            return self.polya_read_dict.get(read_id, UNKNOWN)
        return UNKNOWN

    def add_polya_info(self, alignment_info: AlignmentInfo, external_polya: ExternalPolyA,
                       mapped_strand: str) -> None:
        # phase 1: the source tells the side of the tail (or that there is none),
        # so the tail is known before profiles are built and the read is assigned
        alignment_info.add_polya_info(self.polya_finder, self.polya_fixer,
                                      external_strand=resolve_external_strand(external_polya, mapped_strand),
                                      external_no_tail=external_polya.status == ExternalPolyAStatus.no_tail,
                                      chr_len=self.chr_len)

    def options_add_polya_sites(self) -> bool:
        # whether the options can mark a polyA site on reads without a tail found in the sequence
        return (self.params.polya_trimmed in (PolyATrimmed.all, PolyATrimmed.stranded)
                or self.params.polya_trimmed.uses_external_source()
                or (self.params.polya_trimmed == PolyATrimmed.none and self.params.fl_data))

    def adds_polya_site_to_read(self, polya_info: PolyAInfo, external_polya: ExternalPolyA) -> bool:
        # whether the options mark a polyA site on this read (wherever it goes)
        if self.params.polya_trimmed in (PolyATrimmed.all, PolyATrimmed.stranded):
            return True
        if external_polya.status == ExternalPolyAStatus.present and external_polya.hint is None:
            # phase 2: the source only says there is a tail, its side comes from the read strand
            return not has_any_polya(polya_info)
        # full-length reads end at the polyA site even when the tail was trimmed (e.g. FLNC)
        return self.params.polya_trimmed == PolyATrimmed.none and self.params.fl_data

    def artificial_polya_strand(self, polya_info: PolyAInfo, external_polya: ExternalPolyA,
                                strand: Optional[str], mapped_strand: str) -> Optional[str]:
        # the read end (as the transcript strand) the options mark as a polyA site for a read on the given strand;
        # None when nothing is marked, including a tail already found at that end
        if not self.adds_polya_site_to_read(polya_info, external_polya):
            return None
        inferred_strand = mapped_strand if self.params.polya_trimmed == PolyATrimmed.all else strand
        if inferred_strand not in ('+', '-') or has_polya_on_strand(polya_info, inferred_strand):
            return None
        if self.params.polya_trimmed == PolyATrimmed.none and has_soft_clipped_polya_at_5_prime(polya_info, inferred_strand):
            # --fl_data: a genomic A-run at the 5' end does not count as a tail,
            # but a soft-clipped tail there means the read comes from the other strand
            return None
        return inferred_strand

    def set_polya_before_assignment(self, strand_predictor: Optional[ReadStrandPredictor],
                                    alignment_info: AlignmentInfo, external_polya: ExternalPolyA,
                                    mapped_strand: str) -> Optional[str]:
        # marks the site on the predicted read strand before the profiles are built, as for a tail found
        # in the sequence; returns the marked end
        if strand_predictor is None or not self.adds_polya_site_to_read(alignment_info.polya_info, external_polya):
            return None
        strand = None
        if self.params.polya_trimmed != PolyATrimmed.all:
            strand, _ = strand_predictor.predict(alignment_info.read_exons, alignment_info.polya_info, mapped_strand)
        marked_strand = self.artificial_polya_strand(alignment_info.polya_info, external_polya, strand, mapped_strand)
        add_artificial_polya_site(alignment_info.polya_info, alignment_info.read_exons, marked_strand)
        return marked_strand

    def set_polya_after_assignment(self, read_assignment: ReadAssignment, alignment_info: AlignmentInfo,
                                   external_polya: ExternalPolyA, marked_strand: Optional[str]) -> bool:
        # puts the site where the read strand from the assignment says, when it differs from the one marked
        # before the assignment; returns True when the polyA strand changed
        remove_artificial_polya_site(alignment_info.polya_info, marked_strand)
        polya_strand_after_assignment = self.artificial_polya_strand(alignment_info.polya_info, external_polya,
                                                                     read_assignment.strand,
                                                                     read_assignment.mapped_strand)
        add_artificial_polya_site(alignment_info.polya_info, alignment_info.read_exons, polya_strand_after_assignment)
        return polya_strand_after_assignment != marked_strand

    @staticmethod
    def assign_again(assigner: LongReadAssigner, profile_constructor: CombinedProfileConstructor,
                     alignment_info: AlignmentInfo, read_assignment: ReadAssignment) -> bool:
        # the polyA side changed after the read was assigned: assign it again, as for a tail found in its
        # sequence; reads without an assigned isoform keep their assignment (returns False)
        if not any(m.assigned_transcript is not None for m in read_assignment.isoform_matches):
            return False
        if not (read_assignment.assignment_type.is_consistent() or read_assignment.assignment_type.is_inconsistent()):
            return False
        alignment_info.construct_profiles(profile_constructor)
        new_assignment = assigner.assign_to_isoform(read_assignment.read_id, alignment_info.combined_profile)
        read_assignment.set_assignment(new_assignment.assignment_type, new_assignment.isoform_matches)
        return True

    def is_low_mapq_inconsistent(self, read_assignment: ReadAssignment, alignment) -> bool:
        return (read_assignment.assignment_type not in [ReadAssignmentType.unique,
                                                        ReadAssignmentType.unique_minor_difference,
                                                        ReadAssignmentType.ambiguous]
                and alignment.mapping_quality < self.params.inconsistent_mapq_cutoff)

    def set_artificial_polya_for_intergenic(self, read_assignment, external_polya: ExternalPolyA = UNKNOWN) -> None:
        # intergenic reads: the site goes on the read strand once it is known
        polya_strand = self.artificial_polya_strand(read_assignment.polya_info, external_polya, read_assignment.strand,
                                                    read_assignment.mapped_strand)
        add_artificial_polya_site(read_assignment.polya_info, read_assignment.corrected_exons, polya_strand)

    @staticmethod
    def split_coverage_regions(genomic_region, alignment_storage):
        if interval_len(genomic_region) < AlignmentCollector.MIN_REGION_LEN or \
                alignment_storage.get_read_count() < AlignmentCollector.MIN_READS_TO_SPLIT:
            max_coverage = max(alignment_storage.coverage_dict.values())
            return [(genomic_region, max_coverage)]

        split_regions = []
        coverage_dict = alignment_storage.coverage_dict
        coverage_positions = sorted(coverage_dict.keys())
        current_start = coverage_positions[0]
        min_bins = int(AlignmentCollector.MIN_REGION_LEN / AbstractAlignmentStorage.COVERAGE_BIN)
        max_bins = int(AlignmentCollector.MAX_REGION_LEN / AbstractAlignmentStorage.COVERAGE_BIN)
        pos = current_start + 1
        max_cov = coverage_dict[current_start]
        abs_cov_valley = AlignmentCollector.ABS_COV_VALLEY
        rel_cov_valley = AlignmentCollector.REL_COV_VALLEY
        prev_upd_pos = pos

        while pos <= coverage_positions[-1]:
            while (pos <= coverage_positions[-1] and
                   (pos - current_start < min_bins or
                    coverage_dict[pos] > max(abs_cov_valley,
                                             max_cov * rel_cov_valley))):
                if pos - prev_upd_pos > max_bins:
                    # increase valley cut-offs every MAX_REGION_LEN bases to avoid extra long regions
                    prev_upd_pos = pos
                    abs_cov_valley += AlignmentCollector.ABS_COV_VALLEY
                    rel_cov_valley += AlignmentCollector.REL_COV_VALLEY

                max_cov = max(max_cov, coverage_dict[pos])
                pos += 1

            split_regions.append(((max(current_start * AbstractAlignmentStorage.COVERAGE_BIN + 1, genomic_region[0]),
                                   min(pos * AbstractAlignmentStorage.COVERAGE_BIN, genomic_region[1])),
                                  max_cov))
            current_start = pos
            prev_upd_pos = pos
            abs_cov_valley = AlignmentCollector.ABS_COV_VALLEY
            rel_cov_valley = AlignmentCollector.REL_COV_VALLEY
            max_cov = coverage_dict[current_start]
            pos = min(current_start + 1, coverage_positions[-1] + 1)

        return split_regions

    @staticmethod
    def check_antisense(read_assignment):
        for match in read_assignment.isoform_matches:
            if match.assigned_transcript is None:
                continue

            if read_assignment.strand == match.transcript_strand or read_assignment.strand == '.':
                continue
            if match.match_classification not in \
                    [MatchClassification.novel_in_catalog, MatchClassification.novel_not_in_catalog]:
                match.match_classification = MatchClassification.antisense
            match.match_subclassifications.append(MatchEvent(MatchEventSubtype.antisense))

    @staticmethod
    def import_bam_tags(bam_record, read_assignment, tag_list):
        for tag in tag_list:
            try:
                tag_value = bam_record.get_tag(tag)
                read_assignment.set_additional_attribute(tag, str(tag_value))
            except KeyError:
                pass
