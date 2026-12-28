############################################################################
# Copyright (c) 2022-2026 University of Helsinki
# Copyright (c) 2020-2022 Saint Petersburg State University
# # All Rights Reserved
# See file LICENSE for details.
############################################################################

import logging
import os
from collections import defaultdict
from collections import namedtuple

from isoquant_lib.common import max_range
from isoquant_lib.gene_info import TranscriptModel, TranscriptModelType, GeneInfo

logger = logging.getLogger('IsoQuant')


def validate_exons(novel_exons: list[tuple[int, int]], chr_len: int | None = None) -> bool:
    if novel_exons != sorted(novel_exons) or not all(0 < x[0] <= x[1] for x in novel_exons):
        return False
    return chr_len is None or all(x[1] <= chr_len for x in novel_exons)


def validate_model_coordinates(model: TranscriptModel, chr_len: int | None) -> bool:
    # Reference transcripts may cross the origin of a circular genome.
    if model.transcript_type == TranscriptModelType.known:
        chr_len = None
    if validate_exons(model.exon_blocks, chr_len):
        return True
    logger.warning("Transcript model %s has incorrect coordinates and will be ignored: %s",
                   model.transcript_id, model.exon_blocks)
    return False


class VoidTranscriptPrinter:
    def dump(self, transcript_model_constructor, transcript_model_storage=None):
        pass

    def close(self):
        pass


class GFFPrinter:
    exon_id_dict = {}

    def __init__(self, outf_prefix, sample_name, exon_id_storage,
                 gtf_suffix=".transcript_models.gtf",
                 check_canonical=False,
                 header="",
                 chr_len: int | None = None):
        self.model_fname = os.path.join(outf_prefix, sample_name + gtf_suffix)
        self.exon_id_storage = exon_id_storage
        self.printed_gene_ids = set()
        self.out_gff = open(self.model_fname, "w")
        if header:
            self.out_gff.write("# " + sample_name + " IsoQuant generated GTF\n" + header)
            self.out_gff.flush()

        self.check_canonical = check_canonical
        self.chr_len = chr_len

    def __del__(self):
        self.out_gff.close()

    def close(self):
        self.out_gff.close()

    def dump(self, gene_info, transcript_model_storage):
        if not transcript_model_storage:
            return

        gene_to_model_dict = defaultdict(list)
        gene_regions = {}
        if not gene_info.empty():
            gene_regions = gene_info.get_gene_regions()
        GFFGeneInfo = namedtuple("GFFGeneInfo", ("chr_id", "strand", "gene_region"))
        gene_info_dict = {}

        for i, model in enumerate(transcript_model_storage):
            if not validate_model_coordinates(model, self.chr_len):
                continue
            gene_id = model.gene_id
            gene_to_model_dict[gene_id].append(i)

            transcript_region = (model.exon_blocks[0][0], model.exon_blocks[-1][1])
            if gene_id not in gene_info_dict:
                assert model.chr_id == gene_info.chr_id
                gene_range = max_range(gene_regions[gene_id], transcript_region) if gene_id in gene_regions else transcript_region
                gene_info_dict[gene_id] = GFFGeneInfo(model.chr_id, model.strand, gene_range)
            else:
                gene_record = gene_info_dict[gene_id]
                assert model.chr_id == gene_record.chr_id
                if model.strand != gene_record.strand:
                    logger.warning("Gene and transcript records have unequal strands: %s: %s, %s: %s" %
                                   (gene_id, gene_record.strand, model.transcript_id, model.strand))
                gene_info_dict[gene_id] = GFFGeneInfo(model.chr_id, model.strand,
                                                      max_range(gene_record.gene_region, transcript_region))

        gene_order = sorted([(g, gene_info_dict[g].gene_region) for g in gene_info_dict.keys()], key=lambda x: x[1])

        for gene_id, coords in gene_order:
            if gene_id not in self.printed_gene_ids:
                gene_additiional_info = ""
                if gene_info and gene_id in gene_info.feature_attributes:
                    gene_additiional_info = gene_info.feature_attributes[gene_id]
                source = "IsoQuant"
                if gene_info and gene_id in gene_info.sources:
                    source = gene_info.sources[gene_id]
                gene_line = '%s\t%s\tgene\t%d\t%d\t.\t%s\t.\tgene_id "%s"; transcripts "%d"; %s\n' % \
                    (gene_info_dict[gene_id].chr_id, source, coords[0], coords[1], gene_info_dict[gene_id].strand,
                     gene_id, len(gene_to_model_dict[gene_id]), gene_additiional_info)
                self.out_gff.write(gene_line)
                self.printed_gene_ids.add(gene_id)

            for model_index in gene_to_model_dict[gene_id]:
                model = transcript_model_storage[model_index]
                assert model.gene_id == gene_id

                if not model.check_additional("exons"):
                    model.add_additional_attribute("exons", str(len(model.exon_blocks)))
                transcript_additiional_info = ""
                if gene_info and model.transcript_id in gene_info.feature_attributes:
                    transcript_additiional_info = " " + gene_info.feature_attributes[model.transcript_id]

                transcript_line = '%s\t%s\ttranscript\t%d\t%d\t.\t%s\t.\tgene_id "%s"; transcript_id "%s"; %s\n' \
                                  % (model.chr_id,  model.source, model.exon_blocks[0][0], model.exon_blocks[-1][1],
                                     model.strand, model.gene_id, model.transcript_id,
                                     model.additional_attributes_str() + transcript_additiional_info)
                self.out_gff.write(transcript_line)

                prefix_columns = "%s\t%s\t" % (model.chr_id, model.source)
                suffix_columns = '.\t%s\t.\tgene_id "%s"; transcript_id "%s";' % \
                                 (model.strand, model.gene_id, model.transcript_id)

                exons_to_print = []
                exons_to_print += model.other_features
                for e in model.exon_blocks:
                    exons_to_print.append((e[0], e[1], 'exon'))
                exons_to_print = sorted(exons_to_print, reverse=True) if model.strand == '-' else sorted(exons_to_print)
                for i, e in enumerate(exons_to_print):
                    exon_str_id = self.exon_id_storage.get_id(model.chr_id, e, model.strand)

                    exon_id = model.transcript_id + "_%d_%d_%s" % (e[0], e[1], model.strand)
                    exon_additiional_info = ""
                    if gene_info and exon_id in gene_info.feature_attributes:
                        exon_additiional_info = " " + gene_info.feature_attributes[exon_id]
                    feature_type = e[2]
                    self.out_gff.write(prefix_columns + "%s\t%d\t%d\t" % (feature_type, e[0], e[1]) + suffix_columns +
                                       ' exon_number "%d"; exon_id "%s"; %s\n' % ((i + 1), exon_str_id, exon_additiional_info))
        self.out_gff.flush()


def create_extended_storage(genedb, chr_id, chr_record, novel_model_storage):
    all_models = []
    gene_list = list(genedb.region(seqid=chr_id, start=1, featuretype="gene"))
    if not gene_list:
        for m in novel_model_storage:
            all_models.append(m)
        return all_models, GeneInfo.from_region(chr_id, 1, len(chr_record), chr_record=chr_record)
    gene_info = GeneInfo(gene_list, genedb, prepare_profiles=False)
    gene_info.set_reference_sequence(1, len(chr_record), chr_record)
    for isoform_id in gene_info.all_isoforms_exons.keys():
        all_models.append(TranscriptModel.from_reference_transcript(gene_info, isoform_id))
    for m in novel_model_storage:
        all_models.append(m)

    return all_models, gene_info
