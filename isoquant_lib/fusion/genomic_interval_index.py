import logging
from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Tuple
from intervaltree import IntervalTree

logger = logging.getLogger('IsoQuant')


@dataclass(frozen=True)
class GeneMetadata:
    gene_id: str
    gene_name: Optional[str]
    chrom: str
    start: int
    end: int
    tags: Tuple[str, ...]


class GenomicIntervalIndex:
    """Interval-tree index for mapping genomic coordinates to biological entities.

    Pre-builds interval trees for genes and exons to eliminate repeated database queries.
    """

    def __init__(self, genedb, chromosomes: Optional[List[str]] = None):
        self.db = genedb
        self.gene_trees: dict = {}
        self.exon_trees: dict = {}
        self.gene_metadata: Dict[str, GeneMetadata] = {}
        self.readthrough_gene_components: Dict[str, List[GeneMetadata]] = {}
        self.chromosomes = set(chromosomes) if chromosomes else None
        self._build_indices()

    def _build_indices(self) -> None:
        """Build interval trees and readthrough relationships for the database."""
        logger.info("Building genomic interval trees...")
        gene_count = 0
        try:
            for gene in self.db.features_of_type('gene'):
                chrom = str(gene.chrom)
                if self.chromosomes and chrom not in self.chromosomes:
                    continue

                if chrom not in self.gene_trees:
                    self.gene_trees[chrom] = IntervalTree()
                start = int(gene.start)
                end = int(gene.end)
                gene_id = gene.id
                self.gene_trees[chrom][start:end+1] = gene_id
                gene_names = self._attribute_values(gene, "gene_name")
                self.gene_metadata[gene_id] = GeneMetadata(
                    gene_id=gene_id,
                    gene_name=gene_names[0] if gene_names else None,
                    chrom=chrom,
                    start=start,
                    end=end,
                    tags=tuple(self._attribute_values(gene, "tag")),
                )
                gene_count += 1
                if gene_count % 10000 == 0:
                    logger.debug(f"  Indexed {gene_count} genes...")
        except Exception as e:
            logger.warning(f"Error building gene index: {e}")
        self._build_readthrough_gene_components()
        exon_count = 0
        try:
            for exon in self.db.features_of_type('exon'):
                chrom = str(exon.chrom)
                if self.chromosomes and chrom not in self.chromosomes:
                    continue
                if chrom not in self.exon_trees:
                    self.exon_trees[chrom] = IntervalTree()
                start = int(exon.start)
                end = int(exon.end)
                exon_id = exon.id
                self.exon_trees[chrom][start:end+1] = exon_id
                exon_count += 1
                if exon_count % 50000 == 0:
                    logger.debug(f"  Indexed {exon_count} exons...")
        except Exception as e:
            logger.warning(f"Error building exon index: {e}")
        logger.info(f"Built gene trees for {len(self.gene_trees)} chromosomes with {gene_count} genes")
        logger.info(f"Built exon trees for {len(self.exon_trees)} chromosomes with {exon_count} exons")

    @staticmethod
    def _attribute_values(feature: Any, attribute_name: str) -> List[str]:
        attributes = getattr(feature, "attributes", {}) or {}
        values = attributes.get(attribute_name, [])
        if values is None:
            return []
        if isinstance(values, str):
            return [values]
        return list(values)

    def _build_readthrough_gene_components(self) -> None:
        """Index overlapping component genes for annotated readthrough transcripts."""
        components_by_parent: Dict[str, Dict[str, GeneMetadata]] = {}
        readthrough_tags = {"readthrough_transcript", "readthrough_gene"}
        try:
            for transcript in self.db.features_of_type("transcript"):
                tags = self._attribute_values(transcript, "tag")
                if not readthrough_tags.intersection(tags):
                    continue

                parent_gene_ids = (
                    self._attribute_values(transcript, "gene_id")
                    or self._attribute_values(transcript, "Parent")
                )
                if not parent_gene_ids:
                    logger.debug("Readthrough transcript %s has no parent gene ID", transcript.id)
                    continue
                parent_gene_id = parent_gene_ids[0]

                chrom = str(transcript.chrom)
                tree = self.gene_trees.get(chrom)
                if tree is None:
                    continue
                start = int(transcript.start)
                end = int(transcript.end)
                component_ids = {interval.data for interval in tree[start:end + 1]}
                component_ids.discard(parent_gene_id)
                components = components_by_parent.setdefault(parent_gene_id, {})
                for component_id in component_ids:
                    metadata = self.gene_metadata.get(component_id)
                    if metadata is not None:
                        components[component_id] = metadata
        except Exception as e:
            logger.warning(f"Error building readthrough gene index: {e}")

        self.readthrough_gene_components = {}
        for parent_id, candidates in components_by_parent.items():
            components = self._select_readthrough_components(parent_id, candidates)
            if components:
                self.readthrough_gene_components[parent_id] = sorted(
                    components.values(), key=lambda gene: (gene.start, gene.end, gene.gene_id)
                )
        logger.info("Indexed readthrough components for %d genes", len(self.readthrough_gene_components))

    def _select_readthrough_components(self, parent_id: str,
                                       candidates: Dict[str, GeneMetadata]) -> Dict[str, GeneMetadata]:
        """Keep genes whose canonical names make up the annotated readthrough gene name."""
        parent = self.gene_metadata.get(parent_id)
        if parent is None or not parent.gene_name:
            return {}

        candidates_by_name: Dict[str, Dict[str, GeneMetadata]] = {}
        for gene_id, metadata in candidates.items():
            if (metadata.gene_name and metadata.gene_name != gene_id
                    and not metadata.gene_name.startswith(("ENSG", "ENST", "RP11"))):
                candidates_by_name.setdefault(metadata.gene_name, {})[gene_id] = metadata

        matching_splits = set()
        for separator_index, character in enumerate(parent.gene_name):
            if character != "-":
                continue
            left_name = parent.gene_name[:separator_index]
            right_name = parent.gene_name[separator_index + 1:]
            if left_name in candidates_by_name and right_name in candidates_by_name:
                matching_splits.add((left_name, right_name))

        if len(matching_splits) == 1:
            component_names = next(iter(matching_splits))
            return {
                gene_id: metadata
                for name in component_names
                for gene_id, metadata in candidates_by_name[name].items()
            }
        if matching_splits:
            return {}
        if (len(candidates) == 2 and all(metadata.gene_name for metadata in candidates.values())
                and len(candidates_by_name) == len({metadata.gene_name for metadata in candidates.values()})):
            return candidates
        return {}

    def get_genes_at(self, chrom: str, pos: int, window: Optional[int] = None) -> list:
        """Return all gene features overlapping ``pos`` (or ``[pos-window, pos+window]``) on ``chrom``."""
        if chrom not in self.gene_trees:
            return []
        if window is None:
            intervals = self.gene_trees[chrom][pos]
        else:
            start = max(1, pos - window)
            end = pos + window
            intervals = self.gene_trees[chrom][start:end]
        genes = []
        for iv in intervals:
            try:
                gene_id = iv.data
                gene = self.db[gene_id]
                genes.append(gene)
            except Exception:
                logger.debug(
                    "Failed to resolve gene %r from interval tree at %s:%s",
                    iv.data, chrom, pos,
                    exc_info=True,
                )
        return genes

    def get_exons_at(self, chrom: str, pos: int, window: Optional[int] = None) -> list:
        """Return all exon features overlapping ``pos`` (or ``[pos-window, pos+window]``) on ``chrom``."""
        if chrom not in self.exon_trees:
            return []
        if window is None:
            intervals = self.exon_trees[chrom][pos]
        else:
            start = max(1, pos - window)
            end = pos + window
            intervals = self.exon_trees[chrom][start:end]
        exons = []
        for iv in intervals:
            try:
                exon_id = iv.data
                exon = self.db[exon_id]
                exons.append(exon)
            except Exception:
                logger.debug(
                    "Failed to resolve exon %r from interval tree at %s:%s",
                    iv.data, chrom, pos,
                    exc_info=True,
                )
        return exons

    def get_exons_of_gene(self, gene_feature) -> list:
        """Return all exon children for a specific gene feature, ordered by start position."""
        try:
            return list(self.db.children(gene_feature, featuretype="exon", order_by="start"))
        except Exception:
            return []

    def get_all_genes(self) -> list:
        """Return all gene features known to the index."""
        genes = []
        for chrom, tree in self.gene_trees.items():
            for interval in tree:
                gene_id = interval.data
                try:
                    genes.append(self.db[gene_id])
                except (KeyError, AttributeError, TypeError):
                    logger.debug(
                        "Failed to resolve gene feature for id %r on chromosome %s",
                        gene_id, chrom,
                        exc_info=True,
                    )
        return genes

    def find_genes_by_name(self, gene_name: str) -> list:
        """Return all gene features whose gene_name attribute matches gene_name."""
        matching_genes = []
        for chrom, tree in self.gene_trees.items():
            for interval in tree:
                gene_id = interval.data
                try:
                    gene = self.db[gene_id]
                    attrs = getattr(gene, "attributes", {}) or {}
                    if attrs.get("gene_name", [None])[0] == gene_name:
                        matching_genes.append(gene)
                except (KeyError, AttributeError, TypeError):
                    logger.debug(
                        "Failed to evaluate gene %r on chromosome %s during name lookup",
                        gene_id, chrom,
                        exc_info=True,
                    )
        return matching_genes
