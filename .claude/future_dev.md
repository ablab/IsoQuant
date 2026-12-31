# Future development

## Can transcript IDs change the corrected intron chain?

**Status** — Reproduced on a synthetic read with both `default_ont` and
`default_pacbio` at [PR #454, commit 868eb9c0](https://github.com/ablab/IsoQuant/pull/454/commits/868eb9c00b6b5c4b2670876835d7400a9e568de7).
The frequency and impact on transcript discovery in real data are unknown.

### Reproduction

Use two positive-strand transcripts from one gene. Both contain all four
read exons and one additional 9 bp exon. Coordinates are 1-based and inclusive.

| Input | Exons in genomic order |
|---|---|
| Read | 100–200, 300–400, 1000–1100, 1200–1300 |
| A | 100–200, 300–400, **500–508**, 1000–1100, 1200–1300 |
| B | 100–200, 300–400, **800–808**, 1000–1100, 1200–1300 |

Run reference assignment and exon correction, then swap only the transcript IDs
and repeat. Both runs yield an `ambiguous` assignment. Both matches report
`exon_misalignment` at read intron index 1. The corrected read gains exon
500–508 in the first run and 800–808 after the swap.

### Why this happens

[`LongReadAssigner.match_inconsistent()`](../isoquant_lib/assignment/long_read_assigner.py)
sorts the surviving candidates by transcript ID.
[`ExonCorrector.correct_misalignments()`](../isoquant_lib/assignment/exon_corrector.py)
builds the event map from the first match. For `exon_misalignment`,
`process_events()` replaces one read intron with the corresponding chain of
reference introns. Identical event types and local indices can therefore
produce different genomic junctions and change the evidence entering the intron graph.

### Suggested investigation

1. On ONT and PacBio datasets, count spliced reads with multiple transcript
   matches. For each, compare the corrected intron chains and read boundaries
   obtained by using each match first. Report differences by event type,
   separating changes in intron count from coordinate shifts.
2. If the differences affect model discovery, start with `exon_misalignment`.
   Compare the proposed replacement introns in genomic coordinates for the
   same read interval across all matches. On disagreement, keep the read
   intron and still apply independent corrections elsewhere. Check whether
   `fake_micro_intron_retention` and `fake_terminal_exon_left/right` warrant
   the same treatment.
3. Use the ID swap above as a regression test. Add a positive control where
   both transcripts support the same internal exon and correction restores it.
   Compare model precision, recall and runtime against the existing presets.

Keep fuzzy junction matching separate. It already searches the gene cluster's
known introns. In PR #454, `add_missed_terminal_introns()` requires agreement on the missing genomic
introns and transcript boundary independently at each end. Both default
presets enable this rescue, with 5′ rescue limited to `--fl_data`. Correction
of shifted terminal exons from junction comparison remains exclusive to `all`.
