#!/usr/bin/env python3
"""Generate the Plasmidsaurus-like proximal-tag fixture.

Plasmidsaurus 3' tag reads end upstream of the polyadenylation site, not on
it. Here every read's aligned 3' end sits 20-280 nt upstream of its PAC, at a
deterministic quantile of a triangular distribution, so each sample yields the
same calibration kernel.

Calibration compares read ends with annotated transcript ends, and only genes
with a single annotated end take part. So the 24 single-PAC genes calibrate
the kernel. The 18 multi-PAC genes annotate one transcript per PAC, keeping
their alternative ends out of calibration. Their PACs are 400 nt apart, farther
than the kernel reaches, and sit on multiples of the 25-nt discovery bin, so
each read belongs to exactly one PAC.

One PAC is internal priming that only the merged-peak rule sees: an A run
starts 25 nt past two03's proximal PAC, beyond the 20-nt window at the
coordinate but within that window plus half a discovery bin. The rest of the
genome is C apart from the poly(A) signals, so no other PAC is flagged.
expected_pacs.tsv records which PAC should be.

Two more genes carry reads that discovery must reject, listed in
expected_rejected.tsv. In one, reads whose short overhang into exon 2 was
soft-clipped end at exon 1's donor. In the other, reads end inside its exon at
a point that spliced reads continue from. Each has a second annotated end
without reads, so it stays out of calibration too.

The fixture has its own FASTA, annotation, and sample sheet. The exact-boundary
fixture next to it is unchanged.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pysam

ROOT = Path(__file__).resolve().parent / "plasmidsaurus"
CONTIG = "chr1"
READ_LENGTH = 50
PAC_SPACING = 400
GENE_SPACING = 3000
FIRST_ORIGIN = 2000
GENE_LENGTH = 1500
# Triangular read-end offsets upstream of the PAC: minimum, mode, maximum.
OFFSET_LOW, OFFSET_MODE, OFFSET_HIGH = 20, 150, 280

# (sample_id, condition, control), in sample-sheet order.
ROWS = [
    ("DMSO_1", "DMSO", ""),
    ("DMSO_2", "DMSO", ""),
    ("TRA_1", "TreatmentA", "DMSO"),
    ("TRA_2", "TreatmentA", "DMSO"),
]
SAMPLES = [sample_id for sample_id, _, _ in ROWS]
CONDITION = {sample_id: condition for sample_id, condition, _ in ROWS}

# The test profile requires 20 calibration genes; these 24 are the only
# genes with one annotated end, so keep at least 20 of them.
SINGLE_PAC_GENES = 24
TWO_PAC_GENES = 14
THREE_PAC_GENES = 4
# Two-PAC genes whose usage moves from the distal to the proximal PAC in
# TreatmentA. Proportions are listed distal PAC first.
SHIFTED_GENES = (0, 5, 10)
SHIFT_PROPORTIONS = {"DMSO": (0.75, 0.25), "TreatmentA": (0.25, 0.75)}
# Two-PAC genes used exactly 3:2 in every sample, at different depths, so they
# must show no change. The other null genes are random draws, which can differ
# between conditions by chance.
EXACT_NULL_GENES = (7, 12)
EXACT_NULL_DEPTHS = (250, 300, 200, 350)
NULL_TWO_PAC_BASES = [(0.6, 0.4), (0.7, 0.3)]
NULL_THREE_PAC_BASE = (0.5, 0.3, 0.2)
# The null gene whose proximal PAC has an A run starting PRIMED_RUN_START nt
# past it, read on the gene's strand.
PRIMED_GENE = "two03"
PRIMED_RUN_START, PRIMED_RUN_LENGTH = 25, 12
# The artifact genes, on the plus strand after the others. Offsets are from
# the gene's origin: exon 1's donor, the read pile inside the readthrough
# gene's exon, and the second, unused end of each gene.
ARTIFACT_KINDS = ("exon_end", "readthrough")
EXON_END_DONOR = 300
EXON_TWO_START = 1000
READTHROUGH_PILE = 800
SECOND_END = 1200
ARTIFACT_READS = 30
CONTINUATION_READS = 3
SOFT_CLIP = 6


def gene_layout() -> list[dict[str, object]]:
    """Genes in genomic order: id, strand, origin, and PACs from distal to proximal."""
    kinds = (
        [("single", index) for index in range(SINGLE_PAC_GENES)]
        + [("two", index) for index in range(TWO_PAC_GENES)]
        + [("three", index) for index in range(THREE_PAC_GENES)]
        + [(kind, 0) for kind in ARTIFACT_KINDS]
    )
    genes = []
    for position, (kind, index) in enumerate(kinds):
        origin = FIRST_ORIGIN + GENE_SPACING * position
        strand = "+" if position % 2 == 0 or kind in ARTIFACT_KINDS else "-"
        pac_count = {"single": 1, "two": 2, "three": 3}.get(kind, 1)
        # Plus-strand genes end at origin + GENE_LENGTH and minus-strand genes
        # at origin; each further PAC lies PAC_SPACING upstream.
        distal = origin + GENE_LENGTH if strand == "+" else origin
        step = -PAC_SPACING if strand == "+" else PAC_SPACING
        genes.append(
            {
                "gene_id": f"{kind}{index:02d}",
                "kind": kind,
                "index": index,
                "strand": strand,
                "origin": origin,
                "pacs": [distal + step * rank for rank in range(pac_count)],
            }
        )
    return genes


def design(gene: dict[str, object]) -> str:
    """The gene's role: calibration, shifted, exact_null, null, or
    artifact_host."""
    if gene["kind"] in ARTIFACT_KINDS:
        return "artifact_host"
    if gene["kind"] == "single":
        return "calibration"
    if gene["kind"] == "two" and gene["index"] in SHIFTED_GENES:
        return "shifted"
    if gene["kind"] == "two" and gene["index"] in EXACT_NULL_GENES:
        return "exact_null"
    return "null"


def site_counts(random: np.random.RandomState) -> dict[tuple[str, int], dict[str, int]]:
    """Reads per sample for each (strand, PAC coordinate)."""
    sites: dict[tuple[str, int], dict[str, int]] = {}
    for gene in gene_layout():
        pacs = gene["pacs"]
        per_sample: dict[str, tuple[int, ...]] = {}
        for sample_number, sample_id in enumerate(SAMPLES):
            if gene["kind"] in ARTIFACT_KINDS:
                per_sample[sample_id] = (150 + 5 * sample_number,)
                continue
            if gene["kind"] == "single":
                per_sample[sample_id] = (int(120 + 20 * (gene["index"] % 4) + 5 * sample_number),)
                continue
            if design(gene) == "exact_null":
                depth = EXACT_NULL_DEPTHS[sample_number]
                per_sample[sample_id] = (depth * 3 // 5, depth * 2 // 5)
                continue
            if design(gene) == "shifted":
                proportions = np.asarray(SHIFT_PROPORTIONS[CONDITION[sample_id]], dtype=float)
                depth = 280 + 20 * (sample_number % 2)
            else:
                base = (
                    NULL_TWO_PAC_BASES[gene["index"] % len(NULL_TWO_PAC_BASES)]
                    if gene["kind"] == "two"
                    else NULL_THREE_PAC_BASE
                )
                proportions = random.dirichlet(np.asarray(base, dtype=float) * 100)
                depth = int(random.negative_binomial(20, 20 / (20 + 250)))
            per_sample[sample_id] = tuple(
                int(value) for value in random.multinomial(depth, proportions)
            )
        for rank, coordinate in enumerate(pacs):
            sites[(gene["strand"], coordinate)] = {
                sample_id: per_sample[sample_id][rank] for sample_id in SAMPLES
            }
    return sites


def check_support(sites: dict[tuple[str, int], dict[str, int]]) -> None:
    """Every PAC must pass default discovery: 10 reads in total and 2 or more
    reads in both replicates of at least one condition."""
    for key, counts in sites.items():
        total = sum(counts.values())
        supported = any(
            all(counts[sample_id] >= 2 for sample_id in SAMPLES if CONDITION[sample_id] == group)
            for group in set(CONDITION.values())
        )
        if total < 10 or not supported:
            raise SystemExit(f"Plasmidsaurus fixture PAC {key} lacks discovery support: {counts}")


def read_offsets(count: int) -> list[int]:
    """Deterministic quantiles of the triangular offset distribution."""
    span = OFFSET_HIGH - OFFSET_LOW
    left = OFFSET_MODE - OFFSET_LOW
    offsets = []
    for rank in range(count):
        quantile = (rank + 0.5) / count
        if quantile < left / span:
            value = OFFSET_LOW + math.sqrt(quantile * span * left)
        else:
            value = OFFSET_HIGH - math.sqrt((1 - quantile) * span * (OFFSET_HIGH - OFFSET_MODE))
        offsets.append(int(round(value)))
    return offsets


def contig_length() -> int:
    return FIRST_ORIGIN + GENE_SPACING * len(gene_layout()) + FIRST_ORIGIN


def write_reference() -> None:
    sequence = list("C" * contig_length())
    gtf = []
    for gene in gene_layout():
        origin, strand, gene_id = gene["origin"], gene["strand"], gene["gene_id"]
        for coordinate in gene["pacs"]:
            # Canonical AATAAA 20 nt upstream of each PAC (TTTATT on minus).
            if strand == "+":
                sequence[coordinate - 20 : coordinate - 14] = list("AATAAA")
            else:
                sequence[coordinate + 14 : coordinate + 20] = list("TTTATT")
        if gene_id == PRIMED_GENE:
            # Position p past an interbase coordinate is base coordinate + p - 1
            # on the plus strand and base coordinate - p on the minus strand.
            proximal = gene["pacs"][-1]
            if strand == "+":
                first = proximal + PRIMED_RUN_START - 1
                sequence[first : first + PRIMED_RUN_LENGTH] = list("A" * PRIMED_RUN_LENGTH)
            else:
                last = proximal - PRIMED_RUN_START + 1
                sequence[last - PRIMED_RUN_LENGTH : last] = list("T" * PRIMED_RUN_LENGTH)
        start, end = origin + 1, origin + GENE_LENGTH
        gtf.append(
            f"{CONTIG}\tfixture\tgene\t{start}\t{end}\t.\t{strand}\t.\t"
            f'gene_id "{gene_id}"; gene_name "{gene_id.upper()}";'
        )
        if gene["kind"] in ARTIFACT_KINDS:
            gtf.extend(artifact_exons(gene))
            continue
        # One transcript per PAC: each ends at its PAC, so a multi-PAC gene has
        # several annotated ends and stays out of calibration.
        for rank, coordinate in enumerate(gene["pacs"]):
            if strand == "+":
                exon_start, exon_end = start, coordinate
            else:
                exon_start, exon_end = coordinate + 1, end
            gtf.append(
                f"{CONTIG}\tfixture\texon\t{exon_start}\t{exon_end}\t.\t{strand}\t.\t"
                f'gene_id "{gene_id}"; transcript_id "{gene_id}_tx{rank + 1}";'
            )
    (ROOT / "genome.fa").write_text(f">{CONTIG}\n" + "".join(sequence) + "\n")
    (ROOT / "genes.gtf").write_text("\n".join(gtf) + "\n")


def artifact_exons(gene: dict[str, object]) -> list[str]:
    """GTF exons of an artifact gene: a transcript to its PAC, and one to a
    second end without reads, which keeps the gene out of calibration."""
    origin, gene_id = gene["origin"], gene["gene_id"]
    if gene["kind"] == "exon_end":
        exon_one = (origin + 1, origin + EXON_END_DONOR)
        transcripts = [
            [exon_one, (origin + EXON_TWO_START + 1, origin + GENE_LENGTH)],
            [exon_one, (origin + EXON_TWO_START + 1, origin + SECOND_END)],
        ]
    else:
        transcripts = [[(origin + 1, origin + GENE_LENGTH)], [(origin + 1, origin + SECOND_END)]]
    return [
        f"{CONTIG}\tfixture\texon\t{start}\t{end}\t.\t+\t.\t"
        f'gene_id "{gene_id}"; transcript_id "{gene_id}_tx{rank + 1}";'
        for rank, exons in enumerate(transcripts)
        for start, end in exons
    ]


def plus_read(
    name: str, reference_start: int, cigar: list[tuple[int, int]]
) -> pysam.AlignedSegment:
    """A plus-strand read with the given CIGAR."""
    length = sum(size for operation, size in cigar if operation in (0, 1, 4))
    read = pysam.AlignedSegment()
    read.query_name = name
    read.flag = 0
    read.reference_id = 0
    read.reference_start = reference_start
    read.mapping_quality = 60
    read.cigar = cigar
    read.query_sequence = ("CGT" * (length // 3 + 1))[:length]
    read.query_qualities = pysam.qualitystring_to_array("I" * length)
    read.set_tag("NH", 1)
    return read


def artifact_reads(sample_id: str) -> list[pysam.AlignedSegment]:
    """Reads discovery must reject, and the spliced reads that show the
    readthrough gene's exon continues. Those end at their gene's PAC, at the
    kernel's mode, and count toward it."""
    reads = []
    for gene in gene_layout():
        origin, pac = gene["origin"], gene["pacs"][0]
        if gene["kind"] == "exon_end":
            donor = origin + EXON_END_DONOR
            aligned = READ_LENGTH - SOFT_CLIP
            for serial in range(ARTIFACT_READS):
                name = f"{sample_id}_donor{donor}_{serial:04d}"
                reads.append(plus_read(name, donor - aligned, [(0, aligned), (4, SOFT_CLIP)]))
        if gene["kind"] == "readthrough":
            pile = origin + READTHROUGH_PILE
            for serial in range(ARTIFACT_READS):
                name = f"{sample_id}_pile{pile}_{serial:04d}"
                reads.append(plus_read(name, pile - READ_LENGTH, [(0, READ_LENGTH)]))
            upstream, downstream = 40, 10
            start = pile - 30
            gap = (pac - OFFSET_MODE - downstream) - (start + upstream)
            for serial in range(CONTINUATION_READS):
                name = f"{sample_id}_splice{pile}_{serial:04d}"
                cigar = [(0, upstream), (3, gap), (0, downstream)]
                reads.append(plus_read(name, start, cigar))
    return reads


def spliced_sites() -> set[tuple[str, int]]:
    """PACs whose reads include the readthrough gene's spliced reads."""
    return {
        (gene["strand"], gene["pacs"][0]) for gene in gene_layout() if gene["kind"] == "readthrough"
    }


def expected_rejections() -> list[tuple[str, int, str]]:
    """Each artifact's rejected candidate: its read pile's peak lies at the
    kernel's mode downstream of the pile."""
    rejected = []
    for gene in gene_layout():
        if gene["kind"] == "exon_end":
            donor = gene["origin"] + EXON_END_DONOR
            rejected.append(("+", donor + OFFSET_MODE, "internal_exon_end"))
        if gene["kind"] == "readthrough":
            pile = gene["origin"] + READTHROUGH_PILE
            rejected.append(("+", pile + OFFSET_MODE, "constitutive_readthrough"))
    return rejected


def aligned_read(name: str, strand: str, end_coordinate: int) -> pysam.AlignedSegment:
    """A forward-stranded read whose aligned 3' end is ``end_coordinate``."""
    read = pysam.AlignedSegment()
    read.query_name = name
    read.flag = 16 if strand == "-" else 0
    read.reference_id = 0
    # Interbase: the plus-strand 3' end is the reference end, the minus-strand
    # 3' end the reference start.
    read.reference_start = end_coordinate if strand == "-" else end_coordinate - READ_LENGTH
    read.mapping_quality = 60
    read.cigar = [(0, READ_LENGTH)]
    read.query_sequence = ("CGT" * (READ_LENGTH // 3 + 1))[:READ_LENGTH]
    read.query_qualities = pysam.qualitystring_to_array("I" * READ_LENGTH)
    read.set_tag("NH", 1)
    return read


def write_alignment(sample_id: str, sites: dict[tuple[str, int], dict[str, int]]) -> str:
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": CONTIG, "LN": contig_length()}],
    }
    reads = artifact_reads(sample_id)
    spliced = spliced_sites()
    for (strand, coordinate), counts in sites.items():
        # The spliced reads already count toward their PAC.
        count = counts[sample_id] - (CONTINUATION_READS if (strand, coordinate) in spliced else 0)
        for serial, offset in enumerate(read_offsets(count)):
            end = coordinate - offset if strand == "+" else coordinate + offset
            name = f"{sample_id}_{strand}{coordinate}_{serial:04d}"
            reads.append(aligned_read(name, strand, end))
    reads.sort(key=lambda read: (read.reference_start, read.query_name))
    path = ROOT / f"{sample_id}.bam"
    with pysam.AlignmentFile(path, "wb", header=header) as handle:
        for read in reads:
            handle.write(read)
    pysam.index(str(path))
    return path.name


def write_expected(sites: dict[tuple[str, int], dict[str, int]]) -> None:
    """Designed PACs: gene, design role, rank from distal, whether internal
    priming should flag it, and reads per sample."""
    site_details = {
        (gene["strand"], coordinate): (gene["gene_id"], design(gene), rank)
        for gene in gene_layout()
        for rank, coordinate in enumerate(gene["pacs"])
    }
    primed = {
        (gene["strand"], gene["pacs"][-1])
        for gene in gene_layout()
        if gene["gene_id"] == PRIMED_GENE
    }
    header = [
        "gene_id", "design", "strand", "coordinate", "rank_from_distal", "internal_priming",
        *SAMPLES,
    ]
    lines = ["\t".join(header)]
    for strand, coordinate in sorted(sites, key=lambda item: (item[1], item[0])):
        gene_id, role, rank = site_details[(strand, coordinate)]
        flag = str((strand, coordinate) in primed)
        values = [str(sites[(strand, coordinate)][sample_id]) for sample_id in SAMPLES]
        lines.append(
            "\t".join([gene_id, role, strand, str(coordinate), str(rank), flag, *values])
        )
    (ROOT / "expected_pacs.tsv").write_text("\n".join(lines) + "\n")
    rejected = ["strand\tcoordinate\trejection_reason"]
    rejected += [
        f"{strand}\t{coordinate}\t{reason}" for strand, coordinate, reason in expected_rejections()
    ]
    (ROOT / "expected_rejected.tsv").write_text("\n".join(rejected) + "\n")


def main() -> None:
    ROOT.mkdir(parents=True, exist_ok=True)
    for pattern in ("*.bam", "*.bai", "genome.fa.fai"):
        for path in ROOT.glob(pattern):
            path.unlink()
    # RandomState keeps a frozen stream across NumPy versions. It is separate
    # from the exact-boundary fixture's stream, which it must not disturb.
    random = np.random.RandomState(20260928)
    sites = site_counts(random)
    check_support(sites)
    write_reference()
    paths = {sample_id: write_alignment(sample_id, sites) for sample_id in SAMPLES}
    write_expected(sites)
    with (ROOT / "samples.tsv").open("w") as handle:
        handle.write("sample_id\talignment\tcondition\tcontrol\treplicate\tlibrary_profile\n")
        for index, (sample_id, condition, control) in enumerate(ROWS, start=1):
            handle.write(
                f"{sample_id}\t{paths[sample_id]}\t{condition}\t{control}\t{index}\t"
                "plasmidsaurus_3prime\n"
            )
    print(f"Wrote the Plasmidsaurus-like fixture to {ROOT}")


if __name__ == "__main__":
    sys.exit(main())
