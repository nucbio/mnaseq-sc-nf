#!/usr/bin/env python3
"""Alignment statistics for one MNase-seq / Cut&Run sample (one TSV row).

Reads the outputs of the pipeline steps instead of re-reading FASTQ files:
  --cutadapt  cutadapt --json report        (read and base counts before/after trimming)
  --md-bam    <id>md.bam from Picard         (all alignments, duplicates flagged 0x400)
  --bam       <id>.bam, the final filtered BAM (indexed)
  --metrics   Picard MarkDuplicates metrics  (only used for a consistency check on stderr)
  --regions   BED "chr start end name" (the pipeline's --filter_bed): reads in md.bam that
              overlap the regions are first counted per name (control statistics), then
              excluded from every other md.bam statistic; the same regions are excluded
              from the final BAM

Columns (same names and order as the former bash pipeline). Read counts count
reads (R1 and R2 separately), not pairs. All md.bam counts except <name>_reads
exclude reads overlapping a BED region.
  Name                 sample id
  Total_reads          reads entering cutadapt (R1 + R2)
  Trimmed_reads        reads kept by cutadapt (R1 + R2)
  Ratio_trimmed        Trimmed_reads / Total_reads
  R1/R2_affected_ratio fraction of input reads in which cutadapt found and trimmed the adapter
  R1/R2_affected_length mean number of adapter bases removed per affected read
  Mapped               mapped primary alignments in md.bam outside the BED regions
                       (duplicates included)
  Ratio_mapped         Mapped / Trimmed_reads
  After_rm_duplicates  Mapped reads not flagged as duplicate
  Ratio_duplicates     After_rm_duplicates / Mapped (fraction left after removing duplicates)
  Filtered             alignments in the final <id>.bam
  Ratio_filtered       Filtered / After_rm_duplicates
  Ratio_processed      Filtered / Mapped
  <name>_reads         per BED region name (e.g. mtDNA, rDNA): mapped primary reads in md.bam,
                       duplicates included, overlapping a region of that name (same overlap
                       rule as samtools view -L); a read counts once per name
  Ratio_<name>         <name>_reads / Mapped (Mapped excludes all BED regions)
  Spikein_rd, Genomic_rd, Ratio_spikein_rd   After_rm_duplicates: spike-in contig, rest, ratio
  Spikein_ft, Genomic_ft, Ratio_spikein_ft   Filtered: spike-in contig, rest, ratio
  NRF, PBC1, PBC2      library complexity on fragments (ENCODE definitions), duplicates included:
                       one fragment per proper pair (read 1, primary, MAPQ >= --min-mapq,
                       outside the BED regions, not on the spike-in contig), keyed by
                       (contig, read start, mate start, strand).
                       NRF = distinct fragments / fragments, PBC1 = N1 / distinct,
                       PBC2 = N1 / N2 (N1, N2: positions seen exactly once / twice)
Ratios have 4 decimals; NA when the denominator is 0.
"""
import argparse
import bisect
import json
import re
import sys
from collections import Counter

import pysam

COLUMNS_HEAD = [
    "Name", "Total_reads", "Trimmed_reads", "Ratio_trimmed",
    "R1_affected_ratio", "R2_affected_ratio", "R1_affected_length", "R2_affected_length",
    "Mapped", "Ratio_mapped", "After_rm_duplicates", "Ratio_duplicates",
    "Filtered", "Ratio_filtered", "Ratio_processed",
]
# <name>_reads, Ratio_<name> per BED region name go between head and tail
COLUMNS_TAIL = [
    "Spikein_rd", "Genomic_rd", "Ratio_spikein_rd",
    "Spikein_ft", "Genomic_ft", "Ratio_spikein_ft",
    "NRF", "PBC1", "PBC2",
]


def ratio(num, den):
    return "NA" if not den else f"{num / den:.4f}"


def adapter_bases(adapters):
    """Adapter bases removed, from cutadapt's trimmed_lengths histograms."""
    total = 0
    for ad in adapters or []:
        for end in ("three_prime_end", "five_prime_end"):
            info = ad.get(end)
            if info:
                total += sum(h["len"] * sum(h["counts"]) for h in info.get("trimmed_lengths", []))
    return total


class Regions:
    """BED intervals per contig; names() gives the region names a read overlaps."""

    def __init__(self, path):
        self.order = []                      # names in order of first appearance
        by_contig = {}
        with open(path) as fh:
            for n, line in enumerate(fh, 1):
                if not line.strip() or re.match(r"(#|track|browser)", line):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 3:
                    sys.exit(f"{path}:{n}: needs at least 3 tab-separated columns")
                name = f[3] if len(f) > 3 and f[3] else "excluded"
                if not re.fullmatch(r"[A-Za-z0-9_]+", name):
                    sys.exit(f"{path}:{n}: region name '{name}' must match [A-Za-z0-9_]+")
                if name not in self.order:
                    self.order.append(name)
                by_contig.setdefault(f[0], []).append((int(f[1]), int(f[2]), name))
        self.intervals = {c: sorted(iv) for c, iv in by_contig.items()}
        self.starts = {c: [s for s, _, _ in iv] for c, iv in self.intervals.items()}
        self.max_len = {c: max(e - s for s, e, _ in iv) for c, iv in self.intervals.items()}

    def names(self, contig, start, end):
        """Names of regions overlapping [start, end) (half-open, like samtools -L)."""
        iv = self.intervals.get(contig)
        if not iv:
            return ()
        # candidates: intervals starting before end and not ending before start
        hi = bisect.bisect_left(self.starts[contig], end)
        lo = bisect.bisect_left(self.starts[contig], start - self.max_len[contig])
        return {name for s, e, name in iv[lo:hi] if s < end and e > start}


def cutadapt_stats(path):
    with open(path) as fh:
        d = json.load(fh)
    rc = d["read_counts"]
    pairs_in, pairs_out = rc["input"], rc["output"]
    r1_aff, r2_aff = rc.get("read1_with_adapter") or 0, rc.get("read2_with_adapter") or 0
    return {
        "Total_reads": 2 * pairs_in,
        "Trimmed_reads": 2 * pairs_out,
        "Ratio_trimmed": ratio(pairs_out, pairs_in),
        "R1_affected_ratio": ratio(r1_aff, pairs_in),
        "R2_affected_ratio": ratio(r2_aff, pairs_in),
        "R1_affected_length": ratio(adapter_bases(d.get("adapters_read1")), r1_aff),
        "R2_affected_length": ratio(adapter_bases(d.get("adapters_read2")), r2_aff),
    }


def md_bam_stats(path, regions, spikein, min_mapq, threads):
    """Count BED-region reads first, then compute every other md.bam statistic
    on the reads outside the regions."""
    mapped = rmdup = spike_rd = 0
    mapped_all = rmdup_all = 0               # all reads, for the Picard check only
    region_reads = Counter()
    fragments = Counter()
    with pysam.AlignmentFile(path, "rb", threads=threads) as bam:
        for r in bam.fetch(until_eof=True):
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            mapped_all += 1
            if not r.is_duplicate:
                rmdup_all += 1
            ref = r.reference_name
            # 1. reads overlapping a BED region: counted per name, then excluded
            hit = regions.names(ref, r.reference_start, r.reference_end)
            if hit:
                for name in hit:
                    region_reads[name] += 1
                continue
            # 2. everything below is computed without the BED regions
            mapped += 1
            if not r.is_duplicate:
                rmdup += 1
                if spikein and ref == spikein:
                    spike_rd += 1
            if (r.is_read1 and r.is_proper_pair and not r.mate_is_unmapped
                    and r.mapping_quality >= min_mapq and ref != spikein):
                fragments[(r.reference_id, r.reference_start, r.next_reference_start, r.is_reverse)] += 1
    total = sum(fragments.values())
    distinct = len(fragments)
    per_count = Counter(fragments.values())
    n1, n2 = per_count.get(1, 0), per_count.get(2, 0)
    genomic_rd = rmdup - spike_rd
    stats = {
        "Mapped": mapped,
        "After_rm_duplicates": rmdup,
        "Ratio_duplicates": ratio(rmdup, mapped),
        "Spikein_rd": spike_rd, "Genomic_rd": genomic_rd,
        "Ratio_spikein_rd": ratio(spike_rd, genomic_rd),
        "NRF": ratio(distinct, total),
        "PBC1": ratio(n1, distinct),
        "PBC2": ratio(n1, n2),
    }
    for name in regions.order:
        stats[f"{name}_reads"] = region_reads[name]
        stats[f"Ratio_{name}"] = ratio(region_reads[name], mapped)
    return stats, mapped, rmdup, mapped_all, rmdup_all


def final_bam_stats(path, spikein):
    """Per-contig counts from the BAM index (the final BAM holds mapped reads only)."""
    with pysam.AlignmentFile(path, "rb") as bam:
        counts = {s.contig: s.mapped for s in bam.get_index_statistics()}
    filtered = sum(counts.values())
    spike_ft = counts.get(spikein, 0) if spikein else 0
    genomic_ft = filtered - spike_ft
    return {
        "Spikein_ft": spike_ft, "Genomic_ft": genomic_ft,
        "Ratio_spikein_ft": ratio(spike_ft, genomic_ft),
    }, filtered


def check_picard(path, mapped, rmdup):
    """Warn when our duplicate fraction disagrees with Picard's PERCENT_DUPLICATION."""
    try:
        with open(path) as fh:
            lines = [l.rstrip("\n") for l in fh]
        i = next(n for n, l in enumerate(lines) if l.startswith("LIBRARY"))
        header, values = lines[i].split("\t"), lines[i + 1].split("\t")
        picard = float(dict(zip(header, values))["PERCENT_DUPLICATION"])
    except (OSError, StopIteration, KeyError, ValueError, IndexError):
        print("WARNING: could not read PERCENT_DUPLICATION from Picard metrics", file=sys.stderr)
        return
    ours = 1 - rmdup / mapped if mapped else 0.0
    print(f"duplicate fraction: Picard {picard:.4f}, md.bam {ours:.4f}", file=sys.stderr)
    if abs(picard - ours) > 0.01:
        print("WARNING: duplicate fractions differ by more than 0.01", file=sys.stderr)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--id", required=True, help="sample name")
    ap.add_argument("--cutadapt", required=True, help="cutadapt --json report")
    ap.add_argument("--md-bam", required=True, help="BAM with duplicates flagged (Picard output)")
    ap.add_argument("--bam", required=True, help="final filtered, indexed BAM")
    ap.add_argument("--metrics", help="Picard MarkDuplicates metrics (consistency check only)")
    ap.add_argument("--regions", required=True,
                    help="BED 'chr start end name': reads overlapping each named region are counted")
    ap.add_argument("--spikein", default="", help="spike-in contig name ('' = none)")
    ap.add_argument("--min-mapq", type=int, default=20, help="MAPQ cutoff for NRF/PBC fragments")
    ap.add_argument("--threads", type=int, default=1, help="BAM decompression threads")
    ap.add_argument("--no-header", action="store_true", help="print the data row only")
    a = ap.parse_args()

    row = {"Name": a.id}
    row.update(cutadapt_stats(a.cutadapt))
    regions = Regions(a.regions)
    md, mapped, rmdup, mapped_all, rmdup_all = md_bam_stats(a.md_bam, regions, a.spikein, a.min_mapq, a.threads)
    row.update(md)
    ft, filtered = final_bam_stats(a.bam, a.spikein)
    row.update(ft)
    row["Ratio_mapped"] = ratio(mapped, row["Trimmed_reads"])
    row["Filtered"] = filtered
    row["Ratio_filtered"] = ratio(filtered, rmdup)
    row["Ratio_processed"] = ratio(filtered, mapped)
    if a.metrics:
        check_picard(a.metrics, mapped_all, rmdup_all)

    region_cols = [c for name in regions.order for c in (f"{name}_reads", f"Ratio_{name}")]
    columns = COLUMNS_HEAD + region_cols + COLUMNS_TAIL
    if not a.no_header:
        print("\t".join(columns))
    print("\t".join(str(row[c]) for c in columns))


if __name__ == "__main__":
    main()
