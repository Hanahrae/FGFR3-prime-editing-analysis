"""Quantify prime-editing outcomes in FGFR3 amplicon sequencing reads.

One reference, one read-selection rule, one merge rule, one quantification
window, one allele-classification rule. Nothing is sample-specific: every
sample is processed with the default parameters set below.

This is the pipeline described under "Analysis of prime-editing efficiencies"
in the Methods of the achondroplasia cynomolgus monkey paper.
"""

import argparse
import csv
import gzip
import json
import os
import sys
from collections import Counter
from pathlib import Path
from typing import Dict, Iterator, List, Optional, Tuple

from Bio.Align import PairwiseAligner

__all__ = ["analyse", "main", "REFERENCE", "EDIT_POSITIONS"]


# 226-bp Macaca fascicularis FGFR3 on-target amplicon, sense strand. Every
# coordinate below is a 0-based position in this string, not a cDNA position.
REFERENCE = (
    "CTGAGGAGGAGCTGGTGGAGGCTGACGAGGCGGGCAGTGTGTACGCAGGCATCCTCAGCTACGGGGTGGGCTTCTTCCTG"
    "TTCATCCTGGTGGTGGCGGCTGTGACGCTCTGCCGCCTGCGCAGCACCCCCAAGAAAGGCCTGGGCTCCCCCACCGTGCA"
    "CAAGATCTCCCGCTTCCCACTCAAGCGACAGGTAACAGAAAGTAGATACCAGGTTCCGAGTTGCCT"
)

# pegRNA4 installs c.1137C>T, c.1138G>A and c.1140G>A together, giving
# p.Gly380Arg. A read counts as edited only when all three are present.
EDIT_POSITIONS: Dict[int, str] = {61: "T", 62: "A", 64: "A"}

# The 1-bp T insertion byproduct at c.1147 falls in this span.
INSERT_1BP_SPAN = (68, 75)

DEFAULT_WINDOW = (25, 185)      # quantification window, common to every amplicon
DEFAULT_ANCHOR = (18, 40)       # read-selection anchor, sense strand
DEFAULT_HEAD = 21               # amplicon-head length used to place the read
DEFAULT_TRIM_SLACK = 12         # bases kept past the reference length

_RC = str.maketrans("ACGTN", "TGCAN")


def rc(seq: str) -> str:
    """Reverse complement."""
    return seq.translate(_RC)[::-1]


def make_aligner(match: float = 2, mismatch: float = -1,
                 gap_open: float = -8, gap_extend: float = -0.5) -> PairwiseAligner:
    """Global aligner with the published scores and free end gaps."""
    al = PairwiseAligner()
    al.mode = "global"
    al.match_score = match
    al.mismatch_score = mismatch
    al.open_gap_score = gap_open
    al.extend_gap_score = gap_extend
    al.end_gap_score = 0
    return al


def iter_fastq(path: str) -> Iterator[Tuple[str, str]]:
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        while True:
            header = handle.readline()
            if not header:
                break
            seq = handle.readline().rstrip("\n")
            handle.readline()
            qual = handle.readline().rstrip("\n")
            if not qual:
                break
            if len(seq) != len(qual):
                continue
            yield seq, qual


def merge_pair(seq1: str, qual1: str, seq2: str, qual2: str,
               min_overlap: int = 20, max_mismatch: float = 0.25) -> Optional[str]:
    seq2 = rc(seq2)
    qual2 = qual2[::-1]
    n1, n2 = len(seq1), len(seq2)
    for overlap in range(min(n1, n2), min_overlap - 1, -1):
        left = seq1[n1 - overlap:]
        right = seq2[:overlap]
        if sum(1 for a, b in zip(left, right) if a != b) / overlap <= max_mismatch:
            out = [seq1[:n1 - overlap]]
            for i in range(overlap):
                out.append(seq1[n1 - overlap + i]
                           if qual1[n1 - overlap + i] >= qual2[i] else seq2[i])
            out.append(seq2[overlap:])
            return "".join(out)
    return None


def merged_reads(directory: str, sample: str, layout: str,
                 anchor: str, min_overlap: int = 20,
                 max_mismatch: float = 0.25) -> Iterator[str]:
    if layout == "join":
        for seq, _ in iter_fastq(os.path.join(directory, f"{sample}.fastqjoin")):
            yield seq
        return
    r1 = os.path.join(directory, f"{sample}_R1.fastq.gz")
    r2 = os.path.join(directory, f"{sample}_R2.fastq.gz")
    for (s1, q1), (s2, q2) in zip(iter_fastq(r1), iter_fastq(r2)):
        if anchor not in s1:
            continue
        merged = merge_pair(s1, q1, s2, q2, min_overlap, max_mismatch)
        if merged:
            yield merged


def analyse(directory: str, sample: str, layout: str,
            reference: str = REFERENCE,
            edits: Optional[Dict[int, str]] = None,
            window: Tuple[int, int] = DEFAULT_WINDOW,
            anchor_span: Tuple[int, int] = DEFAULT_ANCHOR,
            head_len: int = DEFAULT_HEAD,
            trim_slack: int = DEFAULT_TRIM_SLACK,
            min_overlap: int = 20, max_mismatch: float = 0.25,
            aligner: Optional[PairwiseAligner] = None) -> Optional[dict]:
    edits = EDIT_POSITIONS if edits is None else edits
    aligner = make_aligner() if aligner is None else aligner
    anchor = reference[anchor_span[0]:anchor_span[1]]
    head = reference[:head_len]

    counts: Counter = Counter()
    for seq in merged_reads(directory, sample, layout, anchor,
                            min_overlap, max_mismatch):
        if anchor in seq:
            pass
        elif anchor in rc(seq):
            seq = rc(seq)
        else:
            continue
        counts[seq] += 1

    classes: Counter = Counter()
    indel_sizes: Counter = Counter()
    indel_positions: Counter = Counter()
    total = 0

    for raw, n in counts.items():
        start = raw.find(head)
        if start < 0:
            continue
        seq = raw[start:start + len(reference) + trim_slack]
        if len(seq) < window[1] + 1:        # must span the quantification window
            continue
        total += n

        alignment = aligner.align(reference, seq)[0]
        aln_ref, aln_read = alignment[0], alignment[1]
        events: List[Tuple[int, int]] = []
        observed: Dict[int, str] = {}
        i = ref_pos = 0
        while i < len(aln_ref):
            if aln_ref[i] == "-":                       # insertion in the read
                j = i
                while j < len(aln_ref) and aln_ref[j] == "-":
                    j += 1
                events.append((ref_pos, j - i))
                i = j
            elif aln_read[i] == "-":                    # deletion from the read
                j = i
                while j < len(aln_read) and aln_read[j] == "-":
                    j += 1
                events.append((ref_pos, -(j - i)))
                for k in range(j - i):
                    observed[ref_pos + k] = "-"
                ref_pos += j - i
                i = j
            else:
                observed[ref_pos] = aln_read[i]
                ref_pos += 1
                i += 1

        events = [e for e in events if window[0] <= e[0] < window[1]]
        has_edit = all(observed.get(p) == b for p, b in edits.items())
        is_wt = all(observed.get(p) == reference[p] for p in edits)

        for pos, _ in events:
            indel_positions[pos] += n

        if events:
            net = sum(size for _, size in events)
            indel_sizes[net] += n
            at_insert_site = any(INSERT_1BP_SPAN[0] <= p <= INSERT_1BP_SPAN[1]
                                 for p, _ in events)
            if has_edit and net == 1 and at_insert_site:
                classes["edit_plus1T"] += n
            elif has_edit:
                classes["edit_plus_indel"] += n
            else:
                classes["indel_only"] += n
        elif has_edit:
            classes["edit_precise"] += n
        elif is_wt:
            classes["unmodified"] += n
        else:
            classes["other"] += n

    if total == 0:
        return None

    def pct(key: str) -> float:
        return round(100 * classes[key] / total, 3)

    edited = classes["edit_precise"] + classes["edit_plus1T"] + classes["edit_plus_indel"]
    return dict(
        reads=total,
        edit_total=round(100 * edited / total, 3),
        edit_precise=pct("edit_precise"),
        edit_plus1T=pct("edit_plus1T"),
        edit_plus_indel=pct("edit_plus_indel"),
        indel_only=pct("indel_only"),
        unmodified=pct("unmodified"),
        other=pct("other"),
        detection_limit=round(300 / total, 3),
        indel_sizes={str(k): round(100 * v / total, 3)
                     for k, v in sorted(indel_sizes.items())},
        indel_top=[[p, round(100 * v / total, 3)]
                   for p, v in indel_positions.most_common(6)],
    )


MANIFEST_COLUMNS = ("group", "label", "dir", "sample", "layout")


def load_manifest(path: str) -> List[dict]:
    """Read the sample manifest. Columns: group, label, dir, sample, layout."""
    rows: List[dict] = []
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        missing = [c for c in MANIFEST_COLUMNS if c not in (reader.fieldnames or [])]
        if missing:
            raise SystemExit(f"manifest is missing column(s): {', '.join(missing)}")
        for i, row in enumerate(reader, start=2):
            if not (row.get("sample") or "").strip():
                continue
            layout = (row["layout"] or "").strip()
            if layout not in ("pair", "join"):
                raise SystemExit(f"{path} line {i}: layout must be 'pair' or 'join', "
                                 f"not {layout!r}")
            rows.append({k: (row[k] or "").strip() for k in MANIFEST_COLUMNS})
    if not rows:
        raise SystemExit(f"{path} lists no samples")
    return rows


OUTPUT_COLUMNS = ("group", "label", "sample", "layout", "reads", "edit_total",
                  "edit_precise", "edit_plus1T", "edit_plus_indel", "indel_only",
                  "unmodified", "other", "detection_limit", "edited_call")


def main(argv: Optional[List[str]] = None) -> int:
    ap = argparse.ArgumentParser(
        prog="analysis.py",
        description="Quantify prime-editing outcomes in FGFR3 amplicon reads.")
    ap.add_argument("--manifest", required=True,
                    help="CSV listing the samples (group, label, dir, sample, layout)")
    ap.add_argument("--out_dir", required=True, help="directory for the results")
    ap.add_argument("--out_tag", default="", help="suffix appended to output filenames")
    ap.add_argument("--reference", default=None,
                    help="amplicon reference; defaults to the built-in FGFR3 amplicon")
    ap.add_argument("--window", type=int, nargs=2, default=list(DEFAULT_WINDOW),
                    metavar=("START", "END"),
                    help="quantification window, reference coordinates (default 25 185)")
    ap.add_argument("--anchor", type=int, nargs=2, default=list(DEFAULT_ANCHOR),
                    metavar=("START", "END"),
                    help="read-selection anchor, reference coordinates (default 18 40)")
    ap.add_argument("--min_overlap", type=int, default=20,
                    help="shortest overlap accepted when merging a pair (default 20)")
    ap.add_argument("--max_mismatch", type=float, default=0.25,
                    help="largest mismatch fraction in that overlap (default 0.25)")
    ap.add_argument("--match", type=float, default=2, help="alignment match score")
    ap.add_argument("--mismatch", type=float, default=-1, help="alignment mismatch score")
    ap.add_argument("--gap_open", type=float, default=-8, help="gap opening score")
    ap.add_argument("--gap_extend", type=float, default=-0.5, help="gap extension score")
    ap.add_argument("--edit_threshold", type=float, default=0.5,
                    help="total editing above which a sample is called edited, "
                         "in percent (default 0.5)")
    args = ap.parse_args(argv)

    reference = args.reference.strip().upper() if args.reference else REFERENCE
    window = (args.window[0], args.window[1])
    anchor_span = (args.anchor[0], args.anchor[1])
    aligner = make_aligner(args.match, args.mismatch, args.gap_open, args.gap_extend)

    samples = load_manifest(args.manifest)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    csv_path = out_dir / f"editing_summary{args.out_tag}.csv"
    json_path = out_dir / f"editing_summary{args.out_tag}.json"

    results: Dict[str, dict] = {}
    rows: List[dict] = []
    empty = 0

    for entry in samples:
        key = f"{entry['group']}|{entry['label']}|{entry['sample']}"
        result = analyse(entry["dir"], entry["sample"], entry["layout"],
                         reference=reference, window=window,
                         anchor_span=anchor_span,
                         min_overlap=args.min_overlap,
                         max_mismatch=args.max_mismatch,
                         aligner=aligner)
        if result is None:
            empty += 1
            print(f"[WARN] no analysable read: {key}", file=sys.stderr)
            continue
        result.update(entry)
        result["edited_call"] = bool(result["edit_total"] > args.edit_threshold)
        results[key] = result
        rows.append({c: result.get(c) for c in OUTPUT_COLUMNS})
        print(f"{entry['group']:15s} {entry['label']:22s} n={result['reads']:7d}  "
              f"edit={result['edit_total']:7.3f}%  (precise {result['edit_precise']:6.3f}, "
              f"+1T {result['edit_plus1T']:6.3f}, +indel {result['edit_plus_indel']:6.3f})  "
              f"indel_only={result['indel_only']:5.2f}%")
        sys.stdout.flush()

    with open(csv_path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(OUTPUT_COLUMNS))
        writer.writeheader()
        writer.writerows(rows)
    with open(json_path, "w") as handle:
        json.dump(results, handle, indent=1)

    print(f"\n[INFO] {len(rows)} sample(s) quantified, {empty} without analysable reads")
    print(f"[INFO] wrote {csv_path}")
    print(f"[INFO] wrote {json_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
