# FGFR3-prime-editing-analysis

Quantify prime-editing outcomes in FGFR3 amplicon sequencing reads from
cynomolgus monkey embryos, amniocytes and founder tissues.

Reads are selected by an internal anchor rather than by primer sequence, so
libraries built with different primer pairs are handled identically; paired
reads are merged by overlap consensus, placed against a single 226-bp
reference, and each merged read is sorted into one allele class. A read counts
as edited only when all three intended substitutions are present, which
separates genuine edits from sequencing error and from partial incorporation
of the RT template.

This is the pipeline described under "Analysis of prime-editing efficiencies"
in the Methods of the achondroplasia cynomolgus monkey paper. It produces
Supplementary Tables 7 and 8 and underlies Fig. 2c,d, Fig. 3e, Fig. 4 and
Extended Data Fig. 6.

## Install

There is nothing to install but the one dependency:

```bash
pip install biopython
```

Requires Python 3.8+. Clone the repository, or download `analysis.py` on its
own and run it where it sits.

## Quickstart

```bash
python analysis.py --manifest manifest.csv --out_dir ./results
```

Every parameter defaults to the published value, so the command above is the
analysis as it was run. Nothing is sample-specific.

## Manifest

One row per sample. `example_manifest.csv` holds the six rows used under
[Reproducing the published numbers](#reproducing-the-published-numbers);
point its `dir` column at the directory into which the FASTQ files were
downloaded.

| column | meaning |
|---|---|
| `group` | free text, carried through to the output (e.g. `Condition 3`) |
| `label` | free text naming the sample (e.g. `Blastocyst 61`) |
| `dir` | directory holding that sample's FASTQ files |
| `sample` | library index, used to build the file names |
| `layout` | `pair` or `join` |

`layout` selects the file names and the merge step:

| layout | files read | merging |
|---|---|---|
| `pair` | `<sample>_R1.fastq.gz`, `<sample>_R2.fastq.gz` | done here, by overlap consensus |
| `join` | `<sample>.fastqjoin` | already done upstream; reads used as they are |

## Output

| file | contents |
|---|---|
| `editing_summary.csv` | one row per sample, the allele classes as percentages |
| `editing_summary.json` | the same, plus the indel size spectrum and the six most frequent indel positions |

`--out_tag` appends a suffix to both filenames.

### Allele classes

Percentages are of the **analysed reads**, which are the merged reads that
carry the anchor, can be placed against the amplicon head, and span the
quantification window. Reads failing any of those are not counted in the
denominator.

| column | meaning |
|---|---|
| `edit_total` | all three intended substitutions present, with or without an additional indel |
| `edit_precise` | the intended edit alone |
| `edit_plus1T` | the intended edit with the 1-bp T insertion at c.1147 (p.Phe384Leufs\*75) |
| `edit_plus_indel` | the intended edit with any other indel |
| `indel_only` | an indel without the intended edit |
| `unmodified` | reference at all three edit positions, no indel in the window |
| `other` | anything else, including partial incorporation of the RT template |
| `detection_limit` | 3 reads expressed as a percentage of the analysed reads |
| `edited_call` | `edit_total` above `--edit_threshold` |

`edit_total` is the sum of the three edited classes. The remaining classes need
not sum to 100 with them, because reads are assigned to one class only.

## Method notes

**Reads are selected by an internal anchor, not by primer.** Libraries in this
study were built with several primer pairs, so a primer-based filter would
apply a different rule to different samples. A read is kept when reference
positions 18–40 appear in it exactly, on either strand; the read is then
oriented so that the anchor lies on the sense strand.

**Placement is by the amplicon head, not by alignment.** The merged read is cut
from the first occurrence of reference positions 0–21 and truncated to the
reference length plus 12 bases. A read that does not reach the end of the
quantification window is discarded rather than padded, so a short read cannot
be scored as a deletion.

**One quantification window for every sample.** Indels are counted only at
reference positions 25–185, the span common to every amplicon used in the
study. Without a common window, samples built with different primers would
have different opportunities to show an indel.

**All three substitutions are required.** pegRNA4 installs c.1137C>T,
c.1138G>A and c.1140G>A together. Requiring all three distinguishes a fully
edited read from a sequencing error at c.1138 and from a read that incorporated
only part of the RT template; the latter fall into `other`.

**The 1-bp T insertion is scored as its own class.** The byproduct seen in cis
at c.1147 is a single-base insertion in positions 68–75 that leaves a net
length change of +1. It is counted separately from other indels because it
recurs across samples and is a property of this pegRNA rather than of a given
embryo.

**The detection limit is reported, not applied.** It is 3 reads as a percentage
of that sample's analysed reads. `--edit_threshold` is a separate, fixed cut
(0.5% by default) and is what `edited_call` uses.

## Key parameters

| flag | default | effect |
|---|---|---|
| `--window START END` | `25 185` | span in which indels are counted |
| `--anchor START END` | `18 40` | reference positions used to select and orient reads |
| `--min_overlap` | 20 | shortest overlap accepted when merging a pair |
| `--max_mismatch` | 0.25 | largest mismatch fraction in that overlap |
| `--match` / `--mismatch` | 2 / -1 | alignment scores |
| `--gap_open` / `--gap_extend` | -8 / -0.5 | affine gap scores; end gaps are free |
| `--edit_threshold` | 0.5 | total editing above which `edited_call` is true |
| `--reference` | built-in | amplicon reference, if another target is analysed |
| `--out_tag` | — | suffix appended to output filenames |

Changing any of these changes the measurement. The defaults are the published
analysis.

## Reproducing the published numbers

The Condition 2 blastocysts of session 2024-7 are the simplest check: they are
supplied as `.fastqjoin` files and need no merging. Running the manifest rows
for samples 73–78 against those files reproduces Supplementary Table 7, read
counts included:

| sample | analysed reads | total editing (%) | indel without intended edit (%) |
|---|---|---|---|
| 73 | 39,795 | 0.000 | 0.239 |
| 74 | 40,169 | 0.000 | 0.294 |
| 75 | 38,540 | 0.000 | 0.231 |
| 76 | 40,683 | 0.000 | 0.248 |
| 77 | 39,882 | 0.000 | 0.226 |
| 78 | 43,366 | 0.000 | 0.254 |

## Known limitations

**A truncated FASTQ record is skipped.** A record whose sequence and quality
lines differ in length is passed over rather than treated as the end of the
file, so one bad record does not discard every record after it. Check the read
counts in the output against the depth you expect.

**Reads are classified, not assembled.** Each merged read is scored on its own.
A sample's percentages describe its read population and are not phased: two
alleles are not resolved, and a mosaic animal's value is the proportion of
edited reads, not of edited cells.

**Percentages on low-count samples.** Values are reported to three decimals
whatever the depth. Compare them against `detection_limit` in the same row
before reading anything into a value near zero.

**`other` is a residual, not a finding.** It collects every read that is neither
reference nor a recognised product, including partial RT-template
incorporation and amplification chimeras. A large `other` means the sample
needs looking at, not that it carries an unusual edit.

## Data

The sequencing data analysed by this pipeline are deposited in the NCBI
Sequence Read Archive under accession `[PRJNA…]`.

## License

MIT. See [LICENSE](LICENSE).
