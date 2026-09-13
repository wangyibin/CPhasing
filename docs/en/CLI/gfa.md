# GFA reassembly

`cphasing gfa reassemble AGP GFA` keeps its existing behavior unless
`--split-contacts` is supplied. With contacts, local reordering and end extension
are enabled by default; missing-node restoration is also enabled when
`--contig-sizes` is supplied. The evidence-guided implementation is in
`cphasing/gfa.py`; it has no dependency on experiment directories.
By default, a legacy compatibility pass establishes the baseline before
incremental refinement. It skips existing gapless joins and does not flip
only the first component of an existing gapless block.

## Evidence-guided refinement

For a previously reassembled AGP:

```bash
cphasing gfa reassemble groups.reassemble.agp assembly.noseq.gfa \
    --split-contacts input.split.contacts.gz \
    --restore-missing --contig-sizes assembly.contigsizes \
    --local-reorder --extend-ends \
    --max-path-hops 20 --disable-remove-redundant \
    -o groups.refined.agp
```

`assembly.contigsizes` is a two-column source ID/length index of the FASTA that
will be used to spell the output AGP. AGP source IDs, GFA segment IDs and size
records must describe the same assembly; chimeric correction requires matching
corrected IDs and lengths. The input GFA may have `*` sequences if its lengths
and overlaps are available. This command produces an AGP, statistics and a JSON
audit; it does not generate novel sequence or run a read-based consensus.

Use `--no-local-reorder --no-extend-ends` to disable reordering and end extension,
and `--no-restore-missing` to disable missing-node restoration. Without contig
sizes, missing-node restoration is not automatically enabled.

| Option | Behavior |
|---|---|
| `--split-contacts FILE` | Enables evidence-guided mode; three columns: `source_0`, `source_1`, count (each label may use either suffix). `_0` is the left half and `_1` the right half. Plain or compressed input is supported. |
| `--legacy-first / --no-legacy-first` | Enabled by default: establish legacy connections before refinement. Disable for strict evidence-only refinement. The compatibility pass uses at most 5 hops, or the user limit if smaller. |
| `--restore-missing` | Allows nodes absent from the input AGP to participate as internal bridge nodes; requires `--contig-sizes`. Only accepted paths add these nodes to the output. |
| `--contig-sizes FILE` | Checks source identity/length against the FASTA index before restoring a missing node. |
| `--local-reorder / --no-local-reorder` | Enabled with contacts by default: permutations and flips of 2–3 adjacent gapless blocks, scored using internal and boundary contacts. Does not break gapless blocks or move components between scaffolds. |
| `--extend-ends / --no-extend-ends` | Enabled with contacts by default: one-round extension using existing unplaced singleton nodes at unambiguous graph exits. |
| `--min-contact-count FLOAT` | Positive minimum on every incremental edge, default 5; does not veto legacy baseline joins. Zero/NaN/infinite thresholds are rejected. |
| `--min-score-ratio FLOAT` | Improvement/separation threshold greater than 1, default 1.2. Local orders use length-normalized scores; shared-source path demands use their minimum edge count. |
| `--max-path-hops INT` | Maximum links per path: default 20 with contacts, otherwise 5. |
| `--max-path-bp INT` | Maximum added internal sequence per path, default 5,000,000. |
| `--max-search-states INT` | Maximum total search states enqueued per oriented anchor pair, default 10,000. A state-limited search cannot certify uniqueness. |
| `--audit FILE` | JSON report, default `OUTPUT.audit.json`. Supply explicitly when writing AGP to stdout. Requires evidence-guided mode. |

## Safeguards and compatibility

The default redundancy-removal policy still applies before refinement.
Use `--disable-remove-redundant` when preserving all existing source instances
in a previously assembled AGP, as in the example. The audit separates this
explicit removal from later overlap trimming and missing-node restoration.
`--restore-missing` means absent from the **input** AGP; it does not resurrect
an input component explicitly removed by the redundancy policy.

In the incremental pass, only one path within the search budget is accepted;
both orientations of the right anchor are searched. If the unique path requires
flipping that anchor, it is retained as an unresolved gap rather than changing
one end without checking its other adjacency. Local reordering, when enabled,
evaluates whole blocks and both window boundaries instead.

Incremental gap proposals are collected before allocating internal nodes. A shared node
is not assigned by AGP input order: competing demands need the configured score
margin, and a source is consumed at most once. Existing multi-group source
occurrences are retained unless explicitly removed by redundancy filtering;
ploidy is never interpreted as permission to duplicate every node. Adjacent
bridges may share opposite ends of an anchor if their combined retained interval
still supports both overlaps. Incompatible trims are rejected with
`anchor_interval_conflict`, rather than rejecting every shared anchor.

The incremental pass requires exposed, compatible source endpoints and explicit single
`M` or `=` overlaps. Unknown, complex, conflicting or component-exhausting
overlaps are rejected. It does not silently re-extend clipped AGP components,
re-trim existing gapless joins or restore partial singletons as whole segments.
The legacy mode's overlap behavior is unchanged.

`OUTPUT.audit.json` records parameters, gap/component/bp counts, removed and
restored sources, accepted paths and reorders, and rejection reasons. Existing
component counts and total sequence-length changes are checked against the
removal/addition/overlap ledger before writing the AGP. Input and output/audit/
statistics paths must be distinct. Normal `OUTPUT.stat` is also generated.
`after_legacy`, `legacy_overlap_trim_bp`, and `incremental_overlap_trim_bp`
separate the baseline and refinement accounting. Incremental output cannot
increase gaps relative to that baseline. Legacy joins retain the old graph and
orientation rules, without the new contact threshold; they must not be described
as contact-validated joins. Use `--no-legacy-first` for strict evidence-only mode.

## Interpretation

Path uniqueness is only within the stated hop/bp budget. A topologically
connected graph does not establish the correct polyploid haplotype path, and
source-level contact scores are not copy-specific evidence. Weak-support and
ambiguous paths in the incremental pass are deliberately retained as gaps. Local reordering and end
extension are optional candidate-generation strategies, not a guarantee of
structural or phasing accuracy. Check reads/overlap sequence consistency and
phase before treating a refined AGP as a final assembly.

When a GFA is supplied, the pipeline passes prepare-stage split contacts and
the current FASTA's contig sizes automatically, enabling these optimizations
and the audit by default. The existing redundancy-removal policy is unchanged.
Completed or skipped step-4 outputs are not automatically recomputed; rerun
reassembly to apply the new defaults.

## Performance

Contact parsing/filtering uses the existing Polars dependency in batches of
about 8 MiB of decompressed text, without materializing the entire compressed
matrix. Selected records are added in original file order to preserve floating
point results rather than using parallel group sums. Nonstandard whitespace
input falls back to compatible parsing; malformed labels, negative counts and
nonfinite counts on unwanted pairs are still validated. Local reorder proposals
use cached block endpoints and join checks; whole blocks are reversed only
when selected. Search budgets and acceptance thresholds are unchanged.
