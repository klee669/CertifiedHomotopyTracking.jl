# Section 5.7: independent verification of the paired CHT benchmark

This is an offline replay of two archived CHT-ROUCHE v2 files per path
instance. No new paths are tracked. The 3,398 paired instances are the
47 inputs of the main benchmark, including the successful ED seed 1
retry and excluding the timed-out eight-variable sampled cubic.

- [Original runs](https://github.com/klee669/CertifiedHomotopyTracking.jl/actions/runs/51547636712)
  and [ED seed 1](https://github.com/klee669/CertifiedHomotopyTracking.jl/actions/runs/51599105699).
- [Replay source](https://github.com/klee669/CertifiedHomotopyTracking.jl/tree/298d7c214b1d499fc32c192efe9aa73f492a75cb).
  Its src tree, Project.toml and Manifest.toml match revision 4b2fee9.
- [Replay run](https://github.com/klee669/CertifiedHomotopyTracking.jl/actions/runs/51786583209).
  Tags in the files identify inputs, not family names for the manuscript.
- Four jobs did not reach the first certificate because a GAP dependency
  could not be downloaded from the default mirrors. Only those jobs were
  retried, using the pinned CrISP 1.4.8 release and the original checksums:
  [degree 100 and Katsura 8](https://github.com/klee669/CertifiedHomotopyTracking.jl/actions/runs/51788867978),
  [Katsura 6b and 7](https://github.com/klee669/CertifiedHomotopyTracking.jl/actions/runs/51790616586),
  [four-variable Newton](https://github.com/klee669/CertifiedHomotopyTracking.jl/actions/runs/51792206684).
  The workflow files are in workflows/ and the Julia driver is unchanged.
- The data package includes the original ZIP archives under ../benchmark/raw/. These
  contain .wit files, input checksums, measurement tables and logs. They
  do not have to be downloaded again. The generation tables are also
  preserved separately for cross-checks in ../benchmark/tables/.

## Results

All 6,796 files passed in each measured round. Each policy validated
43,955 tubes and 40,557 links. For all 3,398 pairs, endpoint enclosures
were identical. The serialized boundary boxes and interpolation degrees
agree throughout each pair; radii differ on 3,294 paths. The sets of
additional explicit columns differ on one path.

| Mode | Nodes | Bytes | gzip bytes | Load (s) | Verify (s) | Verify rounds (s) | Julia verification allocations (GiB) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Lazy | 47,353 | 16,357,403 | 8,171,083 | 9.43 | 1,026.89 | 1,028.99 / 1,024.79 | 483.27 |
| Eager | 139,197 | 38,871,096 | 18,905,595 | 9.70 | 1,357.93 | 1,362.06 / 1,353.80 | 713.27 |

Verification took less time for Lazy on 3,280 pairs, reducing the sum
by 24.38%. Seven CPU models occur in the replay logs. The original
generation totals excluding numerical tracking were 1,669.13 s (Lazy)
and 1,751.14 s (Eager) on an earlier set of runners. The maximum
observed verified bound was 0.9999998142553388, strictly below one.

## Reproduce from the repository root

Using Python 3.10+ (Julia is not needed for the archived analysis):

    python3 -IB paper/archive.py
    python3 -IB paper/verification/analyze.py --complete

The first command reads the original 24 ZIP files, verifies SHA-256
digests and writes witness/ and replay/files.tsv. The second reads archived
replay results, not newly timed Julia code. It checks the SHA-256 of each
.wit file against the main benchmark tables, then checks paired order,
coverage, counts, acceptance and endpoint comparisons. Results go to
paper/verification/per_file.csv. To rerun only the timing experiment with Julia 1.12.6, in a working
copy:

    julia --startup-file=no --project=. -e 'using Pkg; Pkg.instantiate()'
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 julia --startup-file=no --project=. -t1 --heap-size-hint=6G paper/replay.jl

For just one batch, pass its name (e.g. gl36) to paper/archive.py before
running Julia. Restore the full files.tsv with the first command before
analyzing the archived results. The original Linux workflow uses one
pinned logical CPU and a separate Julia process per batch. Raw per-round
replay times and CPU metadata are in the replay-*.zip files, with archive
hashes and run identifiers in matching JSON files. New local runs write
unpacked TSVs in replay/; these do not overwrite the archived measurements.

## Timing and interpretation

Round zero exercises both policies on the first start of each system in
a batch. For each start the measured rounds reverse the order. The file
is read to validate its hash before the timed load, so load is warm-cache
reading plus parsing, not a cold disk measurement. A full collection is
requested before loading, outside both timers. In-call collection and any
residual compilation remain in the times. The second timer wraps
verify_certificate(input, start, witness) on the loaded object and includes
node and tube checks and reconstruction from the supplied system.
Input construction, the SHA-256 check, gzip, cross-policy endpoint
comparison and report writing are excluded. We sum per-file medians of
the two measured rounds; the two storage policies are paired, whereas
generation times are historical and not paired with replay on a single CPU.
Gzip size sums separately compressed files at level 9 with zero mtime.

The test is independent of tracking and certificate search, not independent
of the compiled input or ball arithmetic. Identical endpoint enclosures
are checked with isequal; this comparison alone is not a uniqueness proof.
Shared certified boundary boxes connect the tubes. The single endpoint
at time 1 is included even for a one-tube chain with no internal links.
