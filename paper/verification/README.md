# Section 5.7: independent replay of the same 6,664 certificates

The submitted source is v2.1.0. The historical preprint measurements and
the release replay are independent campaigns, not interleaved measurements
of different code versions. Each compares **lazy versus eager** in pairs.
All inputs are the original affine 256-bit polynomial systems, starts and
unmodified CHT-ROUCHE v2 witnesses. The Julia verifier recomputes enclosures
and does not track, refine nodes or search for radii. It shares the compiled
system and the ball arithmetic with the generator.

## Which results to use

* [Preprint Table 7](../tables/5.7-verification-arxiv.csv) and
  [original replay records](arxiv/per_file.csv), selected from the historical
  measurement logs to match the 44 problems in the paper.
* [Updated Table 7](../tables/5.7-verification.csv) and
  [v2.1.0 records](v2.1.0/per_file.csv). Only loading and verification
  are new. Certified-node counts, generation times, witness sizes and
  all input bytes come from the paired generation study.
* [Version comparison](comparison.csv) reports sums over the full sample
  and over the subset sharing a CPU **model** between the two replay runs.
  Same model is not the same physical machine. These are descriptive
  comparisons; timing differences cannot be attributed solely to the code.
  Allocation columns are cumulative Julia bytes / 2^30, not peak RSS,
  native allocations, or memory footprint. The per-file same_cpu_model
  flag instead compares each replay with **generation**.
* [Preprint processes](arxiv/processes.csv) and [release processes](v2.1.0/processes.csv)
  transcribe GNU time for each Julia process, not just Table 7's timed calls.
  These include package loading, input preparation, compilation, warm-up, GC,
  both policies and both rounds. Elapsed times are [h:]mm:ss.ss. Peak RSS
  is in KiB; do not add peaks across jobs. Some old jobs contain extra
  controls (see files_in_job versus files_in_table), so those jobs are
  not directly comparable. Peak RSS can grow even when the timed
  verification calls allocate fewer bytes.

## Observations

All 6,664 files passed in both timed rounds. The maximum q reported for
each file agrees with the historical record. In the release campaign, lazy
verification took 904.51 s vs 1,067.13 s for eager, excluding loading;
it was faster on 3,177 of 3,332 paired starts. The endpoint enclosures
agree exactly between the two modes in each round. The logs record
the comparison, not the coordinates of the resulting enclosures.

Do **not** interpret the change from the preprint as a paired speedup.
Only 141 starts have the same CPU model in both replay campaigns: 135
Wilkinson starts and six ED starts. Those verification totals are nearly
unchanged, and this subset contains none of the large dense systems.
The largest observed process peak was 4.56 GiB in the release campaign
vs 3.01 GiB previously, despite lower aggregate verification allocations.

## Protocol

The 44-problem cohort has 3,332 starts per mode. Verify all 42,752 tubes
and 39,420 links in each mode. Compare both policies exactly at their
endpoint enclosures in every round. This is a consistency check; the
root proof comes from the tube, node and link tests, not the comparison.
The two modes share the 46,084 serialized boundary boxes and interpolation
degrees. Only 104 paths have all radii identical. One pair has different
additional explicit columns. There are 135,095 stored nodes in eager mode;
a lazy file does not certify the discarded interior samples.

For each batch, warm up both modes on its first start of each system.
Reverse order for a second measured round. Hash reading precedes the
timers, so loading means warm-cache reading and parsing. A full GC before
each load is outside the timers. The second timer calls
verify_certificate(input, start, witness) on the loaded object and includes
the node and tube checks and reconstruction of the predictor and matrix.
In-call GC and residual compilation count. Preparation of the inputs,
hashing, endpoint comparisons, compression and reports do not.
Report sums of per-file medians over two measured rounds before rounding.
Generation excludes numerical tracking and serialization. Its total is not
a same-CPU baseline for verification.

## Reproduce

Run `sh paper/check.sh` to audit the two campaigns offline. It checks
the archive digests, individual SHA-256 hashes against the separate
generation tables, expected round order, tube and node counts, links,
success status, maximum q < 1 and paired endpoints. It also checks the
standalone replay summarizer against Table 7. See [drivers](../drivers/README.md)
to execute the actual verifier without numerical tracking.

## Sources

* [Paired generation](https://github.com/klee669/CertifiedHomotopyTracking.jl/actions/runs/51547636712)
  and [ED seed 1 retry](https://github.com/klee669/CertifiedHomotopyTracking.jl/actions/runs/51599105699).
  Full archives are in ../benchmark/raw/, independent tables in
  ../benchmark/tables/. gl16 and gl37 are filtered out of mixed batches;
  the single-control gl36 job is not needed in the new run.
* [Historical replay](https://github.com/klee669/CertifiedHomotopyTracking.jl/actions/runs/51786583209)
  and its GAP dependency retries are preserved in arxiv/ and workflows/.
  These runs used the package tree of 4b2fee9. The archives include the
  additional original inputs; the per-file CSV is filtered.
* [Release replay](https://github.com/klee669/CertifiedHomotopyTracking.jl/actions/runs/52348822072)
  on Ubuntu 24.04 with Julia 1.12.6. One pinned CPU and one Julia/BLAS
  thread per batch. The workflow checks source, project and manifest hashes.
  The v2.1.0/ ZIP files have matching JSON provenance and checksums.
  They are included for offline use; collect.py is an optional maintainer
  tool for downloading and validating the public job archives.
