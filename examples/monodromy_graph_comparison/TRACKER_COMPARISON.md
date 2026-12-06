# Tracker comparison

Same flower rank 3 graphs, same starting data, fresh graph objects per solver call. Trial 0 is warm-up and excluded. Order alternates between the two trackers. Existing long runs were stopped during measurement.

| Family | Trial | Default seconds | Posteriori seconds | Speedup | Default roots / group order | Posteriori roots / group order |
|---|---:|---:|---:|---:|---|---|
| palindrome_8 | 1 | 18.157 | 1.422 | 12.76x | 8 / 384 | 8 / 384 |
| palindrome_8 | 2 | 19.947 | 1.684 | 11.85x | 8 / 384 | 8 / 384 |
| palindrome_8 | 3 | 3.851 | 0.179 | 21.55x | 3 / 6 | 3 / 6 |
| squared_8 | 1 | 11.055 | 0.941 | 11.75x | 8 / 192 | 8 / 192 |
| squared_8 | 2 | 11.877 | 0.703 | 16.89x | 8 / 192 | 8 / 192 |
| squared_8 | 3 | 15.508 | 0.677 | 22.92x | 8 / 192 | 8 / 192 |

The six measured pairs agree in solver status, correspondence counts on every edge (all equal within each run), and generated group order. This is a small performance check, not proof that the trackers always return identical monodromy information. Times measure solve_monodromy only, including its automatic GC, excluding GAP group construction and explicit pre-run GC.
