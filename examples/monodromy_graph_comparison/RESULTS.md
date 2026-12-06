# Homotopy graph comparison

Results with 100 completed trials per condition. Root-count recovery uses the first-edge correspondence count, as in the original scripts. Tracking time excludes group computations and explicit between-trial garbage collection; processes ran concurrently, so timings are descriptive.

| Family | Graph | V | E | Rank | Trials | Full group % | Root count % | Width % | Median tracking seconds | Mean tracking seconds | Retried errors |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| generic_7 | complete | 4 | 6 | 3 | 100 | 34 | 38 | 38 | 4.004 | 4.885 | 0 |
| generic_7 | flower | 7 | 9 | 3 | 100 | 33 | 42 | 42 | 15.520 | 14.849 | 0 |
| generic_7 | book | 5 | 7 | 3 | 100 | 36 | 39 | 39 | 8.428 | 8.548 | 0 |
| generic_7 | complete | 5 | 10 | 6 | 100 | 69 | 70 | 70 | 10.819 | 10.471 | 0 |
| generic_7 | flower | 13 | 18 | 6 | 100 | 93 | 94 | 94 | 19.235 | 19.555 | 0 |
| generic_7 | book | 8 | 13 | 6 | 100 | 88 | 89 | 89 | 15.497 | 18.846 | 0 |
| even_8 | complete | 4 | 6 | 3 | 100 | 22 | 41 | 67 | 4.337 | 4.638 | 0 |
| even_8 | flower | 7 | 9 | 3 | 100 | 39 | 63 | 77 | 14.753 | 13.405 | 0 |
| even_8 | book | 5 | 7 | 3 | 100 | 31 | 54 | 60 | 6.366 | 5.660 | 0 |
| even_8 | complete | 5 | 10 | 6 | 100 | 72 | 77 | 85 | 8.964 | 8.744 | 0 |
| even_8 | flower | 13 | 18 | 6 | 100 | 88 | 92 | 97 | 15.095 | 15.194 | 0 |
| even_8 | book | 8 | 13 | 6 | 100 | 76 | 85 | 88 | 10.811 | 10.367 | 0 |
| even_8 | complete | 6 | 15 | 10 | 100 | 91 | 92 | 98 | 11.884 | 12.285 | 0 |
| squared_8 | flower | 7 | 9 | 3 | 100 | 67 | 85 | 91 | 0.856 | 1.262 | 0 |
| squared_8 | book | 5 | 7 | 3 | 100 | 45 | 62 | 90 | 0.796 | 0.916 | 0 |
| squared_8 | flower | 13 | 18 | 6 | 100 | 100 | 100 | 100 | 4.861 | 5.305 | 0 |
| squared_8 | book | 8 | 13 | 6 | 100 | 91 | 94 | 98 | 1.688 | 2.093 | 0 |
| palindrome_8 | flower | 7 | 9 | 3 | 100 | 36 | 62 | 63 | 0.822 | 1.289 | 0 |
| palindrome_8 | book | 5 | 7 | 3 | 100 | 31 | 52 | 59 | 0.844 | 1.007 | 0 |
| palindrome_8 | flower | 13 | 18 | 6 | 100 | 88 | 94 | 96 | 6.309 | 6.473 | 0 |
| palindrome_8 | book | 8 | 13 | 6 | 100 | 78 | 86 | 94 | 1.838 | 2.306 | 0 |

Completed result files across archived and current experiments: 21. Recorded trials: 2163. Current requested scope is in REQUESTED_RESULTS.md.

`complete` = complete graph; `flower` = triangles sharing one vertex; `book` = triangles sharing one edge.

Palindrome/squared rows use `results_posteriori`; generic/even rows use `results`. Interrupted runs and smoke runs are excluded.

## Completed comparisons

Rates below are full group / root count / width, in percent.

- generic_7, cycle rank 3: complete: 34 / 38 / 38; flower: 33 / 42 / 42; book: 36 / 39 / 39.
- generic_7, cycle rank 6: complete: 69 / 70 / 70; flower: 93 / 94 / 94; book: 88 / 89 / 89.
- even_8, cycle rank 3: complete: 22 / 41 / 67; flower: 39 / 63 / 77; book: 31 / 54 / 60.
- even_8, cycle rank 6: complete: 72 / 77 / 85; flower: 88 / 92 / 97; book: 76 / 85 / 88.
