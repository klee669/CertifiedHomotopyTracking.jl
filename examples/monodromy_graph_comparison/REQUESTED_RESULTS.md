# Palindrome and partially squared degree 8

100 trials per graph. Complete graph rows use the existing original result files (without `_new`). New runs use `posteriori=true` and are restricted to flower/book, cycle ranks 3 and 6. Existing complete results were produced separately and are not a controlled tracker comparison.

| Family | Rank | Graph | Source | Full group % | Root count % | Width % |
|---|---:|---|---|---:|---:|---:|
| palindrome_8 | 3 | complete | existing | 21 | 44 | 65 |
| palindrome_8 | 3 | flower | posteriori | 36 | 62 | 63 |
| palindrome_8 | 3 | book | posteriori | 31 | 52 | 59 |
| palindrome_8 | 6 | complete | existing | 66 | 78 | 89 |
| palindrome_8 | 6 | flower | posteriori | 88 | 94 | 96 |
| palindrome_8 | 6 | book | posteriori | 78 | 86 | 94 |
| squared_8 | 3 | complete | existing | 35 | 54 | 81 |
| squared_8 | 3 | flower | posteriori | 67 | 85 | 91 |
| squared_8 | 3 | book | posteriori | 45 | 62 | 90 |
| squared_8 | 6 | complete | existing | 83 | 87 | 98 |
| squared_8 | 6 | flower | posteriori | 100 | 100 | 100 |
| squared_8 | 6 | book | posteriori | 91 | 94 | 98 |

Requested new comparisons completed: 8/8.

## Observed trends

- Full-group recovery follows flower > book > existing complete in all four family/rank comparisons. The increases for flower over complete are 15 and 22 percentage points for palindrome (ranks 3 and 6), and 32 and 17 points for partially squared.
- At rank 6, palindrome flower gives 88/94/96 percent (group/root count/width), compared with book 78/86/94 and existing complete 66/78/89.
- Partially squared flower at rank 6 recovers all three metrics in all 100 observed trials; this is an empirical 100/100 result, not a general guarantee.
- Width does not uniformly improve: palindrome rank 3 has 65 percent for existing complete versus 63 for flower and 59 for book. Small differences with 100 trials should not be treated as reliable rankings.
- These are equal-cycle-rank comparisons, not equal-edge-budget comparisons. At rank 3, complete/flower/book use 6/9/7 edges; at rank 6, they use 10/18/13. Additional edges and vertices can contribute to improved recovery. Complete is archival data, while flower/book use the current posteriori tracker, so the table does not isolate a pure graph-topology effect.

Validation: each of the eight new files contains trial IDs 1 through 100 exactly once; group-failure and root-count summaries match the trial records; no exceptions were caught by the trial loops. This does not assert that every individual path certification succeeded.
