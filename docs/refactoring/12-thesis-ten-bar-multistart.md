Multi-start SLP, N = 100 per cell, forward gradient, 100 iterations; 12 worker(s), 2361 s wall clock in total. Analyses = `OptimizationResult.n_evals` (every FE analysis requested, numerical gradient included, no cache credit); distinct = different designs among them (`n_evals != n_distinct` in 0 runs).

| start | variant | m | optimum % | infeasible at end % | feasible, other % | iters (median) | analyses (median) | distinct (median) | time [s] (median) | infeasible stop reasons |
|---|---|---|---|---|---|---|---|---|---|---|
| uniform | default | 0.05 | 100 | 0 | 0 | 75 | 615 | 615 | 2.8 | - |
| uniform | default | 0.1 | 100 | 0 | 0 | 68 | 527 | 527 | 4.9 | - |
| uniform | default | 0.2 | 100 | 0 | 0 | 68 | 509 | 509 | 2.4 | - |
| uniform | legacy | 0.05 | 34 | 0 | 66 | 100 | 886 | 886 | 3.6 | - |
| uniform | legacy | 0.1 | 66 | 0 | 34 | 74 | 584 | 584 | 2.6 | - |
| uniform | legacy | 0.2 | 96 | 0 | 4 | 58 | 418 | 418 | 2.0 | - |
| uniform | legacy-relative | 0.05 | 20 | 0 | 80 | 100 | 1001 | 1001 | 4.6 | - |
| uniform | legacy-relative | 0.1 | 25 | 0 | 75 | 100 | 956 | 956 | 3.6 | - |
| uniform | legacy-relative | 0.2 | 37 | 0 | 63 | 100 | 931 | 931 | 2.7 | - |
| uniform | legacy-fixed-beta | 0.05 | 34 | 0 | 66 | 100 | 886 | 886 | 2.5 | - |
| uniform | legacy-fixed-beta | 0.1 | 66 | 0 | 34 | 74 | 584 | 584 | 1.7 | - |
| uniform | legacy-fixed-beta | 0.2 | 96 | 0 | 4 | 58 | 418 | 418 | 1.2 | - |
| uniform | thesis-literal | 0.05 | 34 | 0 | 66 | 100 | 886 | 886 | 2.7 | - |
| uniform | thesis-literal | 0.1 | 66 | 1 | 33 | 70 | 554 | 554 | 1.8 | no improving step: 1 |
| uniform | thesis-literal | 0.2 | 95 | 2 | 3 | 58 | 408 | 408 | 1.2 | no improving step: 2 |
| loguniform | default | 0.05 | 100 | 0 | 0 | 77 | 638 | 638 | 1.9 | - |
| loguniform | default | 0.1 | 100 | 0 | 0 | 72 | 558 | 558 | 3.0 | - |
| loguniform | default | 0.2 | 100 | 0 | 0 | 70 | 530 | 530 | 3.2 | - |
| loguniform | legacy | 0.05 | 15 | 0 | 85 | 100 | 941 | 941 | 5.1 | - |
| loguniform | legacy | 0.1 | 44 | 0 | 56 | 100 | 871 | 871 | 4.4 | - |
| loguniform | legacy | 0.2 | 88 | 0 | 12 | 82 | 666 | 666 | 3.4 | - |
| loguniform | legacy-relative | 0.05 | 1 | 0 | 99 | 100 | 1031 | 1031 | 5.5 | - |
| loguniform | legacy-relative | 0.1 | 1 | 0 | 99 | 100 | 991 | 991 | 5.1 | - |
| loguniform | legacy-relative | 0.2 | 3 | 0 | 97 | 100 | 976 | 976 | 5.2 | - |
| loguniform | legacy-fixed-beta | 0.05 | 15 | 0 | 85 | 100 | 941 | 941 | 4.8 | - |
| loguniform | legacy-fixed-beta | 0.1 | 44 | 0 | 56 | 100 | 871 | 871 | 4.8 | - |
| loguniform | legacy-fixed-beta | 0.2 | 88 | 0 | 12 | 82 | 666 | 666 | 3.6 | - |
| loguniform | thesis-literal | 0.05 | 15 | 9 | 76 | 100 | 931 | 931 | 5.6 | no improving step: 9 |
| loguniform | thesis-literal | 0.1 | 41 | 23 | 36 | 100 | 826 | 826 | 3.2 | no improving step: 23 |
| loguniform | thesis-literal | 0.2 | 75 | 14 | 11 | 64 | 464 | 464 | 1.7 | no improving step: 14 |
| catalogue | default | 0.05 | 100 | 0 | 0 | 79 | 658 | 658 | 3.7 | - |
| catalogue | default | 0.1 | 100 | 0 | 0 | 71 | 552 | 552 | 3.1 | - |
| catalogue | default | 0.2 | 100 | 0 | 0 | 69 | 518 | 518 | 3.2 | - |
| catalogue | legacy | 0.05 | 13 | 0 | 87 | 100 | 951 | 951 | 5.3 | - |
| catalogue | legacy | 0.1 | 31 | 0 | 69 | 100 | 906 | 906 | 5.1 | - |
| catalogue | legacy | 0.2 | 88 | 1 | 11 | 100 | 941 | 941 | 5.4 | iteration limit reached: 1 |
| catalogue | legacy-relative | 0.05 | 0 | 0 | 100 | 100 | 1041 | 1041 | 6.0 | - |
| catalogue | legacy-relative | 0.1 | 0 | 0 | 100 | 100 | 1001 | 1001 | 5.7 | - |
| catalogue | legacy-relative | 0.2 | 0 | 0 | 100 | 100 | 991 | 991 | 5.7 | - |
| catalogue | legacy-fixed-beta | 0.05 | 13 | 0 | 87 | 100 | 951 | 951 | 5.4 | - |
| catalogue | legacy-fixed-beta | 0.1 | 31 | 0 | 69 | 100 | 906 | 906 | 5.2 | - |
| catalogue | legacy-fixed-beta | 0.2 | 88 | 1 | 11 | 100 | 941 | 941 | 5.4 | iteration limit reached: 1 |
| catalogue | thesis-literal | 0.05 | 12 | 5 | 83 | 100 | 936 | 936 | 5.6 | no improving step: 5 |
| catalogue | thesis-literal | 0.1 | 22 | 32 | 46 | 100 | 786 | 786 | 5.2 | no improving step: 32 |
| catalogue | thesis-literal | 0.2 | 74 | 16 | 10 | 100 | 726 | 726 | 4.6 | no improving step: 15, iteration limit reached: 1 |
| mix | default | 0.05 | 100 | 0 | 0 | 74 | 604 | 604 | 3.6 | - |
| mix | default | 0.1 | 100 | 0 | 0 | 68 | 518 | 518 | 2.9 | - |
| mix | default | 0.2 | 100 | 0 | 0 | 67 | 508 | 508 | 2.8 | - |
| mix | legacy | 0.05 | 79 | 0 | 21 | 100 | 791 | 791 | 4.3 | - |
| mix | legacy | 0.1 | 95 | 0 | 5 | 86 | 740 | 740 | 4.3 | - |
| mix | legacy | 0.2 | 99 | 0 | 1 | 60 | 440 | 440 | 2.7 | - |
| mix | legacy-relative | 0.05 | 50 | 0 | 50 | 100 | 1001 | 1001 | 5.3 | - |
| mix | legacy-relative | 0.1 | 50 | 0 | 50 | 100 | 931 | 931 | 5.0 | - |
| mix | legacy-relative | 0.2 | 50 | 0 | 50 | 100 | 896 | 896 | 4.9 | - |
| mix | legacy-fixed-beta | 0.05 | 79 | 0 | 21 | 100 | 791 | 791 | 4.7 | - |
| mix | legacy-fixed-beta | 0.1 | 95 | 0 | 5 | 86 | 740 | 740 | 4.4 | - |
| mix | legacy-fixed-beta | 0.2 | 99 | 0 | 1 | 60 | 440 | 440 | 2.5 | - |
| mix | thesis-literal | 0.05 | 79 | 0 | 21 | 100 | 791 | 791 | 4.2 | - |
| mix | thesis-literal | 0.1 | 78 | 21 | 1 | 58 | 438 | 438 | 2.4 | no improving step: 21 |
| mix | thesis-literal | 0.2 | 93 | 6 | 1 | 59 | 429 | 429 | 2.4 | no improving step: 6 |
| upper | default | 0.05 | 100 | 0 | 0 | 74 | 598 | 598 | 3.2 | - |
| upper | default | 0.1 | 100 | 0 | 0 | 69 | 534 | 534 | 3.0 | - |
| upper | default | 0.2 | 100 | 0 | 0 | 68 | 508 | 508 | 2.8 | - |
| upper | legacy | 0.05 | 41 | 0 | 59 | 100 | 866 | 866 | 4.6 | - |
| upper | legacy | 0.1 | 74 | 0 | 26 | 61 | 461 | 461 | 2.6 | - |
| upper | legacy | 0.2 | 98 | 0 | 2 | 57 | 407 | 407 | 2.3 | - |
| upper | legacy-relative | 0.05 | 28 | 0 | 72 | 100 | 986 | 986 | 5.3 | - |
| upper | legacy-relative | 0.1 | 32 | 0 | 68 | 100 | 931 | 931 | 5.1 | - |
| upper | legacy-relative | 0.2 | 55 | 0 | 45 | 100 | 906 | 906 | 4.9 | - |
| upper | legacy-fixed-beta | 0.05 | 41 | 0 | 59 | 100 | 866 | 866 | 4.8 | - |
| upper | legacy-fixed-beta | 0.1 | 74 | 0 | 26 | 61 | 461 | 461 | 2.6 | - |
| upper | legacy-fixed-beta | 0.2 | 98 | 0 | 2 | 57 | 407 | 407 | 2.6 | - |
| upper | thesis-literal | 0.05 | 41 | 0 | 59 | 100 | 866 | 866 | 4.8 | - |
| upper | thesis-literal | 0.1 | 74 | 2 | 24 | 61 | 461 | 461 | 2.9 | no improving step: 2 |
| upper | thesis-literal | 0.2 | 98 | 0 | 2 | 57 | 407 | 407 | 2.3 | - |

legacy: 1 infeasible ends; start max violation of those min/median/max = 1.7/1.7/1.7; of the feasible ends median 1.0 (max 7.1).

legacy-fixed-beta: 1 infeasible ends; start max violation of those min/median/max = 1.7/1.7/1.7; of the feasible ends median 1.0 (max 7.1).

thesis-literal: 131 infeasible ends; start max violation of those min/median/max = 0.9/3.1/6.4; of the feasible ends median 0.7 (max 7.1).
