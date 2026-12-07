# Inputs of the W1 ring convergence test (DESIGN r1 with AMENDMENT 1)

Committed by Wright on 2026-12-07 on Jeremiah's build go. Both files are records of W1 run 47697577145, attempt 1
(AMD EPYC 9V74, harness ad4cb05 at P 9425d7f), as uploaded to Drive from the run's artifact. The artifact itself
(16015476168) could not be downloaded here, so the sha256 values below are the Drive copies'.

| File | Drive | Use |
|---|---|---|
| A1n-full.json | 1mnV7VrJ8PD3yCbIkX9HpYH3h8fHrFlCU | ring, dr 0.05, dt 1.5e-3: the coarse arm of the baseline and of scorer check 4 |
| A2n-full.json | 1Bu8V2ojNmTH8N3M2_xHzdve5HcQ_oR8y | ring, dr 0.05, dt 7.5e-4: the fine arm |

Full sha256 values: SHA256SUMS. Read by research/w1_ring/score.py over t 0.03 to 2.1 (AMENDMENT 1 s2), these give
max |E| = 8.7839e-8 at t 1.941, R = 1.00001, time share 2.1%: FAIL as given and PASS divided by 16
(DESIGN r1 s5 hold 4).
