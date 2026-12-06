# XPv4 D=128 on the lattice-sieve lifting

**Nearest-pair sieve over a 2^20 point cloud in R^128** on the XPv4 page
hierarchy, with a brute-force FP32 oracle.

Each 128-d vector is indexed in pages of 256 and chunks of 16. For B = 8 queries
`q_b`, B pairs are planted by construction (`V = q_b - e`, `e ~ N(0, 3.5)`). For
each query the program finds the best `<q_b, K_t>` above a threshold
`min_dot = 0.70 * peak`, pruning pages/chunks with the exact dual bound

```
UB(B) = min( sum_d max(Q_d L_B[d], Q_d U_B[d]),  <Q,mu_B> + |Q| R_B )
```

both provably `>= max_t <Q,K_t>`. The recovered best value and index are checked
against the exhaustive scan.

**This is a nearest-neighbour / pair-sieve demo, not cryptanalysis**: no lattice
basis, no LWE instance, no reduction. The "short" vectors are planted on
purpose; the useful part is that the branch-and-bound finds them exactly with
far less work.

## Measured on this machine (i7-7660U, 2 cores, WSL Ubuntu, gcc 13.3)

N = 1,048,576, D = 128, B = 8 queries, `||v|| ~ 100`, `SIGMA=0.1 FRAC=0.70`:

```
Build+index: 21622.1 ms | BQ=8
Recall: brute 8/8 | XPv4 8/8 | best value match 8/8 | chunks 0.00% | bounds 0 viol
Time: brute 2271.5 ms | XPv4 34.8 ms (65.3x)
RESULT: PASS
exit 0
```

- **Recall 8/8** for both the brute force and XPv4, and **8/8 best-value match**.
- **0 bound violations** over every page and chunk for all 8 queries.
- **Pruning is near-total (0.00%)**: at `SIGMA=0.1` the pages are very tight and
  the threshold is 70% of the peak, so essentially only the planted pages are
  opened. The 65.3x is real but degenerate; looser clusters (`SIGMA=0.5`) or a
  lower `FRAC` open far more chunks, closer to the original's 43-79%.

## Honest limits

- The bounds are exact FP32 real arithmetic (the XPv4 algebra, not the int8
  quantized production kernel).
- The planted pairs make the answer known; this does not test discovery.
- One synthetic cloud. Tight clustering makes the pruning fraction collapse, so
  the speedup is not representative of a harder instance.
- No lattice reduction is involved.

## Build and run

Linux or WSL (POSIX):

```bash
gcc -O3 -march=native xp_lattice_sieve_d128.c -o xp_lattice_sieve_d128 -lm
./xp_lattice_sieve_d128                  # SIGMA=0.1 FRAC=0.70
SIGMA=0.5 FRAC=0.5 ./xp_lattice_sieve_d128
```

or `./run.sh` / `make run`.

## License

MIT.
