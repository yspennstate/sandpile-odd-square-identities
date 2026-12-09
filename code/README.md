# Programs for "Odd square sandpile identities from even ones by duplicating the central cross of the potential"

All programs use exact integer arithmetic on one core. The C programs need only a C compiler; the Python scripts need only the standard library.

| Program | Paper | Output |
|---|---|---|
| `parity_check.c` (with `sandpile_core.h`) | Remark 5.3: Theorem 1.1 and Lemmas 3.1–4.1 checked for 1 ≤ c ≤ 100; values of A_x and b_x; the even sides with some A_x = 0; Corollary 1.3(i) | `data/parity_check_c1_60.txt`, `data/parity_check_c61_100.txt` |
| `central_square.c` (with `sandpile_core.h`) | Remark 6.1: Kaiser's index r_m, the even square of twos, and the odd cross pattern, for 1 ≤ m ≤ 100 | `data/central_square_m1_100.txt` |
| `dm_certificate.py` | Proposition 1.4 and Remark 7.1: Dartois–Magnien configurations for even sides 2..30, the side-18 table of −u, burning rounds, the mod-41 invariant, exact rational solutions | `data/dm_certificate.txt` |
| `rectangles.py` | Remark 7.2 (seeds with all A_x = 1, widths 0 ≤ l, l' ≤ 3, p ≤ 15) and Open problem 4 (duplication for even n × m rectangles, 2 ≤ n ≤ m ≤ 40; all-ones class for sides 2..40) | `data/rectangles.txt` |

Build and run, from the directory containing `main.tex`:

```sh
gcc -O2 -o /tmp/parity_check code/parity_check.c
/tmp/parity_check 1 60   > data/parity_check_c1_60.txt     # about 15 s
/tmp/parity_check 61 100 > data/parity_check_c61_100.txt   # about 2.5 min
gcc -O2 -o /tmp/central_square code/central_square.c
/tmp/central_square 1 100 1 > data/central_square_m1_100.txt   # about 3 min
python3 -I code/dm_certificate.py 30 > data/dm_certificate.txt  # about 20 s
python3 -I code/rectangles.py 40 40 15 > data/rectangles.txt  # about 1 min
```

Method: the identity e_n is computed as the stabilization of 6 − (6)°, and the potential u_n as minus the toppling count of stab(e_n + e_n). The programs then check Δu_n = e_n with zero exterior values (so e_n is in the zero class) and recurrence by Dhar's burning algorithm (so e_n is the identity).

Columns of `parity_check` output, one row per c (even side 2c, odd side 2c+1); 1 means the check passed:
`ok_lapE burnE ok_lapO burnO` (Δu = e and recurrence for both sides), `dup_equal` (equation (1.1) and items (a)–(c)), `minA maxA #A0 #A2` (range of A_x and the number of x ≤ c with A_x = 0 and with A_x = 2), `minb maxb arm_zeros` (range of b_x and number of zeros), `d_nonneg colmax_center minM_at_c minM` (Lemma 3.1(b), Corollary 3.2, Lemma 3.3), `path_burns` (Lemma 4.1 for the full word b_1..b_{2c}), `DM_equal DM_diff_sites DM_diff_grains` (whether the Dartois–Magnien configuration with l = l' = 1 equals e_{2c+1}, and its defect), `counts_exact` (Corollary 1.3(i)), `A0_initial_segment` (the zeros of A form an initial segment at the outer end).
