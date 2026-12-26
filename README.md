# 3x+1 problem: new high-Gamma and low-level numbers

Author: **Federico Finocchiaro**, Italy, with the help of Claude (Anthropic) for the code and the analysis.
Search run on 24–25 December 2026 on a laptop (Intel i5-13420H, 8 cores, 24 GB RAM).

## Results

Definitions are those of Eric Roosendaal's pages (https://www.ericr.nl/wondrous/):
E = even steps, O = odd steps of the 3x+1 trajectory, Delay = E + O,
Completeness = O/E, **Gamma = E / ln N**, Strength = 5O − 3E, Level = −floor(Strength/8).

### Gamma

Roosendaal's *Completeness and Gamma Records* table lists 7219136416377236271195
(Gamma 36.716918) as its highest candidate. This search found two larger numbers with a higher Gamma:

| N | Digits | E | O | Delay | O/E | Gamma |
|---|---|---|---|---|---|---|
| 1756856178202836089453731718904477343 | 37 | 3075 | 1864 | 4939 | 0.606179 | **36.845503** |
| 2193593325992628142783869873687772959 | 37 | 3088 | 1872 | 4960 | 0.606218 | **36.903101** |

The second number reaches the first after 13 steps of T(n) = n/2 or (3n+1)/2.
Two more numbers with Gamma above 36.716918 were found, 2082199914907064994908126481664565739 (36.830436)
and 2342474904270448119271642291872636457 (36.742812); they are not candidates, because each is larger
than a number with a higher Gamma.

### Low levels

Smallest numbers found by this search for each level. The search is heuristic, so these are not proven
to be the smallest numbers of their level. Roosendaal's main page states that the lowest known level −10
number has no less than 36 digits.

| Level | N | Digits | Delay | Strength | Gamma |
|---|---|---|---|---|---|
| −9 | 222199973142704001614285568906687 | 33 | 4316 | 76 | 36.089678 |
| −10 | 426696008908602775203523787729407 | 33 | 4410 | 82 | 36.548217 |
| −11 | 1502571458423609863747076823563008743 | 37 | 4900 | 92 | 36.626545 |
| −12 | 2193593325992628142783869873687772959 | 37 | 4960 | 96 | 36.903101 |
| −13 | 246669687963778107578565624867546761897407 | 42 | 5592 | 104 | 36.533851 |
| −14 | 5343760714673417773670290724578072192177342567 | 46 | 6157 | 113 | 36.412933 |
| −15 | 52864725470290937762814645213010861350298292219631 | 50 | 6664 | 120 | 36.247131 |

## Verifying the numbers

    python3 verify.py

The script recomputes every value with exact integer arithmetic and a 40-digit logarithm. Nothing else is
needed: each number can be checked independently of the search that found it. The values were also checked
with the C programs and with the arbitrary-precision calculator `bc`.

## Method

A beam search backwards in the tree of the compressed map T(n) = n/2 (n even), (3n+1)/2 (n odd), starting
from 1. Every node at depth d of this tree has exactly d even steps, so the smallest node at depth d gives
the highest Gamma at that depth.

* **Predecessors** of m: 2m always, and (2m−1)/3 when it is an integer and m > 2.
* **Key.** At each level the beam keeps the nodes with the smallest key
  log2(m) − P(m mod 3^16)·log2(3), where P is a precomputed table of the maximum number of odd
  predecessors that can be reached in the next 16 levels (P depends only on m mod 3^16).
* **Wide early phase** (`src/fase1.c`, 128-bit integers): from 1 with up to 100 million nodes in the first
  800 levels. This found Roosendaal's Gamma candidate 268360655214719480367 by itself, but not the larger
  candidates: their paths cross a "hill" around levels 350–550, where they look much worse than the nodes
  the beam keeps.
* **Restart from known families** (`src/collatz_gamma.c`, `src/collatz_gamma_mt.c`): Roosendaal's strength
  candidates #9, #10, #12 and #13 share a common trunk. Restarting the beam from one node of that trunk
  (level 1500 of the trajectory of 181757895437676542787284912127, file `seeds/semiA1500.txt`):
  * 2 million nodes gave the level −9 and −10 numbers;
  * 8 million nodes gave the two Gamma candidates at levels 3075 and 3088;
  * 16 million nodes, and 32 million nodes started from 131 or 121 ancestors of the best numbers
    (`seeds/semi_multi_2700.txt`, `seeds/semi_multi_1800.txt`), found the same maximum 36.903101.

  The result therefore builds directly on Roosendaal's candidates.
* Searches restarted from the family of 7219136416377236271195 (`seeds/semiB1500.txt`) and from 13 other
  families reachable from 1 did not exceed Gamma 36.716918.

## Reproducing the search

    scripts/reproduce.sh        (Linux, macOS, WSL)
    scripts\reproduce.bat       (Windows, gcc from WinLibs or MSYS2)

This compiles `src/collatz_gamma_mt.c` (OpenMP) and runs a beam of 8 million nodes from
`seeds/semiA1500.txt` to level 3100 (about 2.5 GB of RAM), then runs `verify.py`.
The file `minima_A8M.txt` lists, for each level, the smallest node of the beam; the Gamma candidates
appear at levels 3075 and 3088.

Program arguments: `collatz_gamma_mt W D frac seed K T seeds_file minima_file`
(beam width, maximum depth, random fraction, random seed, look-ahead levels, temperature,
file of starting nodes, output file). The multicore version gives exactly the same output as the
single-core `collatz_gamma.c`.

## Status

These are **candidates**, not confirmed records: confirming them would require checking every smaller
number, far beyond any existing exhaustive search. The results were sent to Eric Roosendaal on
25 December 2026.

---

**In italiano.** Questo pacchetto contiene i numeri trovati da Federico Finocchiaro il 24–25 dicembre 2026:
due candidati con gamma superiore a 36,716918 (il più alto è 2193593325992628142783869873687772959, gamma
36,903101) e i numeri più piccoli trovati per i livelli da −9 a −15. Per verificarli basta
`python3 verify.py`; per rifare la ricerca, `scripts/reproduce.sh` o `scripts\reproduce.bat`.
