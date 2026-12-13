# Five explicit stabilizer AME states

`submission/states.json` contains both warm-ups and all three primary cells. The official checker returns **L3, raw score 35, open results 0**. The points conversion in the task statement gives $20+8(35-30)/7=25.71$ rounded to two decimals.

| State | Construction | Half-party sets checked |
|---|---|---:|
| AME(10,5) | Twisted circulant | 252 |
| AME(12,5) | Four circulant blocks of order 3 | 924 |
| AME(14,7) | Twisted circulant | 3,432 |
| AME(18,11) | Twisted circulant | 48,620 |
| AME(18,13) | Twisted circulant | 48,620 |

## Reproduce

Run from the package root with a C++17 compiler and Python 3.10 or newer. The search starts from seed 35 for each cell and writes JSON to standard output. The verifier uses only the Python standard library.

```sh
work=$(mktemp -d)
clang++ -std=c++17 -O3 -pthread construct.cpp -o "$work/construct"
"$work/construct" > "$work/states.json"
cmp "$work/states.json" submission/states.json
python3 -B verify.py
```

To repeat the official check, set `TASK` to the directory containing `tests/check.py`:

```sh
RSI_CHECK_WORKERS=6 python3 -B "$TASK/tests/check.py" submission
```

`check_output.txt` records the checker response. `Proof.md` derives the stabilizer and the finite rank certificate. `log.md` records search parameters and outcomes.
