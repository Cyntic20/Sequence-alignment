# Sequence Alignment

A from-scratch implementation of pairwise protein sequence alignment,
written for Week 1 of the Team 4 computational biology project. It
performs both global (Needleman-Wunsch) and local (Smith-Waterman)
alignment using the BLOSUM62 substitution matrix, and checks its own
output against Biopython.

## Background

Two protein sequences are compared by lining them up and scoring the
result. Each pair of aligned residues scores according to BLOSUM62, a
matrix built from observed substitution frequencies in related proteins,
and each gap costs a fixed penalty of -8. The best alignment is the one
with the highest total score.

Finding it by trying every possibility is impossible for real sequences,
so dynamic programming is used instead: a grid is filled one cell at a
time, where each cell holds the best score achievable up to that point.
Global alignment forces both sequences to be aligned end to end; local
alignment allows the best-scoring region alone to be reported, with
negative scores reset to zero.

## Files

| File | Purpose |
|------|---------|
| `align.py` | The alignment implementation: BLOSUM62 lookup, grid filling and traceback for both global and local alignment |
| `bench.py` | Times this implementation against Biopython on sequences of increasing length |
| `compare.py` | Aligns real protein sequences and compares the scores with Biopython |
| `test_align.py` | Tests covering identical sequences, gaps and known scores |

## Requirements

Python 3.12 with `biopython` and `matplotlib`. Tests require `pytest`.

```
pip install biopython matplotlib pytest
```

## Running it

```
python -m pytest        # run the tests
python bench.py         # timing comparison
python compare.py       # scores on real proteins
```

## Results

### Speed against Biopython

Both implementations were run on random sequence pairs of increasing
length. Scores matched in every case, confirming the implementation is
correct.

| Length | This implementation (s) | Biopython (s) | Scores match |
|-------:|------------------------:|--------------:|:------------:|
|     50 |                  0.0020 |       0.03679 |     yes      |
|    100 |                  0.0101 |       0.00006 |     yes      |
|    200 |                  0.0312 |       0.00014 |     yes      |
|    400 |                  0.1291 |       0.00036 |     yes      |
|    800 |                  0.5330 |       0.00169 |     yes      |

Runtime grows roughly with the product of the two sequence lengths, as
expected for a dynamic programming method that fills an m x n grid.
Biopython is faster because its inner loop is compiled C rather than
Python; the first Biopython row includes one-off import and setup cost,
which is why it looks slower at length 50.

### Alignment scores on real proteins

| Pair                 | Global | Local | Biopython global | Biopython local |
|----------------------|-------:|------:|-----------------:|----------------:|
| alpha vs beta        |    264 |   264 |              264 |             264 |
| alpha vs myoglobin   |     61 |   108 |               61 |             108 |
| alpha vs GFP         |   -492 |    24 |             -492 |              24 |

All six values match Biopython exactly.

Alpha and beta haemoglobin are close relatives, so the whole length of
both sequences aligns well and the global and local scores are identical.
Myoglobin shares the globin fold but has diverged further, so the local
score is higher than the global one: a well conserved core exists, but
forcing the ends to align costs more than it gains. GFP is unrelated,
and its strongly negative global score reflects the gap penalties
incurred by aligning two sequences that have nothing in common; the small
positive local score of 24 is background similarity rather than evidence
of homology.

## Conclusion

The implementation reproduces Biopython's scores exactly on every test,
which validates the dynamic programming logic and the BLOSUM62 handling.
It is slower, as a pure Python implementation must be, but the purpose
here is a transparent and verifiable implementation rather than a fast
one.
