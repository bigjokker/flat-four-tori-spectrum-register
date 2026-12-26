# Verification guide

**Version 1.0.0.** Use a standard Python 3.11 or later. Only the digest printed by `theta.py` stores four-byte unsigned C integers; all arithmetic uses Python integers. Test from the extracted directory. The programs use only the standard library, do not download anything and create no result files. On Windows, `py -3` can replace `python`. The switches `-I -B` isolate the interpreter and suppress bytecode files.

## 1. Check the files and a few examples

```text
python -I -B audit.py
python -I -B check.py
```

The first checks the list of 34 payloads in [SHA256SUMS](SHA256SUMS) and each digest. Files not listed there are not examined. To check the data alone, use `python -I -B inputs.py`. The short mathematical check reads the data, reproduces the last rival at 4482, checks two complete theta comparisons, tests the two thin families and intersects the two normalized paths.

## 2. Choose a depth of verification

```text
python -I -B check.py --inverse
python -I -B check.py --full
```

Each command includes the preceding mathematical checks. The inverse run covers all 2,356 inverse problems and the real-parameter calculations. The full run also proves the coefficient comparisons through the modular bounds for all groups. Allow several minutes on one core for the full run. The printed lines below are progress markers. A failed check stops with a nonzero exit status.

```text
Register      5,189 matrices, 1,879 pairs and 477 triples
Group 4482    finite 24345, exact 24371, with volume 24255 and 24345
Two examples  all coefficients agree through the bounds 32 and 192
Reciprocity   four endpoint tests, exceptional depths 37 and 59
Unknown unit  244 segments, 29646 intersections tested
All inverses  913 identifies the list, 8229 suffices outside 4482
Middle P     327 intervals and 922 single values
Middle D     504 intervals and 1361 single values
Theta series  all 2356 components agree through their bounds
PASS
```

The short check stops after the line about the unknown unit and prints `PASS`. The inverse check ends after the two middle-range lines and prints `PASS`.

## 3. Inspect individual claims

| Paper section | Command following `python -I -B` | What to check |
|---|---|---|
| Main 3–4 | `census.py --group 0` | Two members with determinant 961, upper bound 89. |
| Main 5, 8–11 | `census.py` | Identification table, rank counts, most demanding examples. |
| Main 11 | `census.py --group 722 --json` | Attempt 2 at cutoff 258 with 89 entries: the counting convention on page 11. |
| Main 6–7 | `theta.py` | Groups 0, 2, 422, 459 and 4482 through their individual modular bounds. |
| Main 6–7 | `theta.py --group 422` | Three arrays, common level 682, inclusive cutoff 192. |
| Main 12–20 | `ends.py --json` | All line segments are constructed in memory. Inspect counts, surviving columns at finite stages and the fixed-volume quadratic equations. |
| Main 20 | `census.py --group 4482` | Four cutoffs, in the original register units. |
| Companion 2–6, 18 | `rays.py` | The four endpoint spectra and first disagreements. |
| Companion 7–14 | `window.py --json` | Wrong first gaps, survivors at 129/2 and four scaled prefixes. |
| Companion 15–18 | `rays.py --at D 1/57` | Sharp answer 59. |
| Companion 19–22 | `compact.py --side D --json` | 504 open cells and 1,361 scalar checks including the three coincidences. |
| Companion 23–26 | `shape.py --json` | Shared parameter intervals, six integral maps, three sharp examples. |

In the middle-range proof of the companion, `compact.py` treats each open cell with affine entries on closed subintervals of its closure. Every parameter where a comparison changes, where an assignment or a prospective map holds at one point only, or where an interval shrinks to a point is saved and rechecked as a single rational value, together with a direct test whether the two signs coincide. The three one-class values on each family are those with two equal coordinate weights.

In a single-group inverse calculation the number after “sufficient entries” is an upper bound. An optimality claim requires a separate argument in the text. A component ID is its smallest matrix ID.

Use `theta.py --all` to run the full coefficient comparison alone. For a partial calculation, `theta.py --range 0 499` includes every component whose first ID lies between the endpoints, inclusive. The IDs of different members can straddle such a boundary without splitting a comparison. Add `--json` to print the per-group summaries instead. Without `--json`, `theta.py --all` ends with the digest of the 2,356 summaries in increasing ID order, which is

```text
be06d3f5224983ae379bd68335a206b00e2da71afe6c790fc92917ddde4d91f9
```

## 4. Conventions for reimplementation

1. Count the positive entries with multiplicities. The code generally stores one representative of each pair of opposite vectors, including imprimitive vectors. The odd cutoff 63 forces the 32nd pair. In general the first 2m + 1 entries give every value below that of pair m + 1 with its multiplicity, and the value of pair m + 1, but not how many pairs share that value. Use only the lengths strictly below that pair for the compact check.
2. The inverse calculation represents an ordinary Gram by twice that matrix. The theta check separately takes an even integral form, multiplying the whole component by two only when needed. Its coefficient arrays count one sign per nonzero pair and one copy of the origin.
3. In the long-direction analysis, the second ternary example in the main article is half the reciprocal form of the companion. Thus its endpoint at 232 is printed as 464 by `rays.py`. The thin-direction comparisons use t times the squared lengths, with t the inverse parameter. The last test in `window.py` clears an additional denominator of eight.
4. For `rays.py --at P 2/129`, supply the original positive parameter as an integer, decimal or fraction. The answer is 37. A middle-range answer labelled “sufficient” need not be optimal.
5. The success counts 897, 1,453, 4, 1, 0 on page 11 of the main paper belong to the procedure in `lattice.py`. It requests a longer input as soon as an axis needs d + d_i > C, in axis order, even if another axis of the same partial basis has no admissible product. Discarding such a basis first gives 898, 1,452, 4, 1, 0, because component 722 then succeeds at its first cutoff.
6. The integer and rational computations are exhaustive within bounds proved in the two papers. A successful hash check tests integrity only. The default mathematical check omits the large loops.

## Reading the sources

The archive includes [paper.tex](paper.tex) and [families.tex](families.tex). Typesetting is optional. Both PDFs were built with Tectonic 0.17.0 and a cached TeX bundle, setting `SOURCE_DATE_EPOCH=1798243200` and `TZ=UTC`. Rebuild a copy of each source in a separate empty directory. The command for a populated matching cache is `tectonic --only-cached paper.tex` or `tectonic --only-cached families.tex`. A different engine or bundle may produce different PDF bytes.
