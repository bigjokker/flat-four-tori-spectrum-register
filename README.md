# Recognizing 2,356 spectra of flat four-tori

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25661572.svg)](https://doi.org/10.5281/zenodo.25661572)

**bigjokker · Version 1.0.0 · 26 December 2026**

[Read the main paper](paper.pdf) · [Read the companion](families.pdf) · [Verification](VERIFY.md) · [Sources](SOURCES.md) · [Citation](CITATION.cff) · [Licenses](LICENSE.md)

## What can a listener tell from 913 numbers?

Imagine you know that a spectrum comes from one of 2,356 recorded lists. With the first 912 positive eigenvalues you can still mistake one of those lists for another. The 913th separates them. This works even if all the numbers arrive in a different unit.

Now remove the promise. Any real flat four-dimensional torus could be playing the notes. How many observations force every possible source to have the right **entire** spectrum?

| What you want to know for a target in the register | Volume unknown | Volume known |
|---|---:|---:|
| Only finitely many shapes remain | 24,345 | 24,255 |
| Only the actual isospectral shapes remain | 24,371 | 24,345 |

These are sharp worst cases over the specified lists. One list, [component 4482](paper.pdf#page=20), sets all four records. At 24,370 without volume, a third shape still fits. At 24,371 only two shapes fit. They agree for all later observations too. For every other list the proof certifies at most 8,229 entries; this is a sufficient number, not a sharp one.

For 1,879 lists the complete answer consists of two isometry classes, and for 477 it consists of three. The inputs are the ten unchanged data files of the register *Rank-four isospectral census: exact two-class fibres for 909 named spectra*, version 2026-12-11 ([doi:10.5281/zenodo.25095734](https://doi.org/10.5281/zenodo.25095734)). We check each proposed equality and allow real competitors outside the data. The results do not bound the number of observations for arbitrary flat tori.

## Try it

Extract the ZIP. In the directory containing the programs, run these commands with Python 3.11 or later. Only its standard library is required.

```text
python -I -B audit.py
python -I -B check.py
python -I -B census.py --group 4482
```

The second command checks selected examples. The third computes the four sharp bounds. Run `check.py --inverse` for all inverse problems or `check.py --full` to include all coefficient comparisons. The [verification guide](VERIFY.md) gives expected results and individual checks.

The numbers are positive Laplace eigenvalues on functions divided by 4π², with repetitions. A pair of opposite frequency vectors contributes twice. At an observation limit inside a tie the unobserved number of copies is unknown.

## Sixty-three eigenvalues on two reciprocal families

The [companion](families.pdf#page=2) varies one coordinate weight. In one direction a new frequency becomes expensive. In the other, multiples of a short vector fill the start of the list. We determine exactly when 63 observations suffice against **all** flat four-tori.

| Family | Range giving full recovery from 63 | Sharp counts at the excluded endpoints |
|---|---|---|
| P(s) | 1/259 < s < 87 | 65 and 67 |
| D(r) | 1/69 < r < 333 | 65 and 65 |

For one narrow example run `python -I -B rays.py --at P 2/129`. Two extra shapes agree through 36 entries. The next entry rules out both. See the [two explicit Grams](families.pdf#page=14).

Under the promise of one of the indicated families in these ranges, even with unknown scale, 37 entries determine the complete spectrum up to scale. Three pairs of parameter labels give the same complete list after rescaling. The [proof](families.pdf#page=23) also gives a sharp 17-entry result on the smaller middle intervals P[1/64, 65] and D[1/45, 237] together; it relies on the closed endpoint 65, where the constant part of the first family begins. The two signs give a single class exactly at s = 1/2, 1, 3/2 and r = 6, 3, 2, where two coordinate weights coincide.

## Scope and review

Both papers are computer-assisted. AI systems assisted the author with research, mathematical reasoning, programming, writing and testing. Review so far is internal and AI-assisted. There is no independent human referee report. See [the provenance and scope notes](SOURCES.md).
