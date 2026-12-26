# Sources, data and scope

## Inputs

The ten JSON files under `data/register_deltas/` are unchanged copies of the project data in **bigjokker, Rank-four isospectral census: exact two-class fibres for 909 named spectra**, version 2026-12-11, [Zenodo](https://doi.org/10.5281/zenodo.25095734), [GitHub tree at the recorded commit](https://github.com/bigjokker/rank4-isospectral-census/tree/884c295641d18c16b7dab9185e4ddcbaff492ae2/data/register_deltas). The original data use [CC BY 4.0](LICENSES/CC-BY-4.0.txt). The list in [inputs.py](inputs.py) gives the ten exact byte digests. [SHA256SUMS](SHA256SUMS) independently covers the package.

Concatenate the `grams` arrays in numerical file order. The `first_id` fields start at zero. An edge record contains two IDs and a third entry which this proof does not need. The program checks 5,189 vertices and 3,310 distinct undirected edges. The components are 1,879 pairs and 477 triples. We use both sizes. A group or component label is the smallest ID in the group. The ten original filenames are retained to permit direct comparison.

## Relation to earlier work

Reused from the deposit, unchanged: the 5,189 matrices and the 3,310 proposed edges. New in this archive: the identification depth 913, the theta certificates for every component, the inverse problems against all real rivals with the bound 8,229, the four sharp bounds at component 4482 and all results of the companion.

The earlier register documented exact two-class answers for 909 named spectra. Its stored positive definite integral matrices are input here. An edge proposes an equality and is checked. The new comparison with arbitrary real competitors, across all stored components, does not assume completeness of a prior classification.

The earlier [exactly three result](https://doi.org/10.5281/zenodo.23853936) and [lattice triples](https://doi.org/10.5281/zenodo.25068466) supply context for the three-member cases. This register paper concerns uniform thresholds over the full file set. A more specialized study of the 477 triples asks for a much shorter bound when the target group is known to have three members.

The two weight families are sections of the [Conway–Sloane family, Theorem 1](https://doi.org/10.1155/S1073792892000102), with a fixed change of coordinate signs and a common choice of units. [Which lattices share a length spectrum?](https://doi.org/10.5281/zenodo.25635302) studies full spectra. This companion derives finite cutoffs without relying on that paper. The equality of the two signs is also proved directly.

For terminology see [The isospectral problem for flat tori from three perspectives](https://doi.org/10.1090/bull/1770). The modular transformation and valence bounds used here are described by [Zagier, Elliptic modular forms and their applications](https://doi.org/10.1007/978-3-540-74119-0), Section 3.2 and pages 11–12. The PDF bibliographies give the references.

## What the programs prove

- [inputs.py](inputs.py) reads the ten original files, binds their digests and checks the elementary properties and graph. Only matrix data and incidence are needed. No existing verdicts, matching certificates or solver results are consumed.
- [census.py](census.py) checks the ordered data within this set and calls [lattice.py](lattice.py) to recover possible sources. The matrices in these routines are often doubled Grams. A printed length always denotes a squared length in the indicated scale.
- [theta.py](theta.py) recomputes integer coefficients of the theta series. The order bound applies separately to every component. The program compares the entire arrays. It uses digests only for convenient reproduction of a run.
- [ends.py](ends.py) and [coordinates.py](coordinates.py) connect the two most alike lists to the varying families. The long-direction proof in the main paper also supplies the right endpoints in the companion.
- [rays.py](rays.py), [window.py](window.py), [compact.py](compact.py) and [shape.py](shape.py) give the remaining computations in the companion. The first two check the short-axis calculations, the third treats the middle intervals, and the fourth works only within the two families when scale is unknown.

A target belongs to the finite register by definition. No claim is made that all possible data up to a new determinant bound appear in it. Reproducing the finite calculations complements reading the arguments which reduce the theorems to those tests. The proofs and the internal reviews used AI assistance. No independent human referee report is included.
