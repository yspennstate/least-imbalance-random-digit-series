# Least imbalance for random digit series

A research preprint by Yitzchak Shmalo, December 2026. Written with AI assistance.

**[Read the paper](imbalance.pdf)** · [LaTeX source](imbalance.tex) · [Recorded checks](outputs)

[Second edition, 19 December 2026](editions/v2/imbalance.pdf) · [its source](editions/v2/imbalance.tex) · [about this edition](editions/v2/README.md)

Take three random variables, each with the usual Cantor distribution. Their dependence can be chosen freely. How close can their average come to a constant? The minimum expected absolute deviation from one half is **1/45**, attained by the coupling in Section 4. The corresponding value for their sum is 1/15.

## Results

- For a two-digit Bernoulli series of real base b ≥ 2, with digit bias p, a constant sum of n copies is possible for 2 ≤ n ≤ b exactly when np is an integer.
- For fair digits and each odd n ≥ 3, the paper gives the optimum and an attaining coupling for a range starting below n. For n = 3 this includes every b ≥ 8/3. At b = 8/3 the optimum is 5/624.
- The exact error from replacing the unobserved tail by its mean has a periodic factor. For the Cantor example, from four retained digits onward each further digit divides the error by six.
- For an arbitrary bounded law, the least deviation from a prescribed target equals its Wasserstein distance of order one to the laws allowing that constant average. Section 6 gives a dual formula on the circle and a finite linear program for lattice data.

This is a follow-up to [Complete mixability of random digit series](https://github.com/yspennstate/complete-mixability-random-digit-series/blob/a2ad5037afa375fa1f79fdece4ccf2d684ee4663/paper/paper.pdf). The paper identifies what it uses from that preprint. Its final section lists five open problems.

## Reproduce the checks

Use Python 3. The first three commands use only the standard library. Run with assertions enabled. The last command also uses NumPy and SciPy. The recorded run used Python 3.13.17, NumPy 2.5.5 and SciPy 1.18.1. No external datasets are required.

```sh
python digit_bounds.py
python fair_coupling.py
python rank_certificate.py
python finite_transport.py
```

| Program | What it checks | Output |
|---|---|---|
| [digit_bounds.py](digit_bounds.py) | 1,224 comparisons with enumerated quantile intervals and a grid of 29,470 parameter triples | [Text](outputs/digit_bounds.txt) |
| [fair_coupling.py](fair_coupling.py) | Rank splits and threshold brackets for all 100 odd orders from 3 through 201 | [Text](outputs/fair_coupling.txt) |
| [rank_certificate.py](rank_certificate.py) | All 20 weighted triples in Proposition 4.2 and the seven coefficient bounds | [Text](outputs/rank_certificate.txt) |
| [finite_transport.py](finite_transport.py) | 187 digit problems with 128,880 multisets, 84 circle problems, 598,864 directed edges and 63 direct graph programs | [Text](outputs/finite_transport.txt) |

For the finite transport tests the numerical solver proposes a solution. The code checks rational primal and dual certificates. The finite computations test examples and intermediate steps. The mathematical arguments for the infinite series are in the paper.

## Build the PDF

Run from the directory containing the source with a recent TeX distribution that includes Latin Modern, AMS packages, mathtools, booktabs, TikZ, microtype and hyperref.

```sh
pdflatex -no-shell-escape -halt-on-error imbalance.tex
pdflatex -no-shell-escape -halt-on-error imbalance.tex
```

The five figures are drawn in the source. Funding, competing interests and the role of AI are disclosed in the preprint. No peer review is claimed.
