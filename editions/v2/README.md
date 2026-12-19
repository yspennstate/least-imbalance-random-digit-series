# Least imbalance for random digit series

**Yitzchak Shmalo · second edition, 19 December 2026**

[Read the paper](imbalance.pdf) · [LaTeX source](imbalance.tex) · [Notation map](imbalance.notation.json) · [First edition](../../imbalance.pdf)

## Abstract

The average of three random variables with the Cantor distribution cannot be constant. Its minimum mean absolute deviation from $1/2$ is $1/45$. For a fair two-digit series we give an optimal coupling for odd orders $n$ from an explicit base below $n$ onwards. At order three the formula holds down to base $8/3$. We also compute the exact error of truncation in this range. With arbitrary digit bias $p$ and real base $b\ge2$, a constant sum of $n$ copies is possible for $2\le n\le b$ exactly when $np$ is an integer. The proof conditions on the number of ones in the first column. It gives quantitative lower bounds even when the ranges of consecutive column counts touch. For general bounded laws we also express the least imbalance as a maximum over subadditive functions on the circle and give a finite linear program for lattice data.

## This edition

The mathematics is that of the first edition. The paper is set in the traditional style, ends with a table of
notation linked to the sections and definitions, prints the full affiliation on the first page, and cites the
Math Brain paper by its DOI (10.5281/zenodo.24156239).

## Reproduction

Run `pdflatex imbalance.tex` three times. Only standard LaTeX packages are used. The programs and recorded outputs in
the repository root reproduce the finite checks; the main README gives the commands.
