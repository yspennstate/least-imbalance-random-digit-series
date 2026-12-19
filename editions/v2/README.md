# Least imbalance for random digit series

The average of three random variables with the Cantor distribution cannot be constant. Its minimum mean absolute deviation from $1/2$ is $1/45$. For a fair two-digit series we give an optimal coupling for odd orders $n$ from an explicit base below $n$ onwards. At order three the formula holds down to base $8/3$. We also compute the exact error of truncation in this range. With arbitrary digit bias $p$ and real base $b\ge2$, a constant sum of $n$ copies is possible for $2\le n\le b$ exactly when $np$ is an integer. The proof conditions on the number of ones in the first column. It gives quantitative lower bounds even when the ranges of consecutive column counts touch. For general bounded laws we also express the least imbalance as a maximum over subadditive functions on the circle and give a finite linear program for lattice data.

[Read the paper](imbalance.pdf) · [LaTeX source](imbalance.tex) · [Table of notation](imbalance.pdf#page=21) · [Notation map](imbalance.notation.json) · [Zenodo](https://doi.org/10.5281/zenodo.25422813)

## Reproduction

Run `pdflatex -no-shell-escape -halt-on-error imbalance.tex` three times. The [reproduction instructions](../../README.md#reproduce-the-checks) give the commands and the recorded outputs for the finite examples.
