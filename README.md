# Morita equivalence and higher indicators of pointed fusion categories

Zirun Nie · Version 1.0, 26 December 2026.

[Read the manuscript](paper.pdf) · [Standalone LaTeX source](paper.tex)

The paper disproves Henry Tucker’s [Conjecture 5.6, p. 358](https://msp.org/pjm/2019/303-1/pjm-v303-n1-p13-p.pdf#page=24). It classifies finite abelian groups for which all pointed fusion categories on a fixed group in one categorical Morita class have the same multiset of higher Frobenius–Schur indicator sequences of their simple objects.

## The classification

At each prime, write the primary group as a direct sum of nontrivial cyclic groups of prime-power order. The multiset is determined by the Morita class exactly when, independently at every prime, either

- all cyclic factors have one order, or
- there are two orders `p^a < p^b`, with multiplicities `m, n`, and `min(a, b−a, m, n) = 1`.

The comparison uses one simultaneous permutation at every index.

For the stronger comparison by group isomorphism, the paper gives a second classification for finite abelian groups of odd order. Each primary group must have one order of cyclic factors or two orders as above with `min(m, n) = 1` and `min(a, b−a) = 1`. The additional case `p = 3, m = n = 1, min(a, b−a) = 2` also satisfies this property.

## Sharp orders and families

The smallest counterexample for pointed categories on a fixed finite group has order 64, even allowing nonabelian groups. On `C8 × C4 × C2` one category has 24 values 1, eight values −1 and 32 zeros at the fourth indicator. Another category with an equivalent braided center has 16 values 1, eight values each of i and −i, and 32 zeros. Both sums equal 16. The least odd order is 729. At every prime `p` the smallest order among `p`-groups is `p^6`. Abelian and nonabelian groups both attain it.

For abelian groups of order `p^d`, the maximum number of different indicator multisets on one group in one Morita class grows as follows, with constants independent of the prime.

- For one fixed index `p^k` with `k ≥ 2` it is of order `d^(k−1)`.
- For entire sequences with group exponent `p^b` and `b ≥ 3` it is of order `d^((b−1)(b−2)/2)`.

Nonabelian groups also realize both lower bounds. Let `R` be the abelian maximum for entire sequences on groups of order `p^d` and exponent `p^b`. When `b ≥ 3` and `d−b ≥ 3`, the uniform estimate is `log R = Θ(b² log(1 + (d−b)/b²))`, with absolute constants. In all other cases `R = 1`. Without a restriction on the exponent the abelian maximum is `exp(Θ(d))`. The lower bound can be realized with the same center as an untwisted pointed category. The manuscript gives further examples distinguished solely by the indicators of their noninvertible simple objects.

## Reproduction

Compile `paper.tex` twice with XeLaTeX. The document uses Times New Roman for text and TeX Gyre Termes Math for formulas. No external figures or bibliography files are required.

Run the following commands from this directory with Python 3.10 or later. The second check also uses NumPy.

```text
python check_examples.py
python check_interp.py
python check_growth.py
```

The first script recomputes the small examples directly from products of cocycles, checks the pairings of 3,800 hyperbolic bases and 24 orthogonal bases by rational arithmetic, and enumerates the indicator orders in two samples with repeated cyclic orders. Its output is [examples-check.json](examples-check.json). A phase written as a fraction `x` denotes `exp(2πix)`. The key `zero` denotes a vanishing indicator.

The second script uses integer arithmetic in cyclotomic power bases. It tests 119,811 finite quadratic forms at 354,677 interior positions of the interpolation formula, including 30,608 cases in which the two endpoint sums are nonzero and the interior sum vanishes. Its output is [interpolation-check.json](interpolation-check.json).

The third script checks 225 matrices over the fields with 2, 3 and 5 elements, tests 7,485 prescribed minors, checks 1,230 instances of recovering an individual binary choice from a single moment and verifies distinct indicator distributions with one common hyperbolic center for each prime and matrix size. Its output is [growth-check.json](growth-check.json).

These finite checks support the examples and the interpolation formula. The classification and the categorical arguments are proved in the manuscript. There is no formalized proof in this version.

## Problem and version links

[Henry Tucker, Conjecture 5.6, p. 358](https://msp.org/pjm/2019/303-1/pjm-v303-n1-p13-s.pdf#page=23) · [Paper page](https://ghoulrabbit.github.io/pointed-morita-indicators/) · [Version 1.0](https://github.com/GhoulRabbit/pointed-morita-indicators/tree/v1.0) · [Citation](CITATION.cff)

Can Frobenius–Schur indicators distinguish Morita equivalent categories with the same Grothendieck ring? The least order of a pointed counterexample on a fixed group is 64. The least odd order is 729. For an abelian group, recovery holds exactly when every nontrivial primary component has one cyclic order or two orders pᵃ and pᵇ with a < b and multiplicities m, n satisfying min(a, b−a, m, n) = 1. The largest number of multisets for one abelian group of order pᵈ in one Morita class grows exponentially in d.

同一 Grothendieck 环、同一 Morita 类的融合范畴能否由 Frobenius–Schur 指标区分？Tucker 猜想 5.6 的反例、最小群阶 64、最小奇数阶 729 和所有有限阿贝尔群的充要判据。

Zirun Nie. Morita equivalence and higher indicators of pointed fusion categories. Preprint, version 1.0, 26 December 2026. https://github.com/GhoulRabbit/pointed-morita-indicators/tree/v1.0
