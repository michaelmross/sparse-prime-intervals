# Sparse Prime Intervals and Sums over Zeta Zeros

**Michael M. Ross** · Research preprint · Version 7 · December 23, 2026

[Main paper (PDF, 22 pages)](https://doi.org/10.5281/zenodo.25585406) · [Supplement (PDF, 3 pages)](https://doi.org/10.5281/zenodo.25585285) · [Numerical checks](#numerical-checks)

How much information about primes in intervals of length $c\sqrt{x}$ can we recover by sampling sums over zeta zeros at just two sequences of points?

**Theorem 1** gives an exact criterion under the Riemann hypothesis (RH). The two sequences are $n^2$ and $(n+\alpha)^2$, where $\alpha$ is any fixed irrational number in $(0,1)$. The criterion applies to intervals starting at arbitrary real $x$.

## The discrete sampling theorem

Let $\psi(x)=\sum_{m\le x}\Lambda(m)$, where $\Lambda$ is the von Mangoldt function. For $D,r>0$, define the triangularly weighted sum

$$
M_D(r)=\frac{1}{r}\sum_{|\gamma|\le Dr}
\left(1-\frac{|\gamma|}{Dr}\right)(r^2)^{i\gamma},
$$

where $\gamma$ runs over the ordinates of the nontrivial zeta zeros, with both signs and multiplicities.

Under RH, the square-root scale prime number theorem

$$
\sup_{0\le c\le R}\left|\psi(x+c\sqrt{x})-\psi(x)-c\sqrt{x}\right|
=o(\sqrt{x}) \quad (x\to\infty)
$$

holds for every fixed $R>0$ if and only if, as $n\to\infty$ through the positive integers,

$$
M_{j\pi}(n)\to0 \quad\text{and}\quad M_{j\pi}(n+\alpha)\to0
\qquad\text{for every fixed integer } j\ge1.
$$

No uniform rate in $j$ is required.

**Why two sequences?** A symmetric kernel at one center sees only the even part of the local density. The irrational shift separates frequencies that give identical samples on the integer grid. Section 3 proves that in the model of bounded local densities, uniqueness fails if the cutoff spacing exceeds $\pi$ or if a single cutoff is omitted from both sequences. These examples establish sharpness only in the model.

## Sparse intervals and the limits of mean-square estimates

The paper calls a sequence of intervals $(P^2,(P+2)^2)$ **sparse** if the number of primes in each is $o(P/\log P)$ as $P\to\infty$. The expected count is asymptotic to $2P/\log P$.

- **Sections 2 and 4** characterize sparsity by averaging a squared discrepancy over positions and cutoffs. At a single suitable cutoff, sparsity forces the integral of the squared zero sum to stay bounded away from zero on every fixed interval of positive length.
- **Section 5** constructs nonnegative weights on the primes that satisfy Selberg’s mean-square estimate yet give zero weight to some intervals between consecutive prime squares. This shows why the estimate alone cannot exclude isolated exceptions.
- **Appendix A** proves, independently of RH, that an interval of length $c\sqrt{x}$ starting at $x$ contains at most $(16/5+o(1))c\sqrt{x}/\log x$ primes for each fixed $c>0$.
- **The supplement** shows that the paper’s kernel attains more than 99.5% of the optimal quotient within a sign-restricted class. It also finds optimal weights for five neighboring samples in the density model.

## Connection to Brocard’s conjecture

Under RH, Theorem 7 shows that if

$$
M_2(p+1)\le \tfrac12+o(1)
$$

as $p$ runs through the odd primes, then $(p^2,(p+2)^2)$ contains at least $(0.06218506-o(1))p/\log p$ primes. For the next prime $q$, we have $q\ge p+2$, so this would give at least four primes between $p^2$ and $q^2$ for all sufficiently large $p$.

**The displayed estimate remains open.** Section 6.4 explains its equivalence to a lower bound for a smoothed prime count at the same scale.

## Numerical checks

Run the commands from the repository root.

### Check the constants and the table

The [Node.js checker](./brocard_zero_sums_v7.cjs) requires no additional packages.

```sh
node brocard_zero_sums_v7.cjs brocard_zero_check.csv
```

It uses exact arithmetic and outward-rounded intervals for the constant certificates. It also checks finite sampling identities and audits the [numerical table](./brocard_zero_check.csv), including the prime counts for all 1,951 integer roots from 100 through 2,050. A successful run ends with `All numerical checks passed.` Omit the CSV argument to skip the table audit.

### Recompute all eleven columns

The [Python script](./brocard_zero_check.py) computes the zero ordinates locally and compares the resulting table with the supplied CSV.

```sh
python -m pip install numpy scipy mpmath
python brocard_zero_check.py --compare brocard_zero_check.csv
```

The zero calculations use floating-point arithmetic. They check numerical consistency and do not establish the open hypothesis of Theorem 7.
