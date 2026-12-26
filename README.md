# Structural bounds and exact cube certificates for rainbow distances

Zenodo: [doi:10.5281/zenodo.24733736](https://doi.org/10.5281/zenodo.24733736) (all versions).

**Author:** Yitzchak Shmalo (Einstein Institute of Mathematics and the Rachel and Selim Benin School of Computer Science and Engineering, The Hebrew University of Jerusalem)

## Summary

A finite Euclidean point set $X \subset \mathbb{R}^d$ is *rainbow* if all $\binom{|X|}{2}$ pairwise distances are distinct. This paper proves:

1. **Maximal rainbow cover and explicit exponential envelope (Lemma 2.1, Theorem 2.2):** Every rainbow-$m$-free set in $\mathbb{R}^d$ satisfies $F_m(d) \le 2 K^d - q^d$ and $R_d(m) \le 2 K^d - q^d + 1$, where $t = m - 1$, $q = \binom{t}{2}$, and $K = (t + 1) q$.
2. **Linear bound under bounded hyperplane and sphere occupancy (Theorem 2.3):** If every affine hyperplane contains at most $H$ points and every positive-radius sphere at most $S$ points, then $|X| \le q(H + t S) - t(t - 2)$; in particular, for $H = d$ and $S = d + 1$, every set of at least $12 d + 7$ points contains a rainbow $4$-subset.
3. **Constant-weight polynomial lower bound (Proposition 3.1):** For $s = \binom{m}{2} - 1$ and $d + 1 \ge s$, $R_d(m) \ge \binom{d+1}{s} + 1$.
4. **Integer cut formulation, parity obstruction, and exact cube thresholds (Proposition 4.1, Theorems 4.2 and 4.3):** For the minimum dimension $h(m)$ of a binary cube $\{0,1\}^d$ containing a rainbow $m$-subset, the parity lower bound $L(m) = \min_{0 \le k \le m} \max\{2 k(m-k) - 1, 2(\binom{m}{2} - k(m-k))\}$ equals $\binom{m}{2}$ if and only if $m$ or $m - 2$ is a perfect square. Explicit integer witnesses certify $h(3) = 3$, $h(4) = 6$, $h(5) = 11$, and $h(6) = 15$, implying $R_5(4) \ge 33$, $R_{10}(5) \ge 1025$, and $R_{14}(6) \ge 16385$.
5. **Full-dimensional Euclidean Gram obstruction (Proposition 5.1):** The rational positive definite Gram matrix $G_{ij} = (\min(i,j) + i \mathbf{1}_{i=j})/2$ ($1 \le i,j \le d$) realizes $d + 1$ affinely independent points in $\mathbb{R}^d$ with $d$ distinct squared distances and no scalene triangle.

## Contents

- `main.tex`: LaTeX manuscript (`amsart`).
- [`main.pdf`](main.pdf): Compiled PDF manuscript.
- `verify.py`: Standalone Python 3.8+ standard-library verification script (exact integer and `fractions.Fraction` arithmetic) validating the parity square classification ($3 \le m \le 100$), all four cube witnesses and cut reconstructions, exhaustive binary subset and cut-multiplicity checks, maximal rainbow covers on the $3 \times 3$ grid, envelope recurrences, sparse-bound monotonicity, constant-weight layers, exact $LDL^{\mathsf T}$ Gram factorizations ($1 \le d \le 24$), and 8 negative tamper tests.

## Reproducing the verification

```bash
python3 verify.py
```

## License

This repository and its accompanying Zenodo record are released under Creative Commons Attribution 4.0 International (CC BY 4.0).
