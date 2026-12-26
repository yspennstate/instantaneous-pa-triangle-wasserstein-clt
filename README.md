# Gaussian triangle limits for instantaneous affine preferential attachment: a sharp Wasserstein rate

Zenodo: [doi:10.5281/zenodo.24725314](https://doi.org/10.5281/zenodo.24725314) (all versions).

**Author:** Yitzchak Shmalo (Einstein Institute of Mathematics and the Rachel and Selim Benin School of Computer Science and Engineering, The Hebrew University of Jerusalem)

## Summary
For instantaneous affine preferential attachment ($m \ge 2$, $\delta > 0$), we prove that the multiplicity-weighted triangle count $T_n$ satisfies:
- $\mathbb{E} T_n = \kappa \log n + c_{m, \delta} + O(n^{2 \beta - 1} \log n)$ and $\operatorname{Var}(T_n) = \kappa \log n + O(\sqrt{\log n})$ with $\kappa = \frac{m^2(m - 1)(m + \delta)^2(m + \delta + 1)}{(2 m + \delta) \delta^2}$.
- Unnormalized Poisson approximation $d_{\mathrm{W}}(T_n, \operatorname{Poi}(\mathbb{E} T_n)) = O(1)$ via an adapted random-clock coupling.
- Sharp normal approximation rate $d_{\mathrm{W}}((T_n - \mathbb{E} T_n) / \sqrt{\operatorname{Var}(T_n)}, Z) = \Theta((\log n)^{-1/2})$, resolving Conjecture 8.2 of Dey and Terlov (2026) in the positive-offset regime.

## Contents
- `main.tex`, [`main.pdf`](main.pdf) — manuscript source and compiled PDF
- `figures/` — three vector PDF figures
- `explore.py`, `audit.py` — standalone exact-rational multigraph enumeration and symbolic/coupling verification scripts
- `LICENSE`, `SHA256SUMS`

## Reproducing checks
```bash
python explore.py
python audit.py
pdflatex main.tex && pdflatex main.tex
```
