# Disproof of the Generalized Mrs. Gerber's Lemma Conjecture on Finite Abelian Groups

The minimum sum-entropy function fails to be convex on the cyclic group of order 3 for every non-endpoint fixed entropy, and on every odd-order finite abelian group divisible by 3 for fixed entropies sufficiently close to the maximum.

**Manuscript** [Read the paper (PDF)](paper/paper.pdf)  
**Status** Public preprint · **Zenodo version** v1 · 2026-12-01

## Problem and prior work

For a finite abelian group $G$, let $f_G(x,y)$ be the minimum of $H(X+Y)$ over independent $G$-valued random variables with Shannon entropies $x$ and $y$, measured in nats. In [Conjecture 1](https://arxiv.org/abs/1207.6355), Varun Jog and Venkat Anantharam asked whether $x \mapsto f_G(x,y)$ is convex for every fixed $y$. They proved convexity for finite abelian groups of order $2^n$ and reported numerical evidence for cyclic groups of orders 3 and 5. [Goldin and Burshtein](https://arxiv.org/abs/1502.02925) reported related numerical nonconcavity near the uniform boundary in ternary polar coding.

## Main result

- **Lemma 1.** For every finite abelian group, the right-endpoint derivative at fixed interior entropy equals the square of the largest nontrivial Fourier coefficient magnitude among probability distributions of that entropy.
- **Theorem 1 and Corollary 1.** On the cyclic group of order 3, convexity fails for every fixed $0<y<\ln 3$. An explicit three-point example has a certified gap greater than $1.2915331199 \times 10^{-9}$ nats above the chord.
- **Theorem 2.** For odd group order $N$ divisible by 3, convexity fails for every fixed $y$ in the interval $(\ln N-\eta_0,\ln N)$, where $\eta_0=\min\{25/5184,9/[8(N+8)^2]\}$.

**Scope** The paper disproves the universal convexity conjecture and gives the failure ranges above.

## Reproduce

Use the [verification instructions](code/README.md) to repeat the symbolic checks and the 60-digit interval calculation for the explicit counterexample. The [JSON certificate](artifacts/generalized_mgl_disproof_certificate.json) records the outward-rounded bounds and the additional checks.

## Records and versions

- [Zenodo v1](https://doi.org/10.5281/zenodo.24721332) · Preferred paper record. The repository PDF matches the deposited file.

## Citation

See [CITATION.cff](CITATION.cff) for the preprint citation. Include the Git commit when referring to a specific implementation or certificate.

## License

See [LICENSES.md](LICENSES.md) for the manuscript and software licenses.
