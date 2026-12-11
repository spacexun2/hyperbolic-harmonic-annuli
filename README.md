# The leading coefficient for the width of hyperbolic harmonic annuli

**Xiang Qiu · 11 December 2026**

[Paper (PDF)](paper/main.pdf) · [LaTeX source](paper/main.tex) · [Numerical illustration](numerics/README.md)

For a fixed inner geodesic radius $a>0$, how wide can the source annulus of a harmonic homeomorphism be as the outer geodesic radius $b$ tends to infinity? In the hyperbolic plane of curvature $-1$, the supremal logarithmic source width satisfies

$$
L_*(a,b)=\frac{2}{k}\log b+O_a(1),
\qquad k=\left\lfloor\frac{\pi}{\arccos(\tanh a)}\right\rfloor+1.
$$

Here $k$ is the least number of sides of a regular ideal polygon with inradius strictly greater than $a$. At the inradius of a regular ideal $N$-gon, the coefficient is $2/(N+1)$.

The lower estimate and the bound on doubling times are in [Kalaj, Sections 4.1–4.2](https://arxiv.org/pdf/2612.05854v1#page=7). The paper gives the matching upper bound, including the case of tangency. Section 6 shows why the error bound depends on the inner radius. Along $a=a_N-e^{-b^2}$, where $a_N$ is the inradius of the regular ideal $N$-gon, the width is $(2/(N+1))\log b+O_N(1)$ even though the fixed-radius formula assigns $k=N$ just below $a_N$.

## Evidence

The result is supported by a written proof developed and checked with AI. It has had no human expert review or formal verification. The floating-point calculations in the appendix illustrate particular maps. The proof of the upper bound applies to all admissible maps and uses no numerical data.

## Reproduction

The manuscript is self-contained. From the repository root, build it with two passes of pdfLaTeX.

```sh
cd paper
pdflatex -no-shell-escape -halt-on-error -file-line-error -interaction=nonstopmode main.tex
pdflatex -no-shell-escape -halt-on-error -file-line-error -interaction=nonstopmode main.tex
```

Run `python numerics/annuli_numerics.py` from the repository root with NumPy and SciPy installed. The [numerical README](numerics/README.md) describes the controls and limitations. [SHA256SUMS](SHA256SUMS) records the distributed files. A local PDF build can differ in metadata.

## Citation and license

Xiang Qiu, *The leading coefficient for the width of hyperbolic harmonic annuli*, v1.2, 2026.

The code and data are available under [Apache-2.0](LICENSE). The manuscript is available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
