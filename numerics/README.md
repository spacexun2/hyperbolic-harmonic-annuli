# Numerical widths in Appendix A

[Python script](annuli_numerics.py) · [Recorded output](annuli_numerics.out) · [Paper](../paper/main.pdf)

The nine examples use the finite-disk maps from [Kalaj, Section 4.2](https://arxiv.org/pdf/2612.05854v1#page=8). For each triple of radii $a,b$ and polygon size $N$, the script solves a radial boundary value problem, develops rays to locate the inner contour, and estimates the width using a trial potential and a trial flux.

From the repository root, with Python, NumPy and SciPy installed, run

```sh
python numerics/annuli_numerics.py
```

The recorded run used Python 3.12.10, NumPy 2.5.3 and SciPy 1.18.1. The optional `--quick` flag selects only the coarsest grid. The full run uses three grids. Level 2 supplies the paper's table, with `width_lo` for the potential and `width_hi` for the flux. The code reports the cross-column difference quotients for each pair of outer radii. The paper quotes their midpoint.

## Checks and interpretation

Run `python -B numerics/check_half_radius.py` from the repository root with assertions enabled. This [rational check](check_half_radius.py) reads the 27 recorded rows, checks the barrier comparison at the energy cutoff and verifies the tail bounds at the earlier ray integration limit $T/2$. The minimum certified margin in the analytic distance estimate exceeds 0.013. [Recorded output](check_half_radius.out)

- A round annulus of known width 2 gives 2 in both columns.
- For $a=0.25$ and $b$ increasing from 256 to 4096, the slope with respect to $\log b$ is approximately 0.6667 for $N=3$ and 0.5000 for $N=4$.
- The output reports changes under mesh refinement, interpolation checks at extra angles, axis comparisons, and the boundary value solver's residual. Rounding and library versions can affect the last digits.

The two columns are floating-point estimates. Their separation does not certify the total error. Each row concerns one construction. The theorem about the supremum uses a separate analytic argument. The examples keep the inner radius fixed and do not test a joint limit near a critical radius.
