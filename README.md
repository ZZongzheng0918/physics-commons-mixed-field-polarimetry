# Where to measure a quartic electromagnetic coefficient

Zongzheng Zhang · Tsinghua University

[Full proof](proof.md) · [Proposed problem #728 by Jake Holl](https://github.com/OpenRSI-Foundation/physics-commons/issues/728) · [Original calibrated model and fixed-node baseline](https://github.com/JHollenb/physics-commons-results/blob/1462568179c5682c4b8948a7dc4ce9d1e24b0501/wave-three/optics/mixed-bias-polarimetry/baseline.md) · [Work log](log.md) · [Selected verification trace](trace/README.md)

## Answer

The measurement returns an estimate of a bounded analytic response at $u=P^2$. The target is one twelfth of its value at zero. Moving the biases closer to the smallest allowed $u=a$ reduces noiseless extrapolation error, but separating the biases controls how much adversarial error gets amplified. With $A=a/R$, $D=1-A^2$, $h=(\epsilon/(M a^{3/2}))^{1/m}$ and $C=2^{1-1/m}$, the optimal worst-case absolute error for $d_p$ is

$$
E_m=\frac M{12}\left[A^m+A^{m-1}D\,mC h+O(h^2)\right].
$$

Use $u_i=a+RD h C(1-\cos((i-1)\pi/m))$ for $1\le i\le m$ at small noise. The first point is exactly $a$ at the true optimum. For $m=3$, for example, the second point is one third of the way from the first to the third. The ratio concerns $u=P^2$.

The [proof](proof.md) gives the next term of the error and each position, uniqueness for sufficiently small noise, and a linear estimator. Its global lower bound includes all clusters and repetitions. The theorem covers every fixed integer $m\ge2$. It assumes the specified analytic bound and calibrated error envelope. The small-noise threshold depends on the parameters.

## Reproduction

Run from this directory with Python 3 and assertions enabled. The rational checks use the standard library. The other scripts also need mpmath (tested with 1.1.0).

```sh
python -I -B exact_checks.py
python -I -B asymptotic_checks.py
python -I -B design.py 3 1/4 1/2 1e-9 --readings 1 1 1
```

- [Exact replay](records/exact.txt) verifies the two baseline radii, the collision witness, and rational primal and dual Pick certificates on test designs for $2\le m\le10$. Floating point selects rational test inputs only. Each certificate covers every permitted vector of zero-data values at those fixed nodes.
- [120-digit replay](records/asymptotic.txt) compares the unscaled Schur lift with the closed coefficients, tests a displaced family as well as the leading nodes, and checks the corrected free-node gradients for $2\le m\le12$ and $A$ equal to 0.07, 0.25, 0.6 and 0.95. It also solves the two-bias stationary equation numerically. These are diagnostics. The general proof does not rely on numerical tolerances.
- [Design example](records/example.txt) uses $A=1/4$, $B=b/R=1/2$ and $\eta=\epsilon/(M a^{3/2})=10^{-9}$ with three illustrative readings. The corrected rounded nodes give $12E(X)/M$ about 0.01590469983. The limiting noiseless infimum is 0.015625.

## Calculator

Supply `m A B eta` as above. The default applies both terms of the position formula. The option `--leading` retains just the leading term. The algorithm rounds $\sqrt{x_i/A}$ to a rational grid with `--digits` decimal places and recomputes $x_i$ and $\delta_i$ exactly. Select sufficient precision to resolve the gaps and any desired correction. The asymptotic regret orders in the proof concern unrounded formulas. A fixed finite grid cannot resolve arbitrarily small gaps.

The inputs $A,B,\eta$ are treated as exact rational numbers. If rounding an error envelope, use a conservative upper value. The program checks feasibility and certifies the fixed-design radius by rational arithmetic. It exits on a failed certificate, collision or interval violation. A successful certificate attests only to the selected nodes at the supplied noise. Use `--exact` to print the rational results. Large weights can cancel. Evaluate with adequate precision, or provide exact decimal or fractional measurements after `--readings`. Convert the output to physical units by multiplying the nodes by $R$ and the normalized radius by $M/12$. The optional estimate already includes the factor $1/12$ for raw $y_i$.

The original problem is a proposal. Its issue number is distinct from a permanent Physics Commons identifier. No official checker verdict is claimed.
