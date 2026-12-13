# Research log

Zongzheng Zhang, with OpenAI Codex assisting in derivation, drafting, coding and verification.

1. Read [proposal #728](https://github.com/OpenRSI-Foundation/physics-commons/issues/728) and the [fixed-node solution](https://github.com/JHollenb/physics-commons-results/blob/1462568179c5682c4b8948a7dc4ce9d1e24b0501/wave-three/optics/mixed-bias-polarimetry/baseline.md). Kept the stated adversarial envelope and the disk bound. The optical calibration is supplied. No optical data were collected.
2. Used the product lower bound to constrain the displacement from the left endpoint. A product with one relaxed zero gives a second lower bound for each node separately. Together these force separation on the same scale as the entire cluster.
3. Rescaled real Schur interpolation to remove singular differences. The last divided difference fixes the alternating signs. Minimized the resulting gap functional via interpolation at all but the last Chebyshev extremum and strict convexity.
4. Extended to second order using the exact linear response at zero data and the last Schur parameter squared. Differentiating the interpolation polynomial gives a diagonal Hessian in free positions, hence a closed shift formula. Checked the two-point specialization against the general coefficient and the original stationary equation.
5. Certified rational examples using a supporting plane obtained from the null space of the Pick matrix. Tested asymptotic coefficients and gradients separately in multiprecision, including nonspecial tuples for the value expansion. Added a rational-node calculator that checks the final, rounded design.
6. Checked the deterministic sequential variant by tracing zero readings. The same proof also exposes which term first depends on the local slope of a smooth noise profile.

The finite checks use synthetic inputs. See [the trace](trace/README.md) for selected command outputs. The mathematical claims refer to the proposed problem as written, without an assertion of literature priority.
