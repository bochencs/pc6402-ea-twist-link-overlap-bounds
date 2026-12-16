# PC-006402 · Finite-volume inequalities for zero-field Gaussian Edwards–Anderson spin glasses

**Main implication.** At fixed positive temperature, if the disorder-averaged thermal variance of the periodic link overlap tends to zero, the probability of a bounded-cost twist with macroscopic squared bond response tends to zero. This conclusion does not require the entire twist-cost distribution to be tight.

[PROOF.md](PROOF.md) defines the model and proves three estimates:

1. Eq. (1) relates twist variance, gradient and Hessian energies, and periodic link fluctuations. Hermite parity and conditional Gaussian Poincaré give separate lower-bound proofs. The latter recovers the known surface bound. The fixed-box lower constants are optimal as $\beta\downarrow0$.
2. Eq. (2) localizes the squared response to any cost interval. The scaling constraints in §2 concern mean responses, not typical interface geometry.
3. Eq. (3) bounds distance-weighted periodic site correlations using thermal variances of squared site overlap and link overlap, with no twist assumption.

The results do **not** exclude annealed equilibrium TNT, resolve replica symmetry breaking versus droplet or chaotic pairs, or determine limiting overlap laws. This is a mathematical proof with computational checks, not a Lean formalization. No priority claim is made.

## Offline reproduction

Use Python with NumPy and SymPy already installed. The reference run used Python 3.13.13, NumPy 2.5.5 and SymPy 1.14.0. From this directory run:

```sh
python3 certify_rsb_droplet.py
shasum -a 256 -c SHA256SUMS
```

Assertions must be enabled. The script regenerates [results/certificate.json](results/certificate.json) with sorted keys and prints `ALL CHECKS PASSED`. The manifest covers every file except itself. Floating-point libraries can affect last digits across environments.

**Exact checks.** SymPy expands the four-mass spectral remainder and computes the leading winding polynomial norms $(36,108,216)$ on a side-three cube. At $\beta=\log 2$ the integer-coupling square fixture uses rational weights on 256 global-sign representatives. It compares relocated partition sums, transported means and covariances, tests the trace inequality, and contracts all ordered replica pairs. Thermal link variance is approximately 0.116857217149625. This fixture is not a Gaussian average.

**Independent numerical checks.** A separate torus construction enumerates all sign representatives and applies a Walsh transform to Gibbs probabilities. XOR of masks gives product moments. Fixtures test every seam, vertex gauges, coordinate differences, and direct replica contractions for both variances. Independent Gaussian draws then test (1)–(3), the directional bound, the number-operator identities and clipped integration by parts at $u=0.05$ with $(a,K)=(0,0.25),(0.35,0.5)$.

| Box | Seed | β | Draws | Eq. (3): left / mixed / right | Controlled S/W, H/S at β = 0.01 |
|---|---:|---:|---:|---|---|
| 3×3 | 6405 | 0.65 | 16,384 | 0.262574 / 0.390549 / 0.672904 | 2.99984, 1.99998 |
| 4×3 | 6406 | 0.85 | 8,192 | 0.417830 / 0.714238 / 1.348887 | 3.99969, 2.99986 |

The first side is the winding length. “Mixed” is the intermediate squared cross-covariance bound in §3. Each stream uses one fixture draw, the main sample, then 4,096 fresh draws at each of β = 0.04 and 0.01. The control variate subtracts the sample leading squared norms from the scaled observations and restores their analytic expectations. These ratios therefore do not independently estimate the leading means.

Diagnostics report paired standard errors, using first-order linearization for nonlinear functions of means. A gap fails if negative by more than six standard errors; equality tests use absolute residuals, with a small numerical allowance. These are reproducible stress tests, not proofs of universal inequalities or thermodynamic behavior.

See [AI_TRAJECTORY.md](AI_TRAJECTORY.md) for the research chronology and [LICENSE](LICENSE) for licensing.
