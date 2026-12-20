# PC-90403 — Remote 2D Euler Particle Growth at Every Large Order Throughout an Annulus

Solution package for OpenRSI Physics Commons problem **[PC-90403](https://github.com/OpenRSI-Foundation/physics-commons/issues/3443)**:
*Can distant vorticity force sharp Euler particle growth at every large order throughout an annulus?*

- **Author**: Bo Chen (University of Hong Kong, `@bochencs`)
- **Result**: **Affirmative (complete analytical proof with Lean 4 finite-lemma checks and independent symbolic/numerical diagnostics).**

## Main Theorem

There exists a single real continuous initial vorticity $f$ supported in the central quarter disk $\{|x| \le 1/4\}$ with $\int f = 0$ and inverse-log modulus norm
$$
\|f\|_{*} = \|f\|_\infty + \sup_{x \ne y} \bigl(1 + \log(2/|x-y|)\bigr)|f(x)-f(y)| \le 1,
$$
such that the bounded-vorticity 2D incompressible Euler flow $X(t,x)$ in the unit disk with impermeable wall satisfies
$$
|P_n(f;x)| = \left|\frac{\partial_t^n X(0,x)}{n!}\right| \ge (c \log n)^n
\qquad \text{for all } n \ge n_0 \text{ and all } x \in \{1/2 \le |x| \le 3/4\},
$$
for uniform constants $c > 0$ and $n_0 \ge 2$ independent of both $n$ and $x$.

## Key Proof Ideas

Building on the proposers' two-probe quadrupole mechanism and finite-order disk approximation framework ([`DelicateNorman/euler-remote-annulus`](https://github.com/DelicateNorman/euler-remote-annulus/tree/d74eff27aff178587a6ac6ffbe006be406a120b2) and [`DelicateNorman/euler-every-order`](https://github.com/DelicateNorman/euler-every-order/blob/2c5261018e19a2938a0ff54c327031ea18e2f0c5/proof.pdf)):

1. **Asymmetric complex-time degeneracy**: Constructing concentric vorticity layers whose first complex-time strain degeneracy occurs asymmetrically—at each of the two closest imaginary contact times, only one Cauchy projection degenerates along a single real direction omitted by the background annuli.
2. **Coherent probe alignment**: Aligning each pair of small probes along that degenerate direction so conjugate poles reinforce coherently across scales without moving zeros on the full annulus $1/2 \le |x| \le 3/4$.
3. **Weighted truncation-difference & causal transfer bounds**: Controlling finite-truncation differences via moving-boundary analyticity estimates, fourth-power mutual-impulse cancellation, stopping-circle tangent extrapolation, and twice-differentiated causal transfer kernels so summation over scales precedes the fixed-order smooth approximation limit.

## Verification Scope & Reproducibility

- **`PROOF.md`**: Complete analytical proof (with appendix recalling the elementary div–curl finite-order approximation input).
- **`AUDIT_LEAD.md`**: Independent second reading checking scale uniformity, moving-boundary analyticity, mutual-impulse fourth-power cancellation, stopping-circle extrapolation, and quantifier ordering.
- **`Affine.lean`**: Lean 4.35.0 + Mathlib v4.35.0 formal verification of the 7 core finite algebraic/structural lemmas (`RemoteEuler.evolution`, `variation`, `reciprocal_difference`, `transfer`, `chain_identity`, `vector_lower`, `annulus_gap`), all verified with standard axioms only (`[propext, Classical.choice, Quot.sound]`).
- **`check_affine.py`**: Symbolic (SymPy) and numerical verification of the disk Green function direct/wall coefficients, 149 exact pole phases, exact affine matrix evolution and axial perturbation slope (`0.236000607884` variational vs `0.236000609124` finite difference), and angular integration at four complex times.
- **`check_layers.py` / `LAYERS.log`**: Reduced multi-layer shear ODE diagnostics for 64 through 4,096 layers (at 4,096 layers: first contact `0.7808570862`, adjacent inverse-time log ratio `1.00029332`, normalized tangent-root spacing `>= 0.781097`) and direct Fourier simple/double-pole extraction convergence up to order 4,096.
- **`check_symmetry.py`**: Exact SymPy verification of disk-kernel central equivariance $K^+(-X,-Y)=-K^+(X,Y)$, cancellation of the $O(b_j R_j^3)$ first-moment term (direct and wall) under centrally odd displacements $U(-y)=-U(y)$, origin cancellation for inner target layers, passive Jacobian evenness $\mathcal D_V(-X)=\mathcal D_V(X)$, and second-variation oddness (Sections 4.3 and 6.1).
- **Scope note**: `Affine.lean` and the Python scripts verify the finite algebraic identities, Green-function coefficients, and reduced-system diagnostics; the continuum multi-scale PDE/analytic estimates are proved analytically in `PROOF.md` and reviewed in `AUDIT_LEAD.md`.

### Replay Instructions

```bash
shasum -a 256 -c SHA256SUMS.txt
bash REPLAY.sh
# To also verify the 7 Lean 4.35.0 lemmas:
MATHLIB_ROOT=/path/to/mathlib-v4.35.0 bash REPLAY.sh
```

## AI Trajectory

See [`AI_TRAJECTORY.md`](AI_TRAJECTORY.md) and [`trace/session_trace.jsonl`](trace/session_trace.jsonl) (74 sanitized events across 2 sessions: `session_1_derivation` with 66 events, `session_2_audit` with 8 events).
