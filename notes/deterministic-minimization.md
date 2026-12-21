# Replacing the stochastic search in `qclab.discord`

Status: design note, December 2026. Nothing here is implemented in qclab yet; the
two-qubit case has been solved deterministically in Python inside the BECproject
repository (`Source/minimization/deterministic/exact_discord_check.py`) and used to
validate the results produced by the current `discord.m`.

## 1. What is being minimized

With the definitions of Modi et al., PRL 104, 080501 (2010), the discord of a state
`rho` of N parties is `Q = min_chi S(rho || chi)` over classical states `chi`. Their
Theorem 2 reduces this to a minimization over local product bases: the closest
classical state is `rho` dephased in some basis `{|k_1 ... k_N>}` with `|k_n>` an
orthonormal basis of party n, and for a dephasing `S(rho || chi) = S(chi) - S(rho)`.
Hence

    Q = min over product bases of  S( diag_basis(rho) )  -  S(rho),

i.e. the minimum Shannon entropy of the measurement statistics of `rho` over all
local projective measurements. The classical correlations and the local term follow
from the minimizer `chi*`: `C = S(chi* || chi*_1 (x) ... (x) chi*_N)`,
`L = S(pi_rho || pi_chi*) >= 0`, `I = Q + C - L`.

The objective is a smooth function on a compact manifold. Its domain is the product
of the flag manifolds `U(d_n)/U(1)^{d_n}` (a basis modulo the phases of its vectors),
of real dimension `d_n^2 - d_n` per party:

| partition of the modes            | matrix | parameters |
|-----------------------------------|--------|-----------:|
| 1 site, up : down (2 + 2)         |  4x4   |   2 + 2 = 4 |
| 2 sites, site : site (4 + 4)      | 16x16  | 12 + 12 = 24 |
| 2 sites, four orbitals (2+2+2+2)  | 16x16  |  4 x 2 = 8 |
| 2 sites, up : down (4 + 4)        | 16x16  | 24 |

Product bases of finer partitions are a subset of those of coarser ones, so the
multipartite ("fully classical") discord is an upper bound on the bipartite one and
lives in a smaller space.

## 2. What the current `discord.m` does, and why it should go

The present code draws `Nc = 10000` Haar-random pairs of local unitaries and, for
each, takes a single small random step before recording the dephased entropy; the
best value over all walks is returned. Reading the code:

* the convergence test `abs(Q_ - Q) < 1e-7` is evaluated after `Q = Q_`, so every walk
  "converges" at its first accepted step: there is no annealing, only sampling;
* the starting basis itself is never evaluated (the first step perturbs it), so the
  identity basis, which is the exact optimum for many physical states, can only be
  approached: the returned Q sits systematically above the true minimum by about
  `1e-3` (observed 0.3e-3 to 4e-3 on 530 single-site states);
* the taboo list compares only against the most recently added taboo state.

For the single-site problem (4 parameters) 10^4 samples still land within ~1e-3 of
the optimum. For a 16x16 bipartite problem (24 parameters) 10^4 samples give about
`10^(4/24) ~ 1.5` points per dimension: the method does not scale, by orders of
magnitude. Coverage-based sampling is the wrong tool for a smooth low-dimensional
optimization.

## 3. Deterministic alternatives

### 3.1 Two-qubit case (done, in Python)

Parametrize each local basis by a Bloch direction, `|a_0> = cos(t/2)|0> +
e^{i p} sin(t/2)|1>` and its orthogonal complement: four parameters in total.
Multistart Nelder-Mead (the identity basis, the two superposition bases and ~60
uniform random starts; `xatol = 1e-9`, `fatol = 1e-13`). Cost about 0.5 s per state,
result exact to ~1e-12. Validation on the BECproject data:

* AFQMC single-site states (40): the minimum is the occupation basis at every point,
  `Q = I - I_SSR` to 1e-16, while the superposition basis costs 0.0075 to 1.4 bits more;
* DMFT and BCS states where the sampler had found a rotated optimum (7 tested): the
  optimizer finds the same 90-degree-tilted basis, with Q lower than the sampler's
  value by 0.3e-3 to 3e-3 (the sampler's bias);
* at half filling the state is Bell-diagonal and the closed form (occupation basis
  optimal iff `4D - 1 >= 2 phi`) is reproduced.

MATLAB port: `fminsearch` is Nelder-Mead and is in base MATLAB, so this case can be
ported verbatim without toolboxes.

### 3.2 General partitions

Nelder-Mead degrades beyond ~10 parameters; sampling is hopeless; a gradient method is
the right tool and does not degrade at these sizes.

* **Parametrization.** Per party, `U_n = expm(i H_n) * U_n^0` with `H_n` Hermitian and
  zero-diagonal (the diagonal only changes phases): exactly `d_n^2 - d_n` real
  parameters, no redundancy, any base point `U_n^0`. Alternatively optimize directly on
  the manifold with a retraction (QR or polar) and Riemannian gradients.
* **Gradient.** With `p_k = <k| U rho U^+ |k>` and `f = - sum_k p_k log2 p_k`,
  `df/dp_k = -(log2 p_k + 1/ln 2)` and `dp_k = 2 Re <k| dU rho U^+ |k>`, so the
  Euclidean gradient with respect to `U` is `G = 2 sum_k (df/dp_k) |k><k| U rho`, and
  the Riemannian gradient on the unitary group is its projection onto skew-Hermitian
  directions, `grad f = G U^+ - U G^+` (up to the convention). Each party is treated
  independently with the other parties' unitaries frozen in `rho`.
* **Optimiser.** L-BFGS with backtracking line search in the `expm` parametrization, or
  Riemannian conjugate gradient / trust region on the product of unitary groups. Both
  converge in tens to hundreds of iterations for 24 parameters; one evaluation of the
  objective and gradient for a 16x16 matrix costs microseconds.
* **Multistart.** The landscape has several basins (for X-states the occupation basis,
  the superposition bases and possibly tilted ones). Use the identity, a few symmetry-
  motivated bases and 50 to 200 Haar-random starts; report the best value and the
  number of starts that reached it. Convergence of the best value with the number of
  starts is the practical certificate; disagreement between two independent
  implementations is the red flag.
* **Real first pass.** For fermionic RDMs with real entries the optimum is typically a
  real orthogonal basis (`d(d-1)/2` parameters per party: 1 for d = 2, 6 for d = 4);
  optimize there first, then release the phases as a check.
* **Dependencies.** With base MATLAB only: `fminsearch` (two-qubit case) or a hand-written
  L-BFGS (fifty lines). With one external toolbox: Manopt (BSD) provides
  `productmanifold` of `unitaryfactory`/`stiefelcomplexfactory` and the solvers; it is
  the cleanest abstraction for the general case.

### 3.3 Proposed API

    [Q, chi, C, L, info] = qclab.discord(rho, dims, opts)

with `dims = [2 2]`, `[4 4]`, `[2 2 2 2]`, ... the local dimensions in `kron` order,
`opts.starts`, `opts.real` (restrict to real rotations), `opts.method`
(`'nm'` for `fminsearch`, `'lbfgs'`, `'manopt'`), and `info` returning the optimal
unitaries, the value from every start and the number of starts that reached the
minimum. Keep the present code as `qclab.discord_anneal` for cross-validation only;
`qclab.math.marginals` must accept `dims` as well (partial traces for any partition).

## 4. Validation plan before switching

1. Port 3.1 to MATLAB; compare against the Python implementation on the 530
   BECproject single-site states (expect agreement to 1e-10).
2. Implement 3.2; check on the same states (same answers in a bigger search space),
   on random 4x4 states against brute-force grids, and on synthetic 16x16 states
   (random two-site states, product states where Q must vanish, maximally entangled
   states where Q is known) against the Python script extended to `dims`.
3. Only then recompute data sets with the new default and retire the sampler.

## 5. Conventions to keep

* C and L follow Modi et al. (C uses the marginals of `chi*`); `I = Q + C - L` is an
  identity, useful as a numerical check, not a result.
* `Q <= S(rho || rho_dephased_in_occupation_basis) = I - I_SSR`: the right-hand side is
  always available in closed form and is a cheap upper bound and sanity check.
