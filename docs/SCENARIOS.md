# The scenarios, in formulas

Every benchmark problem is a sparse, symmetric positive definite matrix $Q$ of order $n$. In
statistics it is usually the precision matrix of a Gaussian vector,

```math
x \mid y \sim \mathcal N(\mu,\; Q^{-1}), \qquad \Sigma = Q^{-1},
```

and the task is to find the marginal variances $\Sigma_{ii}$ and the covariances $\Sigma_{ij}$ of
neighbours ($Q_{ij} \neq 0$) without computing all $n^2$ entries of $\Sigma$.

For models with observations $y = A x + \varepsilon$, $\varepsilon \sim \mathcal N(0, \sigma^2 I)$ and prior
$x \sim \mathcal N(0, Q_0^{-1})$, the matrix is

```math
Q = Q_0 + \tfrac{1}{\sigma^2} A^\top A .
```

(For the smooth trend the prior is improper: $Q_0 = D^\top D$ is singular, and the data make $Q$ positive definite.)

Notation used below:

* $I_n$ is the identity and $\otimes$ the Kronecker product.
* $T_m$ is the $m \times m$ second-difference matrix: 2 on the diagonal, $-1$ next to it.
* $Z$ is an indicator matrix: $Z_{oi} = 1$ if observation $o$ belongs to level $i$, else 0.
* Variances are 1 unless stated. The constants hardly matter for speed; the pattern does.

## Time series and smoothing

### Time series, AR(1)

```math
Q = 0.05\, I_n + T_n, \qquad n = 100{,}000 .
```

The process $x_t = \phi x_{t-1} + \varepsilon_t$ has a tridiagonal precision matrix proportional to
$1+\phi^2$ on the diagonal and $-\phi$ beside it. The ratio $2.05 = (1+\phi^2)/\phi$ gives
$\phi = 0.8$, with innovation variance 0.8. Only the first and last diagonal entries differ from the textbook
matrix (2.05 instead of 1.25).

### Smooth trend (RW2)

A trend whose second differences are random, observed with noise of variance 100:

```math
x_t - 2x_{t+1} + x_{t+2} \sim \mathcal N(0, 1), \qquad y_t \sim \mathcal N(x_t, 100),
```

```math
Q = D^\top D + 0.01\, I_n, \qquad D_{t,\cdot} = (\dots, 1, -2, 1, \dots), \qquad n = 100{,}000 .
```

### Penalized splines

```math
Q = B^\top B + D^\top D + 0.01\, I_n, \qquad n = 50{,}000 .
```

$B$ has $3n$ rows with 11 neighbouring nonzeros each, like a spline basis in which every
observation touches 11 basis functions; $D^\top D$ penalizes roughness and $0.01 I_n$ is a small ridge. $Q$ is a band matrix with
10 entries on each side of the diagonal. The nonzeros of $B$ are random numbers, not real spline values.

## Mixed models

### Nested random effects

Observation $o$ in group $i$, which lies in region $r(i)$, with one covariate $z_o$:

```math
y_o = u_{i} + v_{r(i)} + \beta_0 + \beta_1 z_o + \varepsilon_o, \qquad u_i, v_r, \beta \sim \mathcal N(0, 1),
```

```math
Q = I_n + A^\top A, \qquad A = \begin{bmatrix} Z_u & Z_v & X \end{bmatrix}, \qquad n = 100{,}002 .
```

There are 90,909 groups with 4 observations each, and 10 groups per region. The two columns of $X$ make two rows of $Q$
completely full.

### Crossed random effects

```math
y_o = u_{i(o)} + v_{j(o)} + \varepsilon_o, \qquad Q = I_n + \begin{bmatrix} Z_u^\top Z_u & Z_u^\top Z_v \\ Z_v^\top Z_u & Z_v^\top Z_v \end{bmatrix}, \qquad n = 20{,}000 .
```

19,048 levels of $u$ and 952 of $v$ (say, pupils and schools with free movement), and 190,480
observations with both levels drawn at random.

### Groups + 40 fixed effects

```math
y_o = u_{i(o)} + \sum_{k=1}^{40} X_{ok}\beta_k + \varepsilon_o, \qquad Q = I_n + \begin{bmatrix} Z^\top Z & Z^\top X \\ X^\top Z & X^\top X \end{bmatrix}, \qquad n = 50{,}040 .
```

50,000 groups with 5 observations each. $X$ is dense, so 40 rows and columns of $Q$ are full.

### Animal model (pedigree)

Breeding values $a \sim \mathcal N(0, A)$ with one record per animal. The relationship matrix $A$ follows
from each animal's sire $s(i)$ and dam $d(i)$; as is common, inbreeding is ignored, which makes it an approximation:

```math
a_i = \tfrac12 a_{s(i)} + \tfrac12 a_{d(i)} + m_i, \qquad \mathrm{Var}(m_i) = \begin{cases} 1 & \text{parents unknown} \\ \tfrac12 & \text{parents known} \end{cases}
```

```math
Q = A^{-1} + I_n = (I_n - P)^\top M^{-1} (I_n - P) + I_n, \qquad n = 10{,}000,
```

where $P$ has $\tfrac12$ in the columns of the parents and $M$ is diagonal with entries
$\mathrm{Var}(m_i)$ (Henderson's rules). Animals 1 to 500 are founders. Each later animal draws two parents from
the 1,000 animals before it (draws before the first animal become animal 1; the 41 animals that get it twice
count as founders). Sex is ignored.

## Spatial models

### Spatial grid

A conditional autoregression on an $m \times m$ lattice, $m = 316$:

```math
x_i \mid x_{-i} \sim \mathcal N\!\left(\frac{1}{4.01} \sum_{j \sim i} x_j,\; \frac{1}{4.01}\right), \qquad Q = T_m \otimes I_m + I_m \otimes T_m + 0.01\, I_{m^2} .
```

### Spatial mesh (SPDE)

The Matérn field used by INLA solves the stochastic equation $(\kappa^2 - \Delta) x(s) = \mathcal W(s)$.
Finite elements $\psi_i$ on an irregular triangle mesh give

```math
Q = \kappa^4 C + 2\kappa^2 G + G C^{-1} G, \qquad C_{ii} = \int \psi_i, \qquad G_{ij} = \int \nabla\psi_i \cdot \nabla\psi_j,
```

with $\kappa = 25$ and $n = 39{,}494$ mesh nodes.

### Space-time

A spatial field at 20 time points that evolves as an AR(1) process ($\phi = 0.8$ as above):

```math
Q = \left(0.05\, I_{20} + T_{20}\right) \otimes \left(G + \tfrac12 I_{625}\right)^2 + 0.01\, I_n, \qquad n = 20 \cdot 25^2 = 12{,}500,
```

where $G$ is the graph Laplacian (defined under "Networks") of a $25 \times 25$ grid.

### 3D field

```math
Q = T_m \otimes I_m \otimes I_m + I_m \otimes T_m \otimes I_m + I_m \otimes I_m \otimes T_m + 0.01\, I_{m^3}, \qquad m = 30,\; n = 27{,}000 .
```

## Networks and real data

For a graph with edge weights $w_{ij} \ge 0$, the graph Laplacian is

```math
G_{ij} = \begin{cases} \sum_k w_{ik} & i = j \\ -w_{ij} & i \ne j \end{cases} \qquad\Longrightarrow\qquad x^\top G x = \sum_{i < j} w_{ij} (x_i - x_j)^2 ,
```

so neighbours are pulled towards each other. All three problems use $Q = G + 0.1 I_n$.

* **Social network:** $n = 15{,}000$ and $\tfrac32 n$ random pairs, each adding weight 1 (a repeated pair
  gets weight 2, self-pairs are dropped), so 3 neighbours on average.
* **US counties (real):** `USCounties` from the R package Matrix, 3,111 counties. Neighbours share a border or
  corner, with weight $w_{ij} = 1/\sqrt{d_i d_j}$, where $d_i$ is the number of neighbours of $i$.
* **World 1-degree cells (real):** `wrld_1deg` from Matrix, 15,260 land cells, neighbours within a cut-off
  distance, same weights.

## The other problems on the performance page

**2D SPDE.** $Q = (G + 0.1 I_n)^2$ with $G$ the Laplacian of a square grid: a regular-grid version of the mesh model.

**Random pattern with a share $\delta$ of nonzeros.** Exactly $(\delta n^2 - n)/2$ pairs $i < j$, drawn at random, are
nonzero, so that $\delta$ is the share among all $n^2$ entries, diagonal included. $Q_{ij} = -w_{ij}$ with $w_{ij}$ uniform on
$(0, 1)$, and $Q_{ii} = 0.1 + \sum_{j \ne i} w_{ij}$.

**Random graph with $k$ nonzeros per row.** As the social network, with $\tfrac{k-1}{2} n$ random pairs.

**With $k$ dense rows.** A matrix $Q_0$ of order $n_0$ (chain or 2D grid), bordered by random columns:

```math
Q = \begin{bmatrix} Q_0 & B \\ B^\top & (1 + n_0/1000) I_k \end{bmatrix}, \qquad B_{ij} \sim \mathcal N(0, 0.01^2) .
```

## What the methods compute

After reordering by a permutation $\Pi$, all exact sparse methods factor
$\Pi Q \Pi^\top = L D L^\top$ and use the recursion of Takahashi, from the last column to the first. With
$S$ the rows where column block $J$ of $L$ is nonzero:

```math
\Sigma_{S,J} = -\,\Sigma_{S,S}\, L_{S,J}, \qquad \Sigma_{J,J} = D_{J,J}^{-1} + L_{S,J}^\top\, \Sigma_{S,S}\, L_{S,J} .
```

Here $L$ is block unit lower triangular ($L_{J,J}$ is the identity), $D_{J,J}$ is a dense block, and $\Sigma$ is in the permuted
order. Only entries on the pattern of $L$ are ever needed. The methods differ in how they do it:

| Method | How |
|---|---|
| selinv, TMB | $J$ is a block of columns, so the products use fast dense kernels |
| sparseinv, mgcv, excursions | the same recursion, one column at a time |
| INLA | the same quantity; the algorithm depends on the solver its external program selects |
| LMMsolver | differentiates the factorization: $\partial \log\lvert Q\rvert / \partial Q_{ij} = (2 - \delta_{ij}) \Sigma_{ij}$ |
| `solve`, dense inverse | all of $\Sigma$, at least $n^2$ numbers |
| Monte Carlo | samples $x^{(k)} \sim \mathcal N(0, \Sigma)$ and averages $\Sigma_{ii} \approx \frac{1}{Q_{ii}} + \frac{1}{K} \sum_{k=1}^{K} \Big(\frac{1}{Q_{ii}} \sum_{j \ne i} Q_{ij} x_j^{(k)}\Big)^2$ |
