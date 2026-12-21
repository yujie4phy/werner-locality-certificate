# Appendix D · Certificate for Lemma 4

From this directory, run [verify.py](verify.py) with Python 3.9 or later. Verification uses only the standard library and exact arithmetic.

```sh
python3 verify.py
```

The verifier checks each of the 2,645 decompositions once. It then reconstructs the boxes by following both branches of every bisection and checks all 10,455 leaves. A single pseudo-POVM can cover several boxes, so its directional inequalities are checked separately on each assigned box.

```text
Verified 10455 leaves
Excluded: 5044 (order, disk, weights) (1225, 919, 2900)
Caps: 563
Covered: 4848 (3 and 4 labels) (976, 3872)
Stored covers: 2645 (3 and 4 labels) (251, 2394)
```

By default the verifier reads `proof.json.gz` if present. Otherwise it decodes [proof.json.gz.b64](proof.json.gz.b64) in memory and checks the compressed bytes against SHA-256 `55cda1b2ba50bd13882c91d6b78d6fb688e23b2a0504c7d86774b5a01a884976`. The certificate contains both the bisection tree (`tree`) and the decompositions (`covers`). Verification requires neither the generator nor `partition.json`.

## Five parameters and the boxes

The code groups the parameters by vertex. Both `tree` and [partition.json](partition.json) store the coordinates in the order $(x_2,x_3,y_3,x_4,y_4)$. The initial box is $[0,3/4]\times[-1,1]^4$.

| Direction | Python variables | Split indices | Unit vector |
| --- | --- | --- | --- |
| $\hat p_1$ | Fixed | — | $(0,0,1)$ |
| $\hat p_2$ | `x2` | 0 | $(2x_2,0,x_2^2-1)/(1+x_2^2)$ |
| $\hat p_3$ | `x3`, `y3` | 1, 2 | $(2x_3,1-x_3^2-y_3^2,2y_3)/(1+x_3^2+y_3^2)$ |
| $\hat p_4$ | `x4`, `y4` | 3, 4 | $(2x_4,x_4^2+y_4^2-1,2y_4)/(1+x_4^2+y_4^2)$ |

Each internal node `[k, left, right]` splits coordinate `k` at its rational midpoint. Both halves include the midpoint. For example, `k = 2` bisects the interval for $y_3$. All indices in the files start at zero.

| Leaf in `tree` | Type | What the verifier checks |
| --- | --- | --- |
| `null` | (i) | `geometric()` excludes all admissible tetrahedra in the box. |
| `[h, signs]` | (ii) | `caps()` checks Lemma 3 with one axis and four fixed signs throughout the box. |
| Integer `j` | (iii) | `support()` checks that the pseudo-POVM reconstructed from `covers[j]` covers the box. |

### Why the tests hold throughout each box

**Type (i).** `geometric()` uses rational interval bounds. A variable such as `x3` denotes a lower endpoint and `x3_hi` its upper endpoint. The code bounds $x_i^2+y_i^2$ by `r3_min`, `r3_max` or `r4_min`, `r4_max`, restricting the upper bounds to the unit disks. It checks necessary conditions from $\hat p_1\cdot\hat p_2\leq\hat p_2\cdot\hat p_3\leq\hat p_1\cdot\hat p_3$ and $w_4=\min_i w_i$.

For example, the first ordering inequality requires $4x_2x_3+(1-x_2^2)[x_3^2+(1-y_3)^2]\geq0$. If $x_3<0$ throughout the box, the left side decreases with $x_2$ and $y_3$ and is convex in $x_3$. Its maximum therefore occurs at the lower endpoints of $x_2,y_3$ and one of the two endpoints of $x_3$. A second upper bound uses `r3_max`.

The $Y$ component of $\sum_i w_i\hat p_i=0$ and $w_3\geq w_4$ imply $0<R=(1-x_3^2-y_3^2)/(1-x_4^2-y_4^2)\leq1$. The other two components give inequalities for $w_2\geq w_4$ and $w_1\geq w_4$. The verifier bounds their coefficients from below and intersects the interval for $R$ with each resulting constraint $d+Re\leq0$. An empty intersection excludes the box. In the constraint for $w_2$, the coefficient $(1+x_2^2)x_4+x_2(1+x_4^2+y_4^2)$ is increasing in $x_2$ when $x_4\geq0$ and concave otherwise. Its minimum over $x_2$ therefore occurs at an endpoint.

**Types (ii) and (iii).** Each direction depends on at most two parameters. After clearing the positive denominators, the verifier checks that the resulting polynomials are concave. Their minima then occur at corners. This leaves at most $1+2+4+4=11$ evaluations, as shown by the four rows of the coordinate table.

- For a cap, $\hat g=\vec h/\lVert\vec h\rVert$ with a nonzero integer vector $\vec h$. At each test point, `caps()` checks $d=\epsilon_i\vec h\cdot\hat p_i\geq0$ before testing $25d^2\geq24\lVert\vec h\rVert^2$. Concavity requires $a\leq\sqrt{24/25}\lVert\vec h\rVert$ for each of $a=\epsilon_2 h_Z,-\epsilon_3 h_Y,\epsilon_4 h_Y$. For positive $a$ the code checks this by squaring.
- For $K_i=\mu_i\mathbb{1}+\vec z_i\cdot\vec\sigma$, `support()` checks $\hat p_i\cdot\vec z_i\geq\mu_i$. The quadratic coefficients for vertices 2, 3 and 4 are $(\vec z_2)_Z-\mu_2$, $-(\vec z_3)_Y-\mu_3$ and $(\vec z_4)_Y-\mu_4$. Each must be nonpositive. With three active labels the fourth effect is zero, so its inequality holds identically.

## How the verifier checks each pseudo-POVM

Each entry `[b, p, atoms, E, F]` in `covers` encodes $\mathsf K=(2\mathsf B+\mathsf P)/3$. The integer lists `b` and `p` have the same sum $S$. Dividing them by $S$ gives the weights of $\mathsf B$ and $\mathsf P$. The arrays `U` and `V` store the corresponding Bloch vectors in units of $1/S$. The function `rows()` checks the following three constructions and returns $3S$ times the rows of $\mathsf K$.

| Data | Construction | Check |
| --- | --- | --- |
| `atoms` | $\mathsf B$ | Mixture of the seven encoding frames, valid for every symmetric $\mathcal L_v$ |
| `E` | $\mathsf P$ | Mixture of projective measurements and deterministic outputs |
| `F` | $\mathsf P'=(\mathsf B+\mathsf P)/2$ | Projective simulation of the exact midpoint |

### The seven frames and their orientations

Each block `[k, labels, q, M]` specifies a frame code, an assignment of its outcomes, an integer $q$ giving the probability $4q/S$, and a matrix $M$ encoding its weighted Bloch vectors. Here $q$ denotes a mixture weight in integer units. All geometric coordinates use the indexed names above. The table lists the reference vectors before averaging over orientations. The angles in the third column are between successive directions, including the last and first.

| Frame in Appendix D | Code `k` | Angles in degrees or construction | Four times the reference Bloch vectors | Squared lengths of $u,v,w$ as applicable |
| --- | --- | --- | --- | --- |
| 1 | 6 | 150, 150 | $2u,-2u$ | $\cos^2(\pi/12)$ |
| 2 | 112 | 165, 165 | $2u,-2u$ | $\cos^2(\pi/24)$ |
| 3 | 2 | 120, 120, 120 | $2u,-u+v,-u-v$ | $3/4,9/4$ |
| 4 | 3 | 90, 135, 135 | $2u,-u+v,-u-v$ | $1/2,3/2+\sqrt{2}$ |
| 5 | 5 | 90, 120, 150 | $u,v,-u-v$ | $2,3$ |
| 6 | 7 | 60, 150, 150 | $2u,-u+v,-u-v$ | $1/4,7/4+\sqrt{3}$ |
| 7 | 1 | Orthonormal triple | $u+v,u-v,-u+w,-u-w$ | $1,1,1$ |
| 7 | 4 | First pair merged | $2u,-u+v,-u-v$ | $1,1$ |
| 7 | 0 | Both pairs merged | $2u,-2u$ | $1$ |

The independent vectors are mutually orthogonal except for code 5, where $u\cdot v=(\sqrt{3}-3)/2$. For frames 1–6 the Gram entries follow from the chord lengths $2\sin(\theta/2)$ and the vanishing sum of the chords.

For each block, `atom()` checks $MM^T\preceq q^2 G$, where $G$ is the Gram matrix of the independent reference vectors. By the singular value decomposition argument in Appendix D, this ensures that the block can be realized by mixing orthogonal transformations of its frame. Each block can use its own mixture. The verifier reconstructs its outcome vectors from the rows of $M$ using the linear combinations in the table and sums the contributions at each label.

The verifier uses a rational lower bound on $G$ in the positive semidefinite order and checks every principal minor on at most three rows. For code 5 the two diagonal entries are reduced by $2/10^{13}$ and the off-diagonal error is at most $1/10^{13}$. Diagonal dominance guarantees a lower bound. The other bounds follow by integer squaring and the half-angle identity.

### Why the same decomposition works for every symmetric model

The Bloch vectors of $\mathsf B$ are fixed by the blocks. Before Alice reassigns $\varnothing$, the weight at each label can depend on $\mathcal L_v$. For every label $i$, the verifier checks that the sum of the contributions bounded as in Appendix D is at most the prescribed weight $b_i/S$.

An entry $r$ in the weight list of `shapes` gives the bound $r/24$ for one use of that frame. Multiplying by the block probability gives $qr/(6S)$. Summing over all contributions to label $i$ gives the check `uses[i] <= 6*b[i]`. The check `4*budget <= S` ensures that the block probabilities sum to at most one. Alice outputs $\varnothing$ with any unused probability. Since $\varnothing$ has zero Bloch vector, she can distribute its total probability among the labels in proportion to their missing weights. If all weights already agree, $\varnothing$ never occurs. Only the reassignment probabilities need to depend on the model.

### The two projective simulations

A nonzero pair vector $v$ specifies a projective measurement along $v$ with probability $2\lVert v\rVert$ in physical units. The $+1$ and $-1$ outcomes go to the smaller and larger labels, respectively. The function `flows()` adds the vector at the first label and subtracts it at the second. It rounds the norm upward to bound the weight used at each label. Deterministic outputs supply any remaining weight.

For $\mathsf P$, `E` gives all pairs in lexicographic order, in units of $1/S$. Their signed vector sums give `V`, and the weights used must fit within `p`. For $\mathsf P'$, `F` uses units of $1/(2S)$ and omits pairs involving the last label. The verifier reconstructs those vectors by subtraction, checks all sums against `U+V` and bounds the weights by `b+p`.

## Regenerating the certificate from the stored partition

Run the following commands from this directory. The generator needs NumPy and HiGHS. The tested configuration used Python 3.12, NumPy 2.3.5 and the HiGHS interface bundled with SciPy 1.17.0. The separate `highspy` package is also supported.

```sh
python3 generate.py --jobs 6 --output generated.json.gz
python3 verify.py generated.json.gz
```

[generate.py](generate.py) starts from [partition.json](partition.json), which supplies the bisections, the box types and the groups sharing a pseudo-POVM. It contains no cap axes, decompositions or linear program coefficients.

- For each `"cap"` leaf, [axis_search.py](axis_search.py) tries the pole, bisectors of pairs of signed corners and normals to planes through triples using integer arithmetic.
- For each group of integer leaves, the generator seeks one decomposition satisfying all corner constraints in the group. It tries four active labels, then three if needed. A floating-point linear program adds orientations using singular value decomposition and can retry with dual simplex. The generator rounds each candidate to integers, checks it exactly on the group and runs the full verifier before writing the certificate. Different solvers can produce different valid decompositions.

The repository supplies the resulting partition and grouping. It omits the exploratory search that selected them. That search used adaptive bisection, merged siblings whose parent could be certified, tested shared solutions on multiple boxes and grouped boxes by a greedy covering procedure. Allowing the axis to vary between boxes added 366 cap boxes to the 197 covered with the pole. The verifier checks the resulting partition directly, independently of how it was found.
