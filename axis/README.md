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
Covered: 4848 (3 and 4 labels) (975, 3873)
Stored covers: 2645 (3 and 4 labels) (250, 2395)
```

By default the verifier reads `proof.json.gz` if present. Otherwise it decodes [proof.json.gz.b64](proof.json.gz.b64) in memory and checks the compressed bytes against SHA-256 `6ff63b2432c434dc73c4f56a78f250c258c4c4242d212b1d3c571da0e14c373a`. The certificate contains both the bisection tree (`tree`) and the decompositions (`covers`). Verification requires neither the generator nor `partition.json`.

See the [interactive explorer](#interactive-explorer) to inspect individual boxes and follow the corresponding verification code.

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

Each entry `[b, p, blocks, E, F]` in `covers` encodes $\mathsf K=(2\mathsf B+\mathsf P)/3$. The integer lists `b` and `p` have the same sum $S$. Dividing them by $S$ gives the weights of $\mathsf B$ and $\mathsf P$. The array `U` approximates the Bloch vectors of $\mathsf B$ in units of $1/(4DS)$, where $D=10^{40}$ is the integer scale in the code. The array `V` gives the exact Bloch vectors of $\mathsf P$ in units of $1/S$. The function `rows()` checks the following three constructions and returns $S$ and the rows of $\mathsf K$ scaled by $12DS$, with exact weights and bounded errors in the Bloch vectors.

| Data | Construction | Check |
| --- | --- | --- |
| `blocks` | $\mathsf B$ | Mixture of rotated copies of the seven encoding frames, valid for every symmetric $\mathcal L_v$ |
| `E` | $\mathsf P$ | Mixture of projective measurements and deterministic outputs |
| `F` | $\mathsf P'=(\mathsf B+\mathsf P)/2$ | Projective simulation of the exact midpoint |

### The seven frames and their rotations

Each block `[f, labels, q, quaternion]` describes one rotated copy of a frame:

- `f` is the number of the frame in Table III.
- `labels` gives the outcome of $\mathsf B$ assigned to each outcome of the frame. Two outcomes of a frame may have the same label.
- `q` gives the probability $p_j=q/S$ of this copy.
- `quaternion` gives the rotation. An integer quaternion $(a,b,c,d)$ defines a rotation matrix whose entries are integers divided by $a^2+b^2+c^2+d^2$, so all entries are rational. A fifth entry $-1$ multiplies the matrix by $-1$, which gives the improper orthogonal transformations.

The dictionary `frames` is Table III. For frames 1–6 it is computed from the directions $\phi_k$. The reference Bloch vectors are $(\hat d_k-\hat d_{k+1})/4$, and the weight bounds are stored times 24. Frame 7 is the orthonormal frame with the decoding map of the main text.

The certificate specifies exact orthogonal transformations and the exact directions in the table. The verifier approximates each sine and cosine to within $2/D$ by bounding $\sqrt{2},\sqrt{3},\sqrt{6}$ with integer square roots. These approximations need not be one-sided. The verifier instead strengthens the affected inequalities as follows.

- In units of $1/D$, the Euclidean error of a planar chord is less than $4\sqrt{2}$. Rotation preserves this error and rounding down three components adds less than $\sqrt{3}$. Since a planar frame has at most three outcomes besides $\varnothing$, even merging all of them gives an error below $3(4\sqrt{2}+\sqrt{3})<25$ before multiplying by $q$. Frame 7 contributes at most $4\sqrt{3}$ from rounding alone. Summing with $\sum_j q_j\le S$ bounds the error in each row of `U` by $25S$.
- At scale $8DS$, each reconstructed midpoint pair vector has error below $25S$. At most three such pairs touch one label. By the triangle inequality the sum of norms can increase by less than $75S$ relative to the computed vectors. The code rounds each computed norm upward.
- At scale $12DS$, each Bloch vector of $\mathsf K$ has error below $50S$. The numerator of a unit direction has norm equal to its positive denominator, at most 3 on the initial box. Thus each contact test after clearing denominators has error below $150S$, and each concavity coefficient has error below $50S$.

The verifier reserves $1000S$ in each of these scaled midpoint, contact and concavity tests. The exact vectors of each frame sum to zero even when the rounded vectors do not. Weight tests for $\mathsf B$ and $\mathsf P$ allow equality.

### Why the same decomposition works for every symmetric model

The Bloch vectors of $\mathsf B$ are fixed by the blocks. Before Alice reassigns $\varnothing$, the weight at each label can depend on $\mathcal L_v$. For every label $i$, the verifier checks that the sum of the contributions bounded as in Appendix D is at most the prescribed weight $b_i/S$.

An entry $r$ in the weight list of `frames` gives the bound $r/24$ for one outcome of that frame. Multiplying by the block probability gives $qr/(24S)$. Summing over all contributions to label $i$ gives the check `uses[i] <= 24*b[i]`. The check `budget <= S` ensures that the block probabilities sum to at most one. Alice outputs $\varnothing$ with any unused probability. Since $\varnothing$ has zero Bloch vector, she can distribute its total probability among the labels in proportion to their missing weights. If all weights already agree, $\varnothing$ never occurs. Only the reassignment probabilities need to depend on the model.

### The two projective simulations

A nonzero pair vector $v$ specifies a projective measurement along $v$ with probability $2\lVert v\rVert$ in physical units. The $+1$ and $-1$ outcomes go to the smaller and larger labels, respectively. The verifier rounds the norm upward to bound the weight used at each label. Deterministic outputs supply any remaining weight.

For $\mathsf P$, `E` gives all pairs in lexicographic order, in units of $1/S$. Their signed vector sums give `V`, and the weights used must fit within `p`. For $\mathsf P'$, `F` uses units of $1/(2S)$ and omits pairs involving the last label. The exact missing pair vector for each earlier label is the target Bloch vector of $\mathsf P'$ minus the contributions of that label's stored pairs. The last label balances automatically since the exact target vectors sum to zero. The verifier checks the resulting norm sums against `b+p` using the error allowance above.

## Regenerating the certificate from the stored partition

Run the following commands from this directory. The generator needs NumPy and HiGHS. The tested configuration used Python 3.13, NumPy 2.5.3 and `highspy` 1.16.1. The HiGHS interface bundled with SciPy is also supported.

```sh
python3 generate.py --jobs 6 --output generated.json.gz
python3 verify.py generated.json.gz
```

[generate.py](generate.py) starts from [partition.json](partition.json), which supplies the bisections, the box types and the groups sharing a pseudo-POVM. It contains no cap axes, decompositions or linear program coefficients.

- For each `"cap"` leaf, [axis_search.py](axis_search.py) tries the pole, bisectors of pairs of signed corners and normals to planes through triples using integer arithmetic.
- For each group of integer leaves, the generator seeks one decomposition satisfying all corner constraints in the group. It tries four active labels, then three if needed. A floating-point linear program adds orientations using singular value decomposition and can retry with dual simplex. Before rounding, the generator mixes in a small probability of uniform output. It rounds the weights and pair vectors to a common integer scale and represents each orthogonal transformation by an integer quaternion and an optional sign. It tries 3 through 15 digits in order and keeps the first candidate that passes the exact checks for the group. It runs the full verifier before writing the certificate. Different solvers can produce different valid decompositions. The three- and four-label counts and the checksum above refer to the distributed file.

The repository supplies the resulting partition and grouping. It omits the exploratory search that selected them. That search used adaptive bisection, merged siblings whose parent could be certified, tested shared solutions on multiple boxes and grouped boxes by a greedy covering procedure. Allowing the axis to vary between boxes added 366 cap boxes to the 197 covered with the pole. The verifier checks the resulting partition directly, independently of how it was found.

## Interactive explorer

[Werner_explorer.html](Werner_explorer.html) contains all 10,455 boxes, the 2,645 stored decompositions and a guide to the [source code used for this snapshot](https://github.com/yujie4phy/werner-locality-certificate/tree/9a16fe498ec9b1dda78c766401f3f2c73290746a/axis). On GitHub, choose **Download raw file** and open the saved file in a recent browser with JavaScript enabled. The data and code excerpts are available offline.

**Paper slice** restores the $(x_3,y_3)$ cross-section at $x_2=0.025$, $x_4=-0.1$ and $y_4=-0.82$. Select a rectangle to inspect the geometric exclusion (gray), the common axis and signed projections (orange), or the pseudo-POVM, concavity coefficients and corner margins (blue). **Focus** enlarges the area around the selected rectangle.

**Plane** selects any two of the five coordinates. Adjust the other three with the sliders or enter decimals or fractions. **Previous** and **Next** step through distinct sets of intersecting boxes. The $(x_3,y_3)$ plane has 5,768 such layouts. The hatched region can vary within a layout. When a fixed coordinate lies on a split, the display follows the upper child so that the two cross-sections do not overlap. The verifier includes the boundary in both children.

**Leaf** numbers start at zero in the order in which `verify.py` visits the leaves, left child first. **Cover** numbers are indices in `covers`. For example, leaves 2014 and 2015 are neighboring blue and orange rectangles in the paper slice. Cover 1567 is shared by 42 boxes.

The displayed decimals are rounded and the hatching is a numerical contour that can miss very thin regions. Run [verify.py](verify.py) for the exact proof. To reproduce the examples from the repository root, use [trace_certificate.py](../trace_certificate.py) for the numerical details or [plot_cross_section.py](plot_cross_section.py) for the static figure.

```sh
python3 trace_certificate.py --leaf 2014 2015
python3 trace_certificate.py --cover 1567
```

The plotting script requires NumPy, Matplotlib and contourpy. Run `python3 axis/plot_cross_section.py --paper` from the repository root to write the PDF and PNG in `axis/`.
