# Certificate for Lemma 4 with a common axis per cap box

This directory contains the code and data for Appendix D of *Exact Locality Bound for Two-Qubit Werner States*. The proof uses the north-pole coordinates in the order q, x, y, s, t. A cap box uses one unit axis for all its points and a fixed sign per direction. The axis can vary between boxes.

## Exact verification

From this directory, run the following command with Python 3.9 or later. Only the standard library is needed.

    python3 verify.py

The download includes `proof.json.gz`. The GitHub directory stores the same bytes in `proof.json.gz.b64`. If the gzip file is absent, the default command decodes the Base64 copy in memory and checks the SHA-256 digest before running the same exact tests.

The supplied certificate produces the following output.

    Verified 10455 leaves
    Excluded: 5044 (order, disk, weights) (1225, 919, 2900)
    Caps: 563
    Covered: 4848 (3 and 4 labels) (976, 3872)
    Stored covers: 2645 (3 and 4 labels) (251, 2394)

The SHA-256 of proof.json.gz is 55cda1b2ba50bd13882c91d6b78d6fb688e23b2a0504c7d86774b5a01a884976. The exact verifier takes only this file as input and runs independently of the search code. It checks membership of each stored pseudo-POVM in K once, and checks its directional inequalities separately in every assigned box. The counts of three- and four-label solutions above refer to the supplied file.

## Optional regeneration

Rebuild the 563 cap axes and the numerical solutions for the 2,645 groups, then verify the new certificate independently.

    python3 generate.py --jobs 6 --output generated.json.gz
    python3 verify.py generated.json.gz

The generator needs NumPy and HiGHS. The tested environment used Python 3.12, NumPy 2.3.5, and the HiGHS interface bundled with SciPy 1.17.0. The script also supports the separate highspy package. Exact verification requires only the Python standard library.

The only data input to the generator is partition.json. It records split axes, null leaves for exclusions, the string "cap" for cap boxes, and the grouping of remaining boxes by integer indices. It contains no axes for the cap tests, pseudo-POVMs or LP coefficients. For a cap box, axis_search.py uses integer arithmetic to try the pole, bisectors of pairs of signed corners and normals to planes through triples. It stops when a candidate passes all signed projection tests. Only the existence of a verified axis matters for the proof. The generator gathers all corner constraints of every box with a common index and solves one feasibility problem for the entire group. It tries four labels and, where needed, three labels with the fourth row zero. The numerical search uses an incremental linear program with new orientations chosen by singular value decomposition. Every rounded candidate is tested in exact arithmetic on the whole group. The complete verifier runs again before writing the output.

If primal simplex fails to find a verifiable solution for a group, the generator retries with dual simplex. Different numerical environments can find different mixtures, including different counts of three- and four-label solutions. The same partition and grouping are used in every run. An inconclusive numerical search does not affect the validity of an existing certificate that passes the exact checks.

The subdivision and grouping are provided as data. To find them, we split boxes adaptively, used three labels when a zero fourth effect sufficed, and combined sibling boxes when the parent could be certified. We then tested whether the same solution worked on several boxes, searched for additional solutions for pairs of boxes, and used a greedy covering procedure to group them. Classifying cap boxes with a common axis per box moved 366 previously explicit boxes into type (ii). The 197 boxes handled with the pole as axis are still covered that way. The generator reconstructs the pseudo-POVMs for the remaining groups. The verification is independent of how the partition and groups were found.

## Reading the certificate

The compressed JSON object has two fields, tree and covers. The tree starts on [0,3/4] times [-1,1]^4 in the coordinate order q,x,y,s,t. An internal node [k,left,right] bisects coordinate k at its rational midpoint. Both halves include the midpoint. The verifier visits both children. A null leaf requires a geometric exclusion. A two-item list [h,signs] is the cap certificate for that box. It gives a nonzero integer triple and four signs. An integer leaf indexes an entry [b,p,atoms,E,F] of covers. All indices start at zero. A solution with three labels has an implicit zero fourth effect.

Let S be the common sum of the integer lists b and p. These lists give the scalar weights of B and P in units of 1/S. The vectors U and V reconstructed by rows() give the Bloch vectors of B and P in the same units. Thus the output of rows() is the list of rows of X multiplied by 3S.

### Encoding frames in Appendix D

The seven frames in the paper correspond to codes `6, 112, 2, 3, 5, 7, 1`, respectively. Frames 1 and 2 use two signs at 150 and 165 degrees. Frames 3 through 6 use three coplanar directions at azimuths (0,120,240), (0,90,225), (0,90,210) and (0,60,210) degrees. Frame 7 uses an orthonormal triple. Codes 4 and 0 merge outcomes of frame 7. Each stored cover can mix frames, orientations and outcome assignments.

The verifier uses the same scalar upper bounds for every symmetric local model. The target weights and Bloch vectors of B are fixed. Only the reassignment probabilities for the outcome with zero Bloch vector can depend on the model.

### Cycles and the Gram inequality

Each block [k,labels,q,M] has probability 4q/S. Its reference vectors below are FOUR times the Bloch vectors of a single use of the cycle. Using units of pi/12 for angles, the code is

| k | Cycle | Four times the Bloch vectors | Squared lengths of the independent rows |
|---|---|---|---|
| 1 | Four-cycle on an orthonormal frame | u+v, u-v, -u+w, -u-w | 1, 1, 1 |
| 4 | First pair of rows of 1 merged | 2u, -u+v, -u-v | 1, 1 |
| 0 | Both pairs of rows of 1 merged | 2u, -2u | 1 |
| 2 | 8, 8, 8 | 2u, -u+v, -u-v | 3/4, 9/4 |
| 3 | 6, 9, 9 | 2u, -u+v, -u-v | 1/2, 3/2 + sqrt(2) |
| 5 | 6, 8, 10 | u, v, -u-v | 2, 3 |
| 7 | 4, 10, 10 | 2u, -u+v, -u-v | 1/4, 7/4 + sqrt(3) |
| 6 | 10, 10 | 2u, -2u | cos(pi/12)^2 |
| 112 | 11, 11 | 2u, -2u | cos(pi/24)^2 |

The independent rows u,v,w are mutually orthogonal except for type 5, where u dot v is (sqrt(3)-3)/2. These Gram entries follow from the chord length 2 sin(theta/2) and the zero sum of the chords. In the four-cycle the second and fourth signs involve distinct transverse axes. The block variable q here is an integer scale factor, independent of the stereographic parameter q.

If G is the Gram matrix of the independent reference rows, the checker proves that q^2 G - M M^T is positive semidefinite. It first rounds G down in the positive semidefinite order at scale 10^13. For type 5 it reduces both diagonal entries by 2/10^13 and bounds the error in the off-diagonal entry by 1/10^13, which suffices by diagonal dominance. The remaining bounds use integer squaring and the half-angle identity. The program tests every principal minor, then restores the dependent rows by the same linear combinations as in the table. This checks the Gram matrix inequality in the manuscript. The SVD argument in the proof realizes each contraction as a finite mixture of orthogonal matrices.

The integer weights in shapes are 24 times the scalar upper bounds per use. With block probability 4q/S, the entry r costs at most qr/(6S). Summing these charges at each label gives the test uses[i] <= 6*b[i]. The check 4*budget <= S limits the total probability. The leftover probability and the zero-vector outcomes supply exactly the missing scalar weights.

### Projective simulations

The list E stores vectors for unordered pairs of labels in lexicographic order, in units of 1/S. Each vector is added at the smaller label and subtracted at the larger one. Its norm, rounded upward to an integer, is charged to both. The resulting list of vector sums is V. The charges must fit inside p.

The midpoint uses units of 1/(2S). Its target vector sums are U+V and its scalar bounds b+p. The list F stores only edges excluding the last label. The checker determines the remaining edge at each of the first labels by subtraction, and verifies the final row too. Thus the midpoint identity holds exactly with no approximation tolerance.

### Geometric tests

The verifier uses rational interval bounds. In geometric(), lowercase q,x,y,s,t denote lower endpoints and h,X,Y,S,T denote upper endpoints. The squared disk radii lie in [v,V] and [w,W]. The program first checks the product ordering and the disk conditions. For negative x, the polynomial 4qx+(1-q^2)[x^2+(1-y)^2] decreases in q and y and is convex in x. Thus its maximum over the box occurs at the lower q and y and one of the two x endpoints. A second upper bound uses x^2+y^2 <= V. The remaining inner product tests use interval products.

For the weight inequalities, geometric() bounds the two coefficients in each expression d + R e from below. Here R = (1-x^2-y^2)/(1-s^2-t^2) is positive, with interval [low,high]. The code intersects this interval with each relaxed inequality. The coefficient (1+q^2)s+q(1+w) is increasing in q for nonnegative s and concave in q otherwise, so its lower bound is attained at one of the endpoints.

For type (ii), caps() works with the unnormalized integer axis h. At each corner, let d be the inner product of h with the signed direction. The test is d >= 0 and 25 d^2 >= 24 ||h||^2. For each of the three component values a = sign[1] h_Z, -sign[2] h_Y, sign[3] h_Y (zero-based indices), concavity requires a <= sqrt(24/25) ||h||. This is automatic when a <= 0. Otherwise the verifier checks 25 a^2 <= 24 ||h||^2. Neither test uses floating-point numbers. The signs and axis are fixed across the whole box.

For each explicit cover, support() checks the constant pole, both endpoints of q, and four corners of each of the x,y and s,t rectangles. After clearing each positive denominator the coefficients of the squared terms are z2_Z-mu2, -z3_Y-mu3 and z4_Y-mu4. The verifier requires all three to be nonpositive. Concavity then proves the inequalities over the entire product of intervals. A zero fourth effect satisfies its inequality everywhere.
