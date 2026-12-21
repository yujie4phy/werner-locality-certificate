# Exact Locality Bound for Two-Qubit Werner States

This repository contains the computer-assisted proof of Lemma 4 in Appendix D. The [verifier](axis/verify.py) checks all 10,455 boxes in the five-parameter description of the four directions.

## Verify the certificate

From the repository root, run

```sh
python3 axis/verify.py
```

Verification uses only the Python 3.9+ standard library. The command decodes the [distributed certificate](axis/proof.json.gz.b64), checks its SHA-256 digest and verifies the proof in exact arithmetic. It requires no numerical solver or choice of local model.

| Box type in Appendix D | What the verifier checks | Boxes |
| --- | --- | ---: |
| (i) | The box contains no admissible tetrahedron. | 5,044 |
| (ii) | A single axis satisfies Lemma 3 throughout the box. | 563 |
| (iii) | A single pseudo-POVM $\mathsf K$ covers the entire box. | 4,848 |
| | **Total** | **10,455** |

The 4,848 boxes of type (iii) share 2,645 pseudo-POVMs. The verifier checks each decomposition once for all symmetric models, then checks the coverage inequalities separately on every box assigned to it.

## Match the code to Appendix D

The first direction is fixed at the north pole. The second uses `x2`, the third uses `x3, y3`, and the fourth uses `x4, y4`. The bisection tree stores the coordinates in that order, $(x_2,x_3,y_3,x_4,y_4)$.

The [Appendix D guide](axis/README.md) gives the coordinate formulas, the seven encoding frames and the exact tests. To regenerate the cap axes and pseudo-POVMs, [generate.py](axis/generate.py) starts from the supplied [partition and grouping](axis/partition.json). The exploratory search that selected the splits and groups is not included. The verifier checks the entire partition directly from the certificate.
