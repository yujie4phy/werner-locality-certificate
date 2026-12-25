# Exact Locality Bound for Two-Qubit Werner States

This repository contains the computer-assisted proof of Lemma 4 in Appendix D. The [verifier](axis/verify.py) checks all 10,455 boxes in the five-parameter description of the witness.

**[Download the video overview](https://github.com/yujie4phy/werner-locality-certificate/releases/download/v1.2.0/Werner_states_exact_locality_bound.mp4)** (MP4, 9 min 43 s, 43.8 MB). The video walks through the five steps of the proof that general and projective measurements give the same Bell-locality threshold for two-qubit Werner states. It includes English captions and chapter markers.

## Explore the certificate

Open [Werner_explorer.html](axis/Werner_explorer.html) on GitHub, click **Download raw file**, then open the saved HTML file in a recent browser. The explorer works offline and requires no Python installation.

Start with **Paper slice** and select a rectangle to see why the verifier accepts the corresponding five-dimensional box. Switch between all ten coordinate planes or look up any leaf or pseudo-POVM by number. Choose **Read all 8 sections** to follow the proof alongside the Python code. The [Appendix D guide](axis/README.md#interactive-explorer) explains the controls and gives examples.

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

Version 1.1.0 records each orthogonal transformation explicitly using an integer quaternion and an optional sign. The verifier reconstructs the Bloch vectors and accounts for rounding errors with rigorous rational bounds. Keep the certificate and verifier from the same release. The [earlier release](https://github.com/yujie4phy/werner-locality-certificate/releases/tag/v1.0.0) uses a Gram-matrix certificate.

## Match the code to Appendix D

The first direction is fixed at the north pole. The second uses `x2`, the third uses `x3, y3`, and the fourth uses `x4, y4`. The bisection tree stores the coordinates in that order, $(x_2,x_3,y_3,x_4,y_4)$.

The [Appendix D guide](axis/README.md) gives the coordinate formulas, the seven encoding frames and the exact tests. To regenerate the cap axes and pseudo-POVMs, [generate.py](axis/generate.py) starts from the supplied [partition and grouping](axis/partition.json). The exploratory search that selected the splits and groups is not included. The verifier checks the entire partition directly from the certificate.
