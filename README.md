# Bell locality of two-qubit Werner states

The [axis directory](axis/) contains the certificate, verifier and optional generator for the proof of Lemma 4 in Appendix D of *Exact Locality Bound for Two-Qubit Werner States*. Run the following command from the repository root with Python 3.9 or later.

```sh
python3 axis/verify.py
```

The verifier uses only the standard library. It decodes the certificate, checks its SHA-256 digest and verifies every box using exact arithmetic. No solver, network connection or choice of local model is required.

| Terminal boxes | Count |
| --- | ---: |
| Excluded by geometry | 5,044 |
| Covered by Lemma 3 with one common axis per box | 563 |
| Covered by 2,645 distinct pseudo-POVMs | 4,848 |
| **Total** | **10,455** |

See the [verification and regeneration guide](axis/README.md) for the numerical search, exact tests and the correspondence with the seven frames in the paper.
