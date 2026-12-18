# Bell locality of two-qubit Werner states

## Current proof of Lemma 4

The [axis directory](axis/) contains the certificate, verifier and optional generator for Appendix D of *Exact Locality Bound for Two-Qubit Werner States*. Run the following command from the repository root with Python 3.9 or later.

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

## Earlier 6,058-box proof

The files at the repository root reproduce the earlier partition and midpoint correction. The instructions below apply only to that version.

### Reproduce the check

Use Python 3.9 or later. The following commands require only the standard library. The first command restores the original gzip file from Base64 and checks its SHA-256 digest. The next two commands independently verify the certificate.

```sh
python3 restore_certificate.py
python3 crosscheck.py
python3 verify.py
```

- [crosscheck.py](crosscheck.py) uses the fixed midpoint correction and tests arc endpoints and box corners.
- [verify.py](verify.py) uses [verify_lp.py](verify_lp.py) to adapt the correction to each box and checks the quadratic minima directly.
- [tetrahedra.json.gz.b64](tetrahedra.json.gz.b64) encodes the common partition and integer witnesses.

### Expected results

| Terminal boxes | Count |
| --- | ---: |
| Excluded by geometry | 2,497 |
| Covered by the two-cap lemma | 87 |
| Certified lists with four active entries | 3,148 |
| Certified lists with zero fourth entry | 326 |
| **Total** | **6,058** |

The 3,474 boxes with explicit lists satisfy all four contact inequalities. On active entries, the fixed correction certifies a margin of at least 2.076 × 10⁻⁶ and the adaptive correction certifies at least 10⁻⁶. An inactive entry attains equality. The 87 cap boxes rely on the analytical result in Appendix C.

### Optional decoder checks

With NumPy installed, run `python3 check_decoders.py` to test 120 cycle and sign combinations and 1,001 sample two-cap POVMs. These numerical tests exercise the decoder formulas separately from the exact coverage proof.

### Certificate integrity

The SHA-256 digest of the compressed certificate is

```text
a6d892fdff2aab82de73c4fc0d515351d76741c542c3ca34ea3ac37d471e41f9
```
