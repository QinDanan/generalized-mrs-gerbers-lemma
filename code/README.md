# Reproducing the research result

**Paper** [December 1, 2026 preprint](../paper/paper.pdf), Corollary 1 and Section 5.

**Tested environment** Python 3.12.14, NumPy 2.3.5, SymPy 1.14.0, and mpmath 1.3.0.

**Input** The rational parameters and the random seed are encoded in the verifier. The script requires no external data.

From the repository root:

```sh
python3 -m pip install -r code/requirements.txt
python3 code/verify_generalized_mgl_disproof.py
```

**Expected output** `ALL CHECKS PASSED`. The script writes `generalized_mgl_disproof_certificate.json` to the current working directory. Compare it with the [archived certificate](../artifacts/generalized_mgl_disproof_certificate.json). The floating-point diagnostic may vary across environments.

**Check coverage** The script verifies seven symbolic checks, certifies the explicit three-point violation on the cyclic group of order 3 with directed interval arithmetic, and runs supplementary checks at 19 parameter values and five representative group orders. It also reports a seeded floating-point check on 2,000 triples. See the manuscript for the analytic proofs.
