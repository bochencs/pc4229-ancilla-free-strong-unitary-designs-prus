# PC-4229: Ancilla-Free Strong Unitary Designs and Pseudorandom Unitaries from Dense Hamiltonians

Complete resolution of **PC-4229** ([OpenRSI Physics Commons](https://openrsi.foundation/openrsi-physics/#commons/p/PC-004229)):

1. **Ancilla-Free Strong Unitary $k$-Designs in Subpolynomial Time (`PROOF.md` §§1–6):** An explicit programmable distribution of weak two-qubit Ising pulses and one-qubit rotations acting **solely on the $N$ data qubits** (zero initialized, measured, or borrowed ancillas), simultaneously obeying $\max_{i<j,t} \|H_{ij}(t)\| \le N^{-1/2}$ (covering every $0 < d \le 1/2$) and $\|H(t)\| = O(N)$ at every time $t$, produces strong unitary $k$-designs with negligible ($N^{-\omega(1)}$) measurable error against arbitrary adaptive quantum algorithms with coherent four-oracle access ($U, U^\dagger, U^T, U^*$ and idle) in total evolution time
   $$(k+1)\exp\!\left(O\big((\log N)^{3/4} + (\log\log N)^4\big)\right) \le N^\delta \quad (k \le N^{\delta/2}).$$
2. **Ancilla-Free Strong Pseudorandom Unitaries (`PROOF.md` §§4–6):** Removing the $(k+1)$ factor yields a single efficient keyed family with evolution time $\exp(O((\log N)^{3/4} + (\log\log N)^4)) \le N^\delta$ achieving strong four-oracle pseudorandomness conditional on the stated quantitative subexponential post-quantum large-modulus decision LWE assumption (dimension $\lambda$, modulus $2^{\lceil\lambda^{1/8}\rceil}$, Gaussian parameter $\lambda$, polynomial samples, quantum circuit size $2^{\lambda^a}$ and advantage $\le 2^{-\lambda^a}$; not asserted from a polynomial-modulus-only assumption).
3. **Obstruction to Uniform Polylogarithmic Time for Strong Designs (`PROOF.md` §7):** A (possibly inefficient) span distinguisher on $k$ identical outputs separates every Hamiltonian ensemble of duration $T \ge 1$ obeying $\|H(t)\| = O(N)$ from Haar whenever $N^3 T^2 \log N = o(\sqrt k)$, ruling out uniform polylogarithmic time across all $k \le N^{\delta/2}$ for every $\delta > 12$ (leaving smaller orders and computational polylogarithmic PRU security open).

## Verification Artifacts

| File | Role |
|---|---|
| `PROOF.md` | Complete self-contained mathematical proof (§1–§7) |
| `PC4229.lean` | Lean 4.35.0 / Mathlib formalization of 5 core Schur/Gram/insertion/diagonal-extraction lemmas in `PhaseRecords` (`mixed_bound`, `two_sided`, `schur_bound`, `gram_error`, `extract`); compiles with `-DwarningAsError=true` and only standard axioms (`propext`, `Classical.choice`, `Quot.sound`) |
| `verify_pc4229.py` | Self-contained offline Python script (standard library only) checking gate commutators, rotation identities, pulse parity, Walsh identities, and finite signed-record reconstruction (including exhaustive enumeration of signed partial permutations in dimension 3) |
| `check_lean.sh` | Reproducible Lean 4.35.0 verification entrypoint |
| `outputs/verification_output.txt` | Captured verification outputs from Lean 4.35.0 and `verify_pc4229.py` |
| `trace/session_trace.jsonl` | Redacted 513-event sanitized chronological UTC session trajectory |
| `AI_TRAJECTORY.md` | Overview of the AI-assisted derivation and independent verification workflow |
| `SHA256SUMS.txt` | Cryptographic checksums of all package files |

> **Formalization scope note:** Although `PC-4229` carries `has_checker: true` in the index, `PC4229.lean` formalizes five finite algebraic/Schur/extraction lemmas rather than a `Challenge.lean`/`Solution.lean` comparator against the full asymptotic recording, LWE reduction, and covering-obstruction theorems. The complete proofs reside in `PROOF.md`.

## Offline Reproduction

```sh
sh check_lean.sh
python3 -I -B verify_pc4229.py
shasum -a 256 -c SHA256SUMS.txt
```

## License

Code is released under Apache-2.0 (`LICENSE`); mathematical text and data are made available under CC BY 4.0.
