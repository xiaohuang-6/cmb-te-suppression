# Verification Log — PC-014506

- Compressed 6 source artifacts (`problem.json`, `solve.cpp`, `results_0.json`–`results_3.json`) into `data/` with deterministic `gzip -9 -n` (`mtime=0`) and recorded raw/compressed SHA-256 digests in `data/manifest.json`.
- Omitted internal batch-scheduler scripts, compiled binaries, and unreferenced logs from the repository.
- Derived Theorem 1 (exact Legendre Gram-matrix quadratic form $A = T^\top K T$, $B = E^\top K E$, and exact conditional expectation $\mathbb{E}[B \mid T] = \rho^2 A + (\tau^2 - \rho^2)\sum_\ell K_{\ell\ell} T_\ell$), Theorem 2 (exact unconditional moments and excess identity $\mathbb{E}[B] - \rho^2\mathbb{E}[A] = (1 + \sigma_n^2 - \rho^2)\mathbb{E}[F]$), and Proposition 3 (strict differential suppression inequality $R_A < R_B < R_F$ and invariance of $A$-statistics across $\rho, \sigma_n$).
- Verified quadrature accuracy of the 96-point midpoint rule against $M = 2048$ (max relative error `3.78e-3` across $\ell_{\max} \in \{12, 22, 32\}$, $y \in \{0, 1\}$).
- Built pure-stdlib verifier `verify.py` (Python 3.6+ compatible) auditing all 2,048 rows (`2,097,152` simulated skies; `1,157,547` conditioned skies) with 0 errors and 12/12 fail-closed tamper tests rejected.
- Confirmed byte-identical stdout across two consecutive runs of `PYTHONDONTWRITEBYTECODE=1 sh verify.sh` (`check_output.txt` SHA-256 `5661a1b00cca7609eac4152a26b5d77b1e5a6f994292d6efe672700737b08b9e`).
- Verified all 6 literature references against live arXiv records.
