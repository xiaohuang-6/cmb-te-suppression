# PC-014506: Exact Quadratic-Form Decomposition, Conditional Polarization Floor, and Synthetic-Ensemble Audit for Large-Angle CMB $T$–$E$ Suppression

Partial, machine-verified analytical and synthetic-ensemble contribution to Physics Commons problem **`PC-014506`** (*Temperature–polarization test of suppressed large-angle CMB correlations*).

## Summary of Verified Results

1. **Exact conditional decomposition (Theorem 1):** In the real orthonormal harmonic-space model of `solve.cpp.gz`, writing $A = T^\top K T$ and $B = E^\top K E$ via the exact Legendre overlap Gram matrix $K_{\ell\ell'}(y,\ell_{\max})$ on $\cos\theta \in [-1, 1/2]$, we have $E_\ell = \rho T_\ell + \sqrt{\tau^2 - \rho^2}\sqrt{T_\ell} Z_\ell$ with $Z_\ell \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0,1)$ independent of $\{T_\ell\}$ ($\tau^2 = 1 + \sigma_n^2$). Therefore,
   $$\mathbb{E}[B \mid T] = \rho^2 A + (\tau^2 - \rho^2)\sum_{\ell=2}^{\ell_{\max}} K_{\ell\ell}\,T_\ell.$$
2. **Exact unconditional moments and excess law (Theorem 2):** With $M_{\mathrm{mean}} = \sum_{\ell,\ell'} d_\ell d_{\ell'} K_{\ell\ell'}$ and $\mathbb{E}[F] = \sum_\ell d_\ell K_{\ell\ell}$ ($d_\ell = 2\ell+1$),
   $$\mathbb{E}[A] = M_{\mathrm{mean}} + 2\mathbb{E}[F], \qquad \mathbb{E}[B] = \rho^2 M_{\mathrm{mean}} + (\tau^2 + \rho^2)\mathbb{E}[F],$$
   giving the exact excess identity $\mathbb{E}[B] - \rho^2 \mathbb{E}[A] = (1 + \sigma_n^2 - \rho^2)\mathbb{E}[F]$.
3. **Differential suppression ratio (Proposition 3):** Conditioning on $A < 0.07$ leaves $p(A < 0.07) \approx 0.552$ and $R_A = \mathbb{E}[A \mid A < 0.07]/\mathbb{E}[A] \approx 0.270$ strictly invariant across $(\rho, \sigma_n)$, whereas the orthogonal variance/noise floor forces $R_B = \mathbb{E}[B \mid A < 0.07]/\mathbb{E}[B] > R_A$ for all $|\rho| < \tau$, decreasing monotonically with $\rho$ (`0.5561 -> 0.4763 -> 0.3895 -> 0.3261` at $\sigma_n = 0.0$).
4. **Full synthetic-ensemble audit (`results_0.json.gz`–`results_3.json.gz`):** Verified SHA-256 digests of all 6 compressed artifacts in `data/manifest.json` and audited all **2,048 rows (`2,097,152` simulated skies; `1,157,547` conditioned skies)** with 0 bound, Cauchy–Schwarz, or excess-law errors (`|z_ex| <= 2.049` across all 8 strata, `rms(zA), rms(zB) in [0.839, 1.105]`). Quadrature error of $M=96$ vs $M=2048$ is `< 3.8e-3` across all checked $(\ell_{\max}, y)$.

**Scope limit:** Synthetic unmasked, flat-latent-variance harmonic model with model-unit normalization. Real-sky measurements of $S_{TQ}$ and $S_{TE}$ (with Galactic masks, foregrounds, systematics, realistic $C_\ell$, and conditional $\Lambda$CDM simulations) remain open.

## Reproduction

Pure Python 3 standard library only (zero external packages required):

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

Verified byte-identical across two consecutive runs with **12/12 fail-closed tamper tests** rejected.
- `check_output.txt` SHA-256: `5661a1b00cca7609eac4152a26b5d77b1e5a6f994292d6efe672700737b08b9e`

## Repository Contents

- `proof.md` — full derivations, exact proofs, 8-stratum audit table, quadrature comparison, scope limits, and verified references
- `verify.py` / `verify.sh` — self-contained pure-stdlib verifier + 12/12 fail-closed tamper tests
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 sh verify.sh`
- `candidate.json` — machine-readable summary of verified claims and archive audit
- `log.md` — concise verification log
- `data/` — losslessly compressed (`gzip -9 -n`) source artifacts and `data/manifest.json`
- `trace/events.jsonl` — sanitized derivation/verification trace
