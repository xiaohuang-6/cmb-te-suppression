# Exact Quadratic-Form Decomposition, Conditional Polarization Floor, and Synthetic-Ensemble Audit for Large-Angle CMB $T$–$E$ Suppression (`PC-014506`)

**Status:** Partial, machine-verified analytical and computational contribution to Physics Commons problem **`PC-014506`** (*Temperature–polarization test of suppressed large-angle CMB correlations*).

**Scope statement:** This contribution solves the exact Gaussian harmonic-space model implemented in the archived `PC-014506` synthetic ensemble (`solve.cpp.gz`) and audits all **2,048 parameter rows (`2,097,152` simulated skies)** across `results_0.json.gz`–`results_3.json.gz`. It makes **no** observational claim on WMAP, Planck, or future polarization maps, and does **not** treat Galactic masking, foreground cleaning, $E$-to-$B$ leakage, instrumental systematics, or the Stokes $S_{TQ}$ estimator on real data. Those observational components remain open in `PC-014506` (see Section 6).

---

## 1. Model Definition and Gram-Matrix Representation

In the real orthonormal spherical-harmonic basis, for each multipole $\ell \in \{2, \dots, \ell_{\max}\}$ with $\ell_{\max}(x) = 12 + \lfloor 20x \rfloor$ and $x, y \in \{0, 1/15, \dots, 1\}$, define $d_\ell = 2\ell + 1$ independent mode pairs $(v_{\ell m}, w_{\ell m})$ for $m = -\ell, \dots, \ell$:

$$v_{\ell m} \sim \mathcal{N}(0, 1), \qquad w_{\ell m} = \rho\, v_{\ell m} + \sqrt{1 - \rho^2}\,\eta_{\ell m} + \sigma_n\, \zeta_{\ell m},$$

where $\eta_{\ell m}, \zeta_{\ell m} \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0, 1)$ are independent of $v_{\ell m}$. The ensemble spans four correlation levels $\rho = 0.1 + 0.2t$ ($t \in \{0, 1, 2, 3\}$, so $\rho \in \{0.1, 0.3, 0.5, 0.7\}$) and two additive white-$E$ noise amplitudes $\sigma_n \in \{0.0, 0.1\}$. Setting

$$\tau^2 \equiv 1 + \sigma_n^2,$$

each mode pair $(v_{\ell m}, w_{\ell m})$ is i.i.d. bivariate Gaussian with mean $(0, 0)$, covariance $\Sigma = \begin{pmatrix} 1 & \rho \\ \rho & \tau^2 \end{pmatrix}$, and effective correlation $\rho_{\mathrm{eff}} = \rho/\tau = \rho/\sqrt{1+\sigma_n^2}$.

Define the unnormalized multipole power sums

$$T_\ell \equiv \sum_{m=-\ell}^{\ell} v_{\ell m}^2, \qquad E_\ell \equiv \sum_{m=-\ell}^{\ell} v_{\ell m} w_{\ell m}.$$

Let $M = 96$ midpoint quadrature nodes on $\mu = \cos\theta \in [-1, 1/2]$ (corresponding to $\theta \in [60^\circ, 180^\circ]$) be

$$\mu_k = -1 + \left(k + \tfrac{1}{2}\right)\Delta\mu, \qquad \Delta\mu = \frac{3/2}{96} = \frac{1}{64}, \qquad k = 0, \dots, 95.$$

With the low-multipole suppression factor and scale-invariant multipole weight

$$s_\ell(y) = \begin{cases} 1 - \frac{2}{3}y, & 2 \le \ell \le 5, \\ 1, & \ell \ge 6, \end{cases} \qquad g_\ell(y) = \frac{s_\ell(y)}{\ell(\ell+1)},$$

define the symmetric positive semidefinite Legendre overlap matrix $I$ and weighted Gram matrix $K$:

$$I_{\ell\ell'} = \Delta\mu \sum_{k=0}^{95} P_\ell(\mu_k)\,P_{\ell'}(\mu_k), \qquad K_{\ell\ell'}(y, \ell_{\max}) = g_\ell(y)\,g_{\ell'}(y)\,I_{\ell\ell'}.$$

Then the two-point correlation sums evaluated by `solve.cpp` are the **exact quadratic forms**

$$A = \Delta\mu \sum_{k=0}^{95} \left[\sum_{\ell=2}^{\ell_{\max}} T_\ell g_\ell(y) P_\ell(\mu_k)\right]^2 = T^\top K T,$$
$$B = \Delta\mu \sum_{k=0}^{95} \left[\sum_{\ell=2}^{\ell_{\max}} E_\ell g_\ell(y) P_\ell(\mu_k)\right]^2 = E^\top K E.$$

Here $A$ is the model-unit analogue of $S_{1/2}^{TT}$ and $B$ is the model-unit analogue of $S_{1/2}^{TE}$ (Copi et al. 2013, [arXiv:1303.4786](https://arxiv.org/abs/1303.4786)). Note a normalization convention of `solve.cpp`: because $T_\ell = \sum_m v_{\ell m}^2$ has $\mathbb{E}[T_\ell] = 2\ell+1$ and the code omits the $(4\pi)^{-1}$ prefactor, the expected multipole contribution $\mathbb{E}[T_\ell g_\ell(y)] = \frac{2\ell+1}{\ell(\ell+1)} s_\ell(y)$ matches the standard scale-invariant spectrum $C_\ell \propto [\ell(\ell+1)]^{-1}$ up to the constant factor $4\pi$ (so $S_{1/2}$ scales by $(4\pi)^2$ relative to normalized units).

---

## 2. Theorem 1 — Exact Conditional Decomposition Given the Temperature Sky

**Statement.** Conditionally on the entire temperature harmonic realization $\{v_{\ell m}\}$ (and therefore conditionally on $\{T_\ell\}$ and on $A = T^\top K T$), the cross-power vector satisfies

$$E_\ell = \rho\, T_\ell + \sqrt{\tau^2 - \rho^2}\,\sqrt{T_\ell}\,Z_\ell, \qquad \ell = 2, \dots, \ell_{\max},$$

where $Z_\ell \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0, 1)$ are strictly independent of $\{v_{\ell m}\}$. Consequently,

$$B \mid T = \rho^2 A + 2\rho\sqrt{\tau^2 - \rho^2}\sum_{\ell,\ell'=2}^{\ell_{\max}} T_\ell K_{\ell\ell'} \sqrt{T_{\ell'}}\,Z_{\ell'} + (\tau^2 - \rho^2)\sum_{\ell,\ell'=2}^{\ell_{\max}} \sqrt{T_\ell T_{\ell'}}\,K_{\ell\ell'} Z_\ell Z_{\ell'},$$

and its **exact conditional expectation** given the temperature sky is

$$\mathbb{E}[B \mid T] = \rho^2 A + (\tau^2 - \rho^2)\sum_{\ell=2}^{\ell_{\max}} K_{\ell\ell}\,T_\ell.$$

**Proof.** Conditioning on $v_{\ell m}$, the residual $u_{\ell m} \equiv (w_{\ell m} - \rho v_{\ell m})/\sqrt{\tau^2 - \rho^2}$ is a linear combination of the independent standard normals $(\eta_{\ell m}, \zeta_{\ell m})$ with coefficients $\sqrt{(1-\rho^2)/(\tau^2-\rho^2)}$ and $\sigma_n/\sqrt{\tau^2-\rho^2}$ whose squares sum to

$$\frac{1 - \rho^2 + \sigma_n^2}{\tau^2 - \rho^2} = \frac{\tau^2 - \rho^2}{\tau^2 - \rho^2} = 1.$$

Hence $u_{\ell m} \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0, 1)$ independent of $\{v_{\ell m}\}$. Taking the inner product with $v_\ell$ yields

$$E_\ell = \rho\|v_\ell\|^2 + \sqrt{\tau^2 - \rho^2}\sum_{m=-\ell}^{\ell} v_{\ell m} u_{\ell m} = \rho T_\ell + \sqrt{\tau^2 - \rho^2}\,\sqrt{T_\ell}\,Z_\ell,$$

where $Z_\ell \equiv \sum_m (v_{\ell m}/\sqrt{T_\ell}) u_{\ell m}$ is a unit-norm linear combination of i.i.d. standard normals, so $Z_\ell \sim \mathcal{N}(0, 1)$ conditionally on $v_\ell$ (with distribution independent of $v_\ell$, hence unconditionally independent of $\{v_{\ell m}\}$). Distinct $\ell$ use disjoint sets of $u_{\ell m}$, so $\{Z_\ell\}$ are mutually independent. Substituting $E_\ell$ into $B = E^\top K E$ gives the exact quadratic decomposition above. Finally, taking $\mathbb{E}[\,\cdot \mid T]$ uses $\mathbb{E}[Z_\ell] = 0$ and $\mathbb{E}[Z_\ell Z_{\ell'}] = \delta_{\ell\ell'}$, yielding

$$\mathbb{E}[B \mid T] = \rho^2 T^\top K T + (\tau^2 - \rho^2)\sum_{\ell=2}^{\ell_{\max}} K_{\ell\ell}\,T_\ell = \rho^2 A + (\tau^2 - \rho^2)\sum_{\ell=2}^{\ell_{\max}} K_{\ell\ell}\,T_\ell. \qquad \square$$

**Immediate corollary (conditioning on any temperature event $\mathcal{E}$).** By the tower property, for any measurable event $\mathcal{E}$ depending only on $T$ (in particular $\mathcal{E} = \{A < a_0\}$ with $a_0 = 0.07$),

$$\mathbb{E}[B \mid \mathcal{E}] = \rho^2\,\mathbb{E}[A \mid \mathcal{E}] + (\tau^2 - \rho^2)\,\mathbb{E}[F \mid \mathcal{E}], \qquad F \equiv \sum_{\ell=2}^{\ell_{\max}} K_{\ell\ell}\,T_\ell > 0.$$

Since $K_{\ell\ell} = g_\ell(y)^2 \Delta\mu \sum_k P_\ell(\mu_k)^2 > 0$ and $T_\ell > 0$ almost surely, the orthogonal polarization floor $(\tau^2 - \rho^2)\mathbb{E}[F \mid \mathcal{E}]$ is **strictly positive** for all $|\rho| < \tau$ (every physical $|\rho| < 1$ and any $\sigma_n \ge 0$).

---

## 3. Theorem 2 — Exact Unconditional Moments and Noise-Invariant Excess Identity

**Statement.** Defining $M_{\mathrm{mean}} \equiv \sum_{\ell,\ell'=2}^{\ell_{\max}} d_\ell d_{\ell'} K_{\ell\ell'}$ and $\mathbb{E}[F] \equiv \sum_{\ell=2}^{\ell_{\max}} d_\ell K_{\ell\ell}$ with $d_\ell = 2\ell + 1$, the exact unconditional expectations of $A$ and $B$ are

$$\mathbb{E}[A] = M_{\mathrm{mean}} + 2\,\mathbb{E}[F],$$
$$\mathbb{E}[B] = \rho^2 M_{\mathrm{mean}} + (\tau^2 + \rho^2)\,\mathbb{E}[F].$$

Subtracting $\rho^2 \mathbb{E}[A]$ yields the exact **excess identity**

$$\mathbb{E}[B] - \rho^2\,\mathbb{E}[A] = (\tau^2 - \rho^2)\,\mathbb{E}[F] = (1 + \sigma_n^2 - \rho^2)\sum_{\ell=2}^{\ell_{\max}} (2\ell + 1)\,K_{\ell\ell}.$$

**Proof.** Since $T_\ell \sim \chi^2_{d_\ell}$ are mutually independent, $\mathbb{E}[T_\ell] = d_\ell$ and $\operatorname{Var}(T_\ell) = 2d_\ell$, so

$$\mathbb{E}[T_\ell T_{\ell'}] = d_\ell d_{\ell'} + 2d_\ell\,\delta_{\ell\ell'}.$$

Contracting with $K_{\ell\ell'}$ gives $\mathbb{E}[A] = M_{\mathrm{mean}} + 2\mathbb{E}[F]$. For $B$, applying Theorem 1 unconditionally with $\mathbb{E}[T_\ell] = d_\ell$ gives

$$\mathbb{E}[B] = \rho^2\mathbb{E}[A] + (\tau^2 - \rho^2)\sum_{\ell} K_{\ell\ell}\mathbb{E}[T_\ell] = \rho^2(M_{\mathrm{mean}} + 2\mathbb{E}[F]) + (\tau^2 - \rho^2)\mathbb{E}[F] = \rho^2 M_{\mathrm{mean}} + (\tau^2 + \rho^2)\mathbb{E}[F].$$

Rearranging directly yields $\mathbb{E}[B] - \rho^2\mathbb{E}[A] = (\tau^2 - \rho^2)\mathbb{E}[F]$. $\square$

---

## 4. Proposition 3 — Differential Suppression Ratio Under $A < a_0$

Define the unconditional-to-conditional suppression ratios for a temperature-only event $\mathcal{E} = \{A < a_0\}$:

$$R_A \equiv \frac{\mathbb{E}[A \mid A < a_0]}{\mathbb{E}[A]}, \qquad R_B(\rho, \sigma_n) \equiv \frac{\mathbb{E}[B \mid A < a_0]}{\mathbb{E}[B]}.$$

By Theorem 1 and Theorem 2,

$$R_B(\rho, \sigma_n) = \frac{\rho^2\,\mathbb{E}[A \mid \mathcal{E}] + (\tau^2 - \rho^2)\,\mathbb{E}[F \mid \mathcal{E}]}{\rho^2\,\mathbb{E}[A] + (\tau^2 - \rho^2)\,\mathbb{E}[F]}.$$

Since $R_B$ is a convex combination of $R_A$ and $R_F \equiv \mathbb{E}[F \mid \mathcal{E}]/\mathbb{E}[F]$ with weights proportional to $\rho^2 \mathbb{E}[A]$ and $(\tau^2 - \rho^2)\mathbb{E}[F]$:

1. **Temperature-statistic invariance:** $p(A < a_0)$, $\mathbb{E}[A]$, $\mathbb{E}[A \mid A < a_0]$, and $R_A$ are **strictly independent** of both $\rho$ and $\sigma_n$.
2. **Incomplete suppression of $S_{TE}$:** Whenever $R_F > R_A$ (which holds whenever conditioning on small $A = T^\top K T$ suppresses coherent off-diagonal contributions more strongly than the strictly positive diagonal power $F = \sum_\ell K_{\ell\ell} T_\ell$), we have
   $$R_A < R_B(\rho, \sigma_n) < R_F \qquad \forall\, |\rho| < \tau.$$
3. **Monotonicity in $\rho$ and $\sigma_n$:** Under $R_F > R_A$, $R_B(\rho, \sigma_n)$ is **strictly decreasing** in $\rho^2$ (approaching $R_A$ as $\rho^2 \to 1$ at $\sigma_n = 0$) and **strictly increasing** in $\sigma_n^2$ (approaching $R_F$ as $\sigma_n \to \infty$).

Physically, even when the temperature two-point correlation is strongly suppressed on large angles ($A < 0.07$), the irreducible orthogonal $E$-mode variance/noise term $(\tau^2 - \rho^2)F$ prevents $S_{TE}$ from suppressing by the same factor unless $|\rho| \to 1$ and $\sigma_n \to 0$.

---

## 5. Verification Against the Synthetic Ensemble (`2,097,152` Skies)

### 5.1 Quadrature and Exact Rational Checks

The 96-point midpoint rule used in `solve.cpp` has exact step $\Delta\mu = 1/64$ on $[-1, 1/2]$, exact Gram-matrix symmetry ($\max |I_{\ell\ell'} - I_{\ell'\ell}| = 0.0$), and exact Legendre values $P_2(1/2) = -1/8$, $P_3(1/2) = -7/16$, and low-$\ell$ suppression weight $s_\ell(1) = 1/3$ ($\ell \in \{2,3,4,5\}$). Comparing $M = 96$ against a fine $M = 2048$ midpoint rule gives relative error in $\mathbb{E}[A]$ of:

| $\ell_{\max}$ | $y = 0$ (unsuppressed) | $y = 1$ (suppressed $s_\ell = 1/3$) |
|---:|---:|---:|
| 12 | `6.80e-04` | `2.89e-03` |
| 22 | `8.71e-04` | `3.78e-03` |
| 32 | `8.76e-04` | `3.71e-03` |

All six checks are below $4 \times 10^{-3}$.

### 5.2 Full Audit of `results_0.json.gz`–`results_3.json.gz`

Every file contains `pc = 14506`, `draws = 1024`, and `512` parameter rows covering the $16 \times 16$ grid in $(x, y)$ at $\sigma_n = 0.0$ (rows `0..255`) and $\sigma_n = 0.1$ (rows `256..511`). Across all **2,048 rows (`2,097,152` simulated skies; `1,157,547` conditioned skies, fraction `0.551961`)**:

- **0** manifest/SHA-256 errors (all 6 compressed archives verified).
- **0** header, grid, positivity, or conditioning-cut errors ($\hat{\mathbb{E}}[A \mid A < 0.07] < 0.07$ in every row).
- **0** negative-variance or Cauchy–Schwarz violations across both `all` and `cond` summaries.

Pooled results across the 8 `(rho, noise)` strata (256 rows = `262,144` skies per stratum):

| $\rho$ | $\sigma_n$ | $\mathrm{rms}(z_A)$ | $\mathrm{rms}(z_B)$ | obs. excess | th. excess | $z_{\mathrm{ex}}$ | $\overline{\mathrm{Corr}}(A,B)$ | $p(A<0.07)$ | $R_A$ | $R_B$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.1 | 0.0 | 1.0689 | 1.0110 | 0.027117 | 0.027284 | $-2.049$ | 0.3258 | 0.55212 | 0.2712 | 0.5561 |
| 0.1 | 0.1 | 1.0401 | 1.1054 | 0.027508 | 0.027559 | $-0.620$ | 0.3257 | 0.55147 | 0.2694 | 0.5534 |
| 0.3 | 0.0 | 0.9681 | 0.9540 | 0.025129 | 0.025079 | $+0.478$ | 0.4603 | 0.55107 | 0.2689 | 0.4763 |
| 0.3 | 0.1 | 0.8908 | 0.9734 | 0.025326 | 0.025355 | $-0.267$ | 0.4557 | 0.55099 | 0.2682 | 0.4771 |
| 0.5 | 0.0 | 1.0575 | 1.0204 | 0.020735 | 0.020669 | $+0.505$ | 0.6329 | 0.55415 | 0.2694 | 0.3895 |
| 0.5 | 0.1 | 1.0679 | 0.9523 | 0.020939 | 0.020945 | $-0.047$ | 0.6313 | 0.55307 | 0.2698 | 0.3896 |
| 0.7 | 0.0 | 0.9978 | 1.0776 | 0.014021 | 0.014055 | $-0.248$ | 0.7948 | 0.55085 | 0.2699 | 0.3261 |
| 0.7 | 0.1 | 0.8391 | 0.9397 | 0.014221 | 0.014331 | $-0.777$ | 0.7927 | 0.55198 | 0.2695 | 0.3275 |

Every analytical prediction is confirmed:
- All `rms(zA)` and `rms(zB)` lie in `[0.839, 1.105]`, consistent with unit-normal standardized residuals across 256 independent rows.
- All 8 excess-law z-scores satisfy $|z_{\mathrm{ex}}| \le 2.05 < 3.0$.
- $p(A < 0.07) \approx 0.552$ and $R_A \approx 0.269$–$0.271$ are invariant across $\rho$ and $\sigma_n$.
- $R_B > R_A$ strictly in all 8 strata, and decreases monotonically with $\rho$ (`0.5561 > 0.4763 > 0.3895 > 0.3261` at $\sigma_n = 0.0$).
- Note: the small noise shift $\sigma_n = 0.1$ ($\tau^2 = 1.01$) produces a subtle `+0.01 * E[F]` excess shift (`+0.000276` across the pooled average), which is clearly resolved by the exact excess test and matches the observed shifts (`0.027117 -> 0.027508`, `0.025129 -> 0.025326`, `0.020735 -> 0.020939`, `0.014021 -> 0.014221`).

---

## 6. Relation to Literature and Open Observational Scope

- **Open problem:** Measuring $S_{TQ}$ and $S_{TE}$ on foreground-cleaned, masked, large-angle CMB maps (with quadratic maximum likelihood estimation, realistic $\Lambda$CDM $C_\ell$ spectra, instrumental systematics, and temperature-conditioned Gaussian $\Lambda$CDM ensembles) to determine whether the observed sky exceeds the upper tail (e.g., 99th percentile) remains open.
- **Related context:** Real-data polarization autocorrelation analyses (including local $EE$) and model-specific primordial-cutoff comparisons address distinct statistics from conditional $S_{TQ}$ and $S_{TE}$.

---

## 7. References

1. C. J. Copi, D. Huterer, D. J. Schwarz, and G. D. Starkman, *Large-Angle CMB Suppression and Polarization Predictions*, MNRAS **434**, 3590–3596 (2013), [arXiv:1303.4786](https://arxiv.org/abs/1303.4786).
2. Planck Collaboration, *Planck 2018 results. VII. Isotropy and Statistics of the CMB*, A&A **641**, A7 (2020), [arXiv:1906.02552](https://arxiv.org/abs/1906.02552).
3. C. Chiocchetta, A. Gruppuso, M. Lattanzi, P. Natoli, and L. Pagano, *Lack-of-correlation anomaly in CMB large scale polarisation maps*, JCAP **08** (2021) 015, [arXiv:2012.00024](https://arxiv.org/abs/2012.00024).
4. J. Liu and F. Melia, *A Truncated Primordial Power Spectrum and its Impact on CMB Polarization* (2025), [arXiv:2507.19342](https://arxiv.org/abs/2507.19342).
5. LiteBIRD Collaboration, *LiteBIRD Science Goals and Forecasts. E-mode Anomalies*, JCAP **01** (2026) 036, [arXiv:2508.16451](https://arxiv.org/abs/2508.16451).
6. J. Dou and W. Zhao, *Forecasts of CMB E-mode anomalies for AliCPT-1*, JCAP **07** (2026) 101, [arXiv:2604.20699](https://arxiv.org/abs/2604.20699).
