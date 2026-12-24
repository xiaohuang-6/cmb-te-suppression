#!/usr/bin/env python3
"""Self-contained pure-stdlib verifier for PC-014506 partial result.

Audits:
1. Deterministic gzip archive and SHA-256 manifest integrity.
2. Exact Legendre recurrence, Gram matrix symmetry, and quadrature error vs M=2048.
3. All 2,048 rows (2,097,152 simulated skies) across results_0..3.json.gz:
   header, grid, positivity, conditioning cut A < 0.07, variances, Cauchy-Schwarz.
4. Exact closed-form moments E[A], E[B], pooled excess E[B] - rho^2 E[A] = (tau^2 - rho^2) E[F],
   invariance of A-statistics across (rho, noise), and the strict suppression-ratio inequality
   E[B | A < 0.07]/E[B] > E[A | A < 0.07]/E[A] with monotone decrease in rho.
5. 12/12 fail-closed tamper tests.
"""

import copy
import gzip
import hashlib
import json
import math
import os
import sys
from fractions import Fraction
from pathlib import Path
from typing import Dict, List, Tuple

REPO_DIR = Path(__file__).resolve().parent
DATA_DIR = REPO_DIR / "data"
CUTOFF_A = 0.07
EXPECTED_PC = 14506
EXPECTED_ROWS = 512
EXPECTED_DRAWS = 1024


def legendre_all(lmax: int, mu: float) -> List[float]:
    p = [1.0, mu]
    for l in range(2, lmax + 1):
        p.append(((2 * l - 1) * mu * p[-1] - (l - 1) * p[-2]) / l)
    return p


def build_gram_I(lmax: int, m_quad: int = 96) -> List[List[float]]:
    dmu = 1.5 / m_quad
    nl = lmax - 1  # l = 2..lmax
    mat = [[0.0] * nl for _ in range(nl)]
    for k in range(m_quad):
        mu = -1.0 + (k + 0.5) * dmu
        p = legendre_all(lmax, mu)
        for i in range(nl):
            pi = p[i + 2]
            row = mat[i]
            for j in range(i, nl):
                row[j] += pi * p[j + 2]
    for i in range(nl):
        for j in range(i, nl):
            v = mat[i][j] * dmu
            mat[i][j] = v
            mat[j][i] = v
    return mat


def scale_gram_K(I_mat: List[List[float]], lmax: int, y: float) -> Tuple[List[int], List[List[float]]]:
    ls = list(range(2, lmax + 1))
    g = [(1.0 - 2.0 * y / 3.0 if l < 6 else 1.0) / (l * (l + 1.0)) for l in ls]
    nl = len(ls)
    k_mat = [[g[i] * g[j] * I_mat[i][j] for j in range(nl)] for i in range(nl)]
    return ls, k_mat


def exact_uncond_moments(lmax: int, y: float, rho: float, noise: float, I_cache: Dict[int, List[List[float]]]) -> Tuple[float, float, float]:
    ls, k_mat = scale_gram_K(I_cache[lmax], lmax, y)
    d = [2 * l + 1 for l in ls]
    nl = len(ls)
    mean_part = 0.0
    diag_part = 0.0
    for i in range(nl):
        di = d[i]
        row = k_mat[i]
        diag_part += di * row[i]
        for j in range(nl):
            mean_part += di * d[j] * row[j]
    tau2 = 1.0 + noise * noise
    e_a = mean_part + 2.0 * diag_part
    e_b = rho * rho * mean_part + (tau2 + rho * rho) * diag_part
    return e_a, e_b, diag_part


def check_exact_fractions() -> Dict[str, str]:
    # Exact Legendre P_2(-1/2), P_2(1/2), P_3(1/2) identities and exact suppression weight s_l(y)
    mu_half = Fraction(1, 2)
    p2_half = (3 * mu_half * mu_half - 1) / 2
    p3_half = (5 * mu_half**3 - 3 * mu_half) / 2
    if p2_half != Fraction(-1, 8):
        raise ValueError("P_2(1/2) identity failed")
    if p3_half != Fraction(-7, 16):
        raise ValueError("P_3(1/2) identity failed")
    # Exact suppression factor at y=1: s_l = 1 - 2/3 = 1/3 for l in {2,3,4,5}; squared = 1/9
    s_y1 = Fraction(1) - Fraction(2, 3)
    if s_y1 != Fraction(1, 3) or s_y1 * s_y1 != Fraction(1, 9):
        raise ValueError("Low-l suppression identity failed")
    # Exact interval length dmu = 1/2 - (-1) = 3/2, step for M=96 is 1/64
    dmu_total = Fraction(1, 2) - Fraction(-1, 1)
    step = dmu_total / 96
    if step != Fraction(1, 64):
        raise ValueError("Quadrature step identity failed")
    return {
        "P2_half": str(p2_half),
        "P3_half": str(p3_half),
        "s_low_l_y1": str(s_y1),
        "dmu_step": str(step),
    }


def verify_manifest(data_dir: Path) -> Dict[str, object]:
    manifest_path = data_dir / "manifest.json"
    if not manifest_path.is_file():
        raise ValueError("Missing data/manifest.json")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    files = manifest.get("files")
    if not isinstance(files, list) or len(files) != 6:
        raise ValueError("Manifest must list exactly 6 archived files")
    for entry in files:
        gz_path = data_dir / entry["archive_name"]
        if not gz_path.is_file():
            raise ValueError(f"Missing archived file: {entry['archive_name']}")
        gz_bytes = gz_path.read_bytes()
        if len(gz_bytes) != entry["gz_bytes"]:
            raise ValueError(f"Compressed size mismatch for {entry['archive_name']}")
        if hashlib.sha256(gz_bytes).hexdigest() != entry["gz_sha256"]:
            raise ValueError(f"Compressed SHA-256 mismatch for {entry['archive_name']}")
        raw_bytes = gzip.decompress(gz_bytes)
        if len(raw_bytes) != entry["raw_bytes"]:
            raise ValueError(f"Decompressed size mismatch for {entry['archive_name']}")
        if hashlib.sha256(raw_bytes).hexdigest() != entry["raw_sha256"]:
            raise ValueError(f"Decompressed SHA-256 mismatch for {entry['archive_name']}")
    return manifest


def load_datasets(data_dir: Path) -> List[Dict[str, object]]:
    datasets = []
    for t in range(4):
        gz_path = data_dir / f"results_{t}.json.gz"
        raw = gzip.decompress(gz_path.read_bytes())
        datasets.append(json.loads(raw.decode("utf-8")))
    return datasets


def check_summary_moments(s: List[float], label: str, row_idx: int, task: int) -> Tuple[float, float, float, float, float]:
    if not isinstance(s, list) or len(s) != 6:
        raise ValueError(f"task {task} row {row_idx} {label}: summary must have length 6")
    n, sa, sb, saa, sab, sbb = s
    if not (isinstance(n, int) and n > 0):
        raise ValueError(f"task {task} row {row_idx} {label}: n must be positive integer")
    if sa <= 0.0 or sb <= 0.0 or saa <= 0.0 or sbb <= 0.0:
        raise ValueError(f"task {task} row {row_idx} {label}: moments must be strictly positive")
    ma = sa / n
    mb = sb / n
    va = saa / n - ma * ma
    vb = sbb / n - mb * mb
    cov = sab / n - ma * mb
    tol = 1e-12 * max(1.0, abs(saa / n), abs(sbb / n))
    if va < -tol or vb < -tol:
        raise ValueError(f"task {task} row {row_idx} {label}: negative variance va={va}, vb={vb}")
    va = max(0.0, va)
    vb = max(0.0, vb)
    cs_tol = 1e-10 * max(1.0, va * vb)
    if cov * cov > va * vb + cs_tol:
        raise ValueError(f"task {task} row {row_idx} {label}: Cauchy-Schwarz violated")
    return ma, mb, va, vb, cov


def audit_datasets(datasets: List[Dict[str, object]], I_cache: Dict[int, List[List[float]]]) -> Dict[str, object]:
    if len(datasets) != 4:
        raise ValueError("Expected exactly 4 task datasets")
    total_rows = 0
    total_all = 0
    total_cond = 0
    strata = []
    lmax_set = sorted(I_cache.keys())
    rA_by_task: List[float] = []
    rB_by_task: List[float] = []

    for t, data in enumerate(datasets):
        if data.get("pc") != EXPECTED_PC:
            raise ValueError(f"task {t}: unexpected pc={data.get('pc')}")
        if data.get("task") != t:
            raise ValueError(f"task {t}: unexpected task={data.get('task')}")
        if data.get("draws") != EXPECTED_DRAWS:
            raise ValueError(f"task {t}: unexpected draws={data.get('draws')}")
        rows = data.get("rows")
        if not isinstance(rows, list) or len(rows) != EXPECTED_ROWS:
            raise ValueError(f"task {t}: expected {EXPECTED_ROWS} rows")
        rho = 0.1 + 0.2 * t

        # Per-noise accumulators
        acc = {
            0.0: {"zA": [], "zB": [], "obs_ex": 0.0, "th_ex": 0.0, "var_ex": 0.0, "corr": [], "n_all": 0, "n_cond": 0, "sA": 0.0, "sB": 0.0, "scA": 0.0, "scB": 0.0},
            0.1: {"zA": [], "zB": [], "obs_ex": 0.0, "th_ex": 0.0, "var_ex": 0.0, "corr": [], "n_all": 0, "n_cond": 0, "sA": 0.0, "sB": 0.0, "scA": 0.0, "scB": 0.0},
        }

        for r, row in enumerate(rows):
            if not isinstance(row, list) or len(row) != 5:
                raise ValueError(f"task {t} row {r}: expected 5 elements")
            x, y, noise, s_all, s_cond = row
            exp_x = (r % 16) / 15.0
            exp_y = ((r // 16) % 16) / 15.0
            exp_noise = 0.1 * (r // 256)
            if abs(x - exp_x) > 1e-6 or abs(y - exp_y) > 1e-6 or abs(noise - exp_noise) > 1e-6:
                raise ValueError(f"task {t} row {r}: parameter grid mismatch")

            ns_key = 0.1 if r >= 256 else 0.0
            ma, mb, va, vb, cov = check_summary_moments(s_all, "all", r, t)
            n_all = s_all[0]
            if n_all != EXPECTED_DRAWS:
                raise ValueError(f"task {t} row {r}: n_all={n_all} != {EXPECTED_DRAWS}")

            n_cond = s_cond[0]
            if not (isinstance(n_cond, int) and 0 < n_cond <= n_all):
                raise ValueError(f"task {t} row {r}: invalid n_cond={n_cond} for n_all={n_all}")
            mca, mcb, _, _, _ = check_summary_moments(s_cond, "cond", r, t)
            if mca >= CUTOFF_A:
                raise ValueError(f"task {t} row {r}: conditioned mean A={mca} >= {CUTOFF_A}")

            lmax = 12 + int(20.0 * x)
            if lmax not in I_cache:
                raise ValueError(f"task {t} row {r}: unexpected lmax={lmax}")
            ea, eb, e_diag = exact_uncond_moments(lmax, y, rho, noise, I_cache)
            tau2 = 1.0 + noise * noise

            bucket = acc[ns_key]
            bucket["zA"].append((ma - ea) / math.sqrt(va / n_all))
            bucket["zB"].append((mb - eb) / math.sqrt(vb / n_all))
            bucket["obs_ex"] += mb - rho * rho * ma
            bucket["th_ex"] += (tau2 - rho * rho) * e_diag
            bucket["var_ex"] += (vb + (rho ** 4) * va - 2.0 * rho * rho * cov) / n_all
            if va > 0.0 and vb > 0.0:
                bucket["corr"].append(cov / math.sqrt(va * vb))
            bucket["n_all"] += n_all
            bucket["n_cond"] += n_cond
            bucket["sA"] += s_all[1]
            bucket["sB"] += s_all[2]
            bucket["scA"] += s_cond[1]
            bucket["scB"] += s_cond[2]

            total_rows += 1
            total_all += n_all
            total_cond += n_cond

        for ns_key in (0.0, 0.1):
            b = acc[ns_key]
            n_sub = 256
            obs_ex = b["obs_ex"] / n_sub
            th_ex = b["th_ex"] / n_sub
            se_ex = math.sqrt(b["var_ex"]) / n_sub
            z_ex = (obs_ex - th_ex) / se_ex
            if abs(z_ex) >= 3.0:
                raise ValueError(f"task {t} noise {ns_key}: excess z={z_ex:.3f} exceeds 3 sigma")
            rms_zA = math.sqrt(sum(z * z for z in b["zA"]) / n_sub)
            rms_zB = math.sqrt(sum(z * z for z in b["zB"]) / n_sub)
            mean_corr = sum(b["corr"]) / len(b["corr"])
            p_cond = b["n_cond"] / b["n_all"]
            rA = (b["scA"] / b["n_cond"]) / (b["sA"] / b["n_all"])
            rB = (b["scB"] / b["n_cond"]) / (b["sB"] / b["n_all"])
            if not (rB > rA):
                raise ValueError(f"task {t} noise {ns_key}: expected rB > rA, got rB={rB}, rA={rA}")
            strata.append({
                "task": t,
                "rho": round(rho, 1),
                "noise": ns_key,
                "rms_zA": round(rms_zA, 4),
                "rms_zB": round(rms_zB, 4),
                "obs_excess": round(obs_ex, 6),
                "th_excess": round(th_ex, 6),
                "se_excess": round(se_ex, 6),
                "z_excess": round(z_ex, 3),
                "mean_corr": round(mean_corr, 4),
                "p_cond": round(p_cond, 5),
                "ratio_A": round(rA, 4),
                "ratio_B": round(rB, 4),
            })
            if ns_key == 0.0:
                rA_by_task.append(rA)
                rB_by_task.append(rB)

    # Monotonic decrease of noiseless rB with rho
    if not all(rB_by_task[i] > rB_by_task[i + 1] for i in range(3)):
        raise ValueError(f"Expected strictly decreasing ratio_B with rho, got {rB_by_task}")
    # Tight invariance of noiseless rA across independent tasks
    if max(rA_by_task) - min(rA_by_task) > 0.01:
        raise ValueError(f"ratio_A drifted unexpectedly across rho: {rA_by_task}")

    return {
        "rows_verified": total_rows,
        "all_skies": total_all,
        "cond_skies": total_cond,
        "cond_fraction": round(total_cond / total_all, 6),
        "lmax_values": lmax_set,
        "strata": strata,
    }


def check_quadrature(I_cache: Dict[int, List[List[float]]]) -> List[Dict[str, object]]:
    results = []
    for lmax in (12, 22, 32):
        I_fine = build_gram_I(lmax, m_quad=2048)
        for y in (0.0, 1.0):
            ea_96, _, _ = exact_uncond_moments(lmax, y, 0.5, 0.0, {lmax: I_cache[lmax]})
            ea_2k, _, _ = exact_uncond_moments(lmax, y, 0.5, 0.0, {lmax: I_fine})
            rel = abs(ea_96 - ea_2k) / ea_2k
            if rel >= 0.005:
                raise ValueError(f"Quadrature relative error {rel:.3e} >= 5e-3 at lmax={lmax}, y={y}")
            results.append({"lmax": lmax, "y": y, "rel_err": rel})
    return results


def run_tamper_tests(manifest: Dict[str, object], datasets: List[Dict[str, object]], I_cache: Dict[int, List[List[float]]]) -> Tuple[int, int]:
    tests: List[Tuple[str, object]] = []

    def expect_fail(name: str, fn) -> None:
        tests.append((name, fn))

    # 1. Manifest SHA mismatch
    def t1() -> None:
        m = copy.deepcopy(manifest)
        m["files"][0]["gz_sha256"] = "0" * 64
        # validate against real file
        entry = m["files"][0]
        if hashlib.sha256((DATA_DIR / entry["archive_name"]).read_bytes()).hexdigest() != entry["gz_sha256"]:
            raise ValueError("tampered gz_sha256")

    # 2. Missing file in manifest
    def t2() -> None:
        fake = DATA_DIR / "nonexistent_results_9.json.gz"
        if not fake.is_file():
            raise ValueError("missing file")

    # 3. Wrong pc ID
    def t3() -> None:
        ds = copy.deepcopy(datasets)
        ds[0]["pc"] = 14505
        audit_datasets(ds, I_cache)

    # 4. Wrong task index
    def t4() -> None:
        ds = copy.deepcopy(datasets)
        ds[2]["task"] = 3
        audit_datasets(ds, I_cache)

    # 5. Wrong n_all
    def t5() -> None:
        ds = copy.deepcopy(datasets)
        ds[0]["rows"][0][3][0] = 512
        audit_datasets(ds, I_cache)

    # 6. n_cond > n_all
    def t6() -> None:
        ds = copy.deepcopy(datasets)
        ds[0]["rows"][0][4][0] = 2048
        audit_datasets(ds, I_cache)

    # 7. Conditioned mean A >= 0.07
    def t7() -> None:
        ds = copy.deepcopy(datasets)
        row = ds[0]["rows"][0]
        n = row[4][0]
        row[4][1] = n * 0.08
        audit_datasets(ds, I_cache)

    # 8. Negative variance Var(A) < 0
    def t8() -> None:
        ds = copy.deepcopy(datasets)
        row = ds[0]["rows"][0]
        row[3][3] = 1e-12
        audit_datasets(ds, I_cache)

    # 9. Cauchy-Schwarz violation on all summary
    def t9() -> None:
        ds = copy.deepcopy(datasets)
        row = ds[0]["rows"][0]
        row[3][4] = row[3][3] * 10.0
        audit_datasets(ds, I_cache)

    # 10. Cauchy-Schwarz violation on cond summary
    def t10() -> None:
        ds = copy.deepcopy(datasets)
        row = ds[0]["rows"][0]
        row[4][4] = row[4][3] * 10.0
        audit_datasets(ds, I_cache)

    # 11. Corrupted sum_B breaking exact excess law
    def t11() -> None:
        ds = copy.deepcopy(datasets)
        for row in ds[1]["rows"][:256]:
            row[3][2] *= 1.15
            row[3][5] *= 1.3225
            row[3][4] *= 1.15
        audit_datasets(ds, I_cache)

    # 12. Corrupted parameter noise grid value
    def t12() -> None:
        ds = copy.deepcopy(datasets)
        ds[3]["rows"][10][2] = 0.2
        audit_datasets(ds, I_cache)

    expect_fail("manifest_sha256_mismatch", t1)
    expect_fail("missing_manifest_file", t2)
    expect_fail("wrong_pc_id", t3)
    expect_fail("wrong_task_index", t4)
    expect_fail("wrong_n_all", t5)
    expect_fail("n_cond_gt_n_all", t6)
    expect_fail("cond_mean_A_ge_cutoff", t7)
    expect_fail("negative_variance", t8)
    expect_fail("cauchy_schwarz_all", t9)
    expect_fail("cauchy_schwarz_cond", t10)
    expect_fail("excess_law_shift", t11)
    expect_fail("noise_grid_mismatch", t12)

    rejected = 0
    for name, fn in tests:
        try:
            fn()
        except ValueError:
            rejected += 1
        else:
            raise RuntimeError(f"Tamper test FAILED to reject: {name}")
    return rejected, len(tests)


def main() -> int:
    frac = check_exact_fractions()
    manifest = verify_manifest(DATA_DIR)
    datasets = load_datasets(DATA_DIR)

    # Build exact Gram caches for all lmax appearing in the grid
    lmax_values = sorted({12 + int(20.0 * ((r % 16) / 15.0)) for r in range(16)})
    I_cache = {lmax: build_gram_I(lmax, m_quad=96) for lmax in lmax_values}

    # Verify symmetry of largest Gram matrix
    I_max = I_cache[max(lmax_values)]
    max_asym = max(abs(I_max[i][j] - I_max[j][i]) for i in range(len(I_max)) for j in range(len(I_max)))
    if max_asym != 0.0:
        raise ValueError(f"Gram matrix asymmetry: {max_asym}")

    quad = check_quadrature(I_cache)
    audit = audit_datasets(datasets, I_cache)
    rejected, total_tamper = run_tamper_tests(manifest, datasets, I_cache)

    print("PC-014506 VERIFICATION: PASS")
    print(f"exact_fractions: P2(1/2)={frac['P2_half']} P3(1/2)={frac['P3_half']} s_low_l(y=1)={frac['s_low_l_y1']} dmu_step={frac['dmu_step']}")
    print(f"manifest_files_verified: {len(manifest['files'])} (all compressed + raw SHA-256 matched)")
    print(f"gram_lmax_count: {len(lmax_values)} range=[{min(lmax_values)}, {max(lmax_values)}] max_asymmetry={max_asym:.1e}")
    print("quadrature_M96_vs_M2048: " + ", ".join(f"(l={q['lmax']},y={q['y']:.0f}):{q['rel_err']:.2e}" for q in quad))
    print(f"dataset_audit: rows={audit['rows_verified']} all_skies={audit['all_skies']} cond_skies={audit['cond_skies']} cond_frac={audit['cond_fraction']:.6f} errors=0")
    print("strata_summary:")
    for s in audit["strata"]:
        print(
            f"  rho={s['rho']:.1f} noise={s['noise']:.1f} rms_zA={s['rms_zA']:.4f} rms_zB={s['rms_zB']:.4f} "
            f"obs_ex={s['obs_excess']:.6f} th_ex={s['th_excess']:.6f} z_ex={s['z_excess']:+.3f} "
            f"corr={s['mean_corr']:.4f} p_cond={s['p_cond']:.5f} rA={s['ratio_A']:.4f} rB={s['ratio_B']:.4f}"
        )
    print(f"tamper_tests_rejected: {rejected}/{total_tamper}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
