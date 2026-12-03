#!/usr/bin/env python3
"""
Step 2: Standing Height (Kosmicki, Ganel et al. Nature 2026; N = 826,066 RGC-ME exomes)
Exact Closed-Form Bayesian Gaussian Meta-Regression with Greedy Within-Gene LD Pruning (|r| <= 0.05)

Methodological guarantees:
  - Strictly protein-altering germline coding variants at unified AAF <= 0.001 (plus AAF <= 0.0001 sensitivity).
  - Synonymous, splice-region (+/-3..8 bp), UTR, and intronic variants 100% excluded.
  - Ephemeral chr1..chrX UKB within-gene genotype correlation streaming (|r| > 0.05 pruned; 0 B LD retained on disk).
  - Explicit IGLL5 exclusion & cohort audit (B-cell AID somatic hypermutation / IGLL1 paralog).
  - Exact closed-form conjugate Gaussian marginal likelihoods (Equation 1, zero Laplace error) for quantitative
    single-variant summary statistics (beta_hat_i, SE_i) in rank-inverse-normal height SD units:
      * Cohort-wide variance inflation calibration lam_meta = max(1, [1.4826 * MAD(Z)]^2) & bulk centering mu_meta.
      * Per-gene overdispersion safeguard (if within-gene MAD(Z_g) > 1.25, precision scaled by 1 / MAD(Z_g)^2).
      * Empirical-Bayes null intercept heterogeneity tau0 estimated across bulk genes (m_g >= 25).
      * Precision-weighted within-gene covariate centering (exact orthogonality between intercept alpha and slopes beta).
      * Full BMA across M1..M7 x prior scales S = {0.25, 0.50, 1.00} (plus S = {0.10, 0.25, 0.50} sensitivity).
      * Exact 4-axis atomic decomposition: log10_BF_intercept, log10_BF_beta_M1_LoF_only,
        log10_BF_beta_M2_AM_only, log10_BF_beta_M3_Constraint_only, and omnibus log10_BF_joint.
  - Complete head-to-head cross-reference against Locke_2026.sumstats.gene_based.tsv.gz
    (GENE_P_NonSyn, BURDEN-ACAT, SKATO-ACAT, ACATV-ACAT, BURDEN-SBAT, and all individual ADD-WGR-LR masks).
"""
import collections
import json
import math
import os
import shutil
import subprocess
import tarfile
import time
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.special import logsumexp

HEIGHT_DIR = "/Users/bonanza/.gemini/antigravity/scratch/height-bayesian-metaregression"
DATA_DIR = f"{HEIGHT_DIR}/data"
OUT_DIR = f"{HEIGHT_DIR}/results"
os.makedirs(OUT_DIR, exist_ok=True)

IN_PARQUET = f"{DATA_DIR}/height_coding_af001.parquet"
PRUNED_PARQUET = f"{DATA_DIR}/height_coding_af001_pruned_r005.parquet"
GENE_BASED_PATH = f"{DATA_DIR}/Locke_2026.sumstats.gene_based.tsv.gz"

FOLDER_ID = "1yf1TlzIn61nREJmxS72K4B9QdLHFDdFH"
TMP_DIR = "/tmp/ephemeral_ld_r005_height"
R_THRESH = 0.05

PLOF_SET = {"stop_gained", "splice_acceptor_variant", "splice_donor_variant", "frameshift_variant"}
SHM_PARALOG_EXCLUSION_GENES = {"IGLL5"}

MOD_SPECS = [
    ("M1_LoF_only", (2,)),
    ("M2_AM_only", (1,)),
    ("M3_Constraint_only", (0,)),
    ("M4_LoF_Constraint", (0, 2)),
    ("M5_AM_LoF", (1, 2)),
    ("M6_AM_Constraint", (0, 1)),
    ("M7_AM_LoF_Constraint", (0, 1, 2)),
]


def build_ephemeral_r005_gt_adjacency(target_vids: set) -> dict:
    """Stream chr1..chrX LD tarballs, extract |r| > 0.05 edges on target_vids, delete every tarball immediately."""
    t0 = time.time()
    os.makedirs(TMP_DIR, exist_ok=True)
    adj = collections.defaultdict(set)
    try:
        env = os.environ.copy()
        env["AGY_ACCOUNT"] = "mrivas@stanford.edu"
        out = subprocess.check_output(["gdrive", "readonly", "ls", FOLDER_ID, "--max", "50", "--json"], text=True, env=env)
        tars = [x for x in json.loads(out) if x["name"].endswith(".tar.gz")]
        tars.sort(key=lambda x: int(x.get("size", 0)))

        def dl_one(item):
            p = os.path.join(TMP_DIR, item["name"])
            for _ in range(4):
                try:
                    subprocess.check_call(["gdrive", "readonly", "download", item["id"], "--out", p], env=env)
                    if os.path.exists(p) and os.path.getsize(p) > 0:
                        return p
                except Exception:
                    time.sleep(2)
            raise RuntimeError(f"Download failed for {item['name']}")

        with ThreadPoolExecutor(max_workers=3) as pool:
            futs = {}
            for k in range(min(3, len(tars))):
                futs[k] = pool.submit(dl_one, tars[k])

            for idx, item in enumerate(tars):
                tar_path = futs.pop(idx).result()
                if idx + 3 < len(tars):
                    futs[idx + 3] = pool.submit(dl_one, tars[idx + 3])

                vs, bs = {}, {}
                with np.errstate(invalid="ignore"), tarfile.open(tar_path, "r:gz") as tf:
                    for m in tf:
                        if not m.isfile():
                            continue
                        bn = m.name.split("/")[-1]
                        if bn.endswith(".unphased.vcor1.bin.vars"):
                            gk = bn[: -len(".unphased.vcor1.bin.vars")]
                            vs[gk] = tf.extractfile(m).read().decode("utf-8").splitlines()
                        elif bn.endswith(".unphased.vcor1.bin"):
                            gk = bn[: -len(".unphased.vcor1.bin")]
                            b = tf.extractfile(m).read()
                            if gk in vs:
                                vl = vs.pop(gk)
                                keep_i = [i for i, v in enumerate(vl) if v in target_vids]
                                if len(keep_i) > 1:
                                    n = math.isqrt(len(b) // 4)
                                    rm = np.frombuffer(b, dtype=np.float32).reshape((n, n))
                                    ki = np.asarray(keep_i, dtype=np.int32)
                                    sub_r = rm[np.ix_(ki, ki)]
                                    ri, ci = np.where((sub_r > R_THRESH) | (sub_r < -R_THRESH))
                                    up = ri < ci
                                    for a, c_idx in zip(ri[up], ci[up]):
                                        u, v = vl[ki[a]], vl[ki[c_idx]]
                                        if u != v:
                                            adj[u].add(v)
                                            adj[v].add(u)
                                    del rm, sub_r
                            else:
                                n = math.isqrt(len(b) // 4)
                                if n > 1:
                                    rm = np.frombuffer(b, dtype=np.float32).reshape((n, n))
                                    ri, ci = np.where((rm > R_THRESH) | (rm < -R_THRESH))
                                    up = ri < ci
                                    bs[gk] = (ri[up].astype(np.int32), ci[up].astype(np.int32))
                                    del rm
                                else:
                                    bs[gk] = (np.empty(0, np.int32), np.empty(0, np.int32))
                            del b
                        else:
                            continue

                        if gk in vs and gk in bs:
                            vl = vs.pop(gk)
                            ri, ci = bs.pop(gk)
                            if len(ri) > 0:
                                in_t = np.fromiter((v in target_vids for v in vl), dtype=bool, count=len(vl))
                                if in_t.sum() > 1:
                                    mk = in_t[ri] & in_t[ci]
                                    for a, c_idx in zip(ri[mk], ci[mk]):
                                        u, v = vl[a], vl[c_idx]
                                        if u != v:
                                            adj[u].add(v)
                                            adj[v].add(u)

                if os.path.exists(tar_path):
                    os.remove(tar_path)
                print(f"  [LD |r|>0.05 {idx+1:2d}/23] {item['name']:12s} done ({time.time()-t0:5.1f}s), coupled vars={len(adj):,}", flush=True)
    finally:
        if os.path.exists(TMP_DIR):
            shutil.rmtree(TMP_DIR, ignore_errors=True)
        print(f"Cleaned {TMP_DIR}; 0 LD files remain on disk. Coupled coding variants (|r|>{R_THRESH}): {len(adj):,} in {time.time()-t0:.1f}s!", flush=True)
    return adj


def greedy_prune_dataframe(df: pd.DataFrame, adj: dict) -> pd.DataFrame:
    """MAC-ordered greedy within-gene LD pruning (|r| <= 0.05)."""
    t0 = time.time()
    n = len(df)
    keep_mask = np.ones(n, dtype=bool)
    vids = df["variantID"].to_numpy()
    macs = df["mac"].to_numpy(np.float64)
    in_adj = np.fromiter((v in adj for v in vids), dtype=bool, count=n)
    if np.any(in_adj):
        sub_idx = np.flatnonzero(in_adj)
        gids = df["gene_id"].to_numpy()[sub_idx]
        by_g = collections.defaultdict(list)
        for pos_i, orig_i in enumerate(sub_idx):
            by_g[gids[pos_i]].append(orig_i)
        for _, idxs in by_g.items():
            if len(idxs) <= 1:
                continue
            idxs.sort(key=lambda k: (-macs[k], vids[k]))
            pruned_vids = set()
            for k in idxs:
                v = vids[k]
                if v in pruned_vids:
                    keep_mask[k] = False
                else:
                    pruned_vids.update(adj[v])
    removed = int((~keep_mask).sum())
    print(f"    Greedy LD pruning removed {removed:,} / {n:,} rows ({100.0 * removed / max(n, 1):.2f}%) in {time.time()-t0:.1f}s", flush=True)
    return df.loc[keep_mask].copy().reset_index(drop=True)


def fit_gaussian_exact(b, w, X, prior_sd):
    """
    Exact closed-form conjugate Bayesian Gaussian linear meta-regression marginal likelihood
    (up to gene-specific likelihood constant C_g which cancels identically in all Bayes factors):
      log p(b | M) - C_g = 0.5 * r^T J^{-1} r - 0.5 * logdet(I_d + D_sigma H_lik D_sigma)
    where H_lik = X^T W X, r = X^T W b, J = H_lik + diag(1/prior_sd^2).
    """
    d = X.shape[1]
    Xw = X * w[:, None]
    H_lik = Xw.T @ X
    r = Xw.T @ b
    prior_prec = 1.0 / (prior_sd ** 2)
    J = H_lik + np.diag(prior_prec)
    theta = np.linalg.solve(J, r)
    M_mat = np.eye(d) + (H_lik * prior_sd[:, None]) * prior_sd[None, :]
    _, logdet = np.linalg.slogdet(M_mat)
    lml = 0.5 * float(r @ theta) - 0.5 * float(logdet)
    post_se = np.sqrt(np.maximum(np.diag(np.linalg.inv(J)), 0.0))
    return lml, theta, post_se


def calibrate_height_gaussian(df: pd.DataFrame):
    """
    Cohort-wide variance inflation lam_meta, bulk centering mu_meta, and Empirical-Bayes
    null intercept heterogeneity tau0 on quantitative standing height summary statistics.
    """
    b_raw = df["effect"].to_numpy(np.float64)
    v_raw = np.clip(df["se"].to_numpy(np.float64) ** 2, 1e-10, None)
    z_raw = b_raw / np.sqrt(v_raw)

    med_z = float(np.median(z_raw))
    mad_z = float(np.median(np.abs(z_raw - med_z)) * 1.4826)
    lam_meta = max(1.0, mad_z ** 2)
    w_all = 1.0 / (lam_meta * v_raw)

    keep_bulk = np.abs(z_raw - med_z) <= 5.0
    mu_meta = float(np.average(b_raw[keep_bulk], weights=w_all[keep_bulk]))
    b_adj = b_raw - mu_meta

    # Estimate Empirical-Bayes background null intercept SD tau0 across genes with n >= 25
    # Height is polygenic (hundreds of true loci in tails), so evaluate both 1% and 2.5% tail trimming;
    # use 2.5% trimming (robust to ~300 true height genes across 18,500 genes) with floor 0.010 SD.
    g_df = pd.DataFrame({
        "gene_id": df["gene_id"].to_numpy(),
        "S": w_all * b_adj,
        "I": w_all,
    }).groupby("gene_id", observed=True).agg(n=("I", "size"), S=("S", "sum"), I=("I", "sum"))
    g_df = g_df[(g_df["n"] >= 25) & (g_df["I"] > 0.5)]
    z0 = g_df["S"].to_numpy() / np.sqrt(g_df["I"].to_numpy())
    lam_gene_gc = float(np.median(z0 ** 2) / 0.4549364)

    def est_tau(trim_q):
        ql, qh = np.quantile(z0, [trim_q, 1.0 - trim_q])
        sub = g_df[(z0 >= ql) & (z0 <= qh)]
        S_eb = sub["S"].to_numpy(np.float64)
        I_eb = sub["I"].to_numpy(np.float64)
        ahat2 = (S_eb / I_eb) ** 2
        invI = 1.0 / I_eb
        def nll(lt):
            vt = invI + np.exp(2.0 * lt)
            return 0.5 * float(np.sum(np.log(vt) + ahat2 / vt))
        return float(np.exp(minimize_scalar(nll, bounds=(np.log(0.002), np.log(0.50)), method="bounded").x))

    tau0_trim005 = est_tau(0.005)
    tau0_trim025 = est_tau(0.025)
    tau0 = max(tau0_trim025, 0.010)

    cal_info = {
        "n_variants_total": int(len(df)),
        "med_z_raw": round(med_z, 5),
        "mad_z_raw": round(mad_z, 5),
        "lam_meta": round(lam_meta, 5),
        "mu_meta": round(mu_meta, 6),
        "gene_level_lambda_gc": round(lam_gene_gc, 4),
        "tau0_trim005": round(tau0_trim005, 5),
        "tau0_trim025": round(tau0_trim025, 5),
        "tau0_used": round(tau0, 5),
    }
    return b_adj, w_all, cal_info


def _fit_gene_chunk(args):
    packets, tau0, prior_scales = args
    mid_scale = prior_scales[len(prior_scales) // 2]
    tau_nuis = math.hypot(tau0, mid_scale)
    ln10 = math.log(10.0)
    lnS = math.log(float(len(prior_scales)))
    ln7 = math.log(7.0)
    ln3 = math.log(3.0)
    out = []

    for gid, gname, chrom, b, w, X_raw, n_plof, n_mis, sum_mac in packets:
        n = len(b)
        w_eff = w
        mad_g = 1.0
        if n >= 10:
            zg = b * np.sqrt(w)
            mad_g = float(np.median(np.abs(zg - np.median(zg))) * 1.4826)
            if mad_g > 1.25:
                w_eff = w / (mad_g ** 2)

        W0 = float(np.sum(w_eff))
        if W0 <= 1e-10:
            continue

        ones = np.ones((n, 1), dtype=np.float64)
        lm00, th00, se00 = fit_gaussian_exact(b, w_eff, ones, np.array([tau0]))

        # Intercept-only alternative across prior_scales
        lm10_list = []
        th_int_mid, se_int_mid = th00, se00
        for s in prior_scales:
            lm_s, th_s, se_s = fit_gaussian_exact(b, w_eff, ones, np.array([math.hypot(tau0, s)]))
            lm10_list.append(lm_s)
            if s == mid_scale:
                th_int_mid, se_int_mid = th_s, se_s
        lm10 = float(logsumexp(lm10_list) - lnS)
        l10_bf_int = (lm10 - lm00) / ln10

        # Precision-weighted centering: exact orthogonality between alpha and beta under W_eff
        Xc = X_raw - (w_eff @ X_raw) / W0

        # Baseline for slope models (nuisance intercept at mid_scale)
        lmb0 = lm10_list[len(prior_scales) // 2]
        mod_bf = {}
        mod_lms = []
        m7_map = np.zeros(4, dtype=np.float64)
        m7_se = np.zeros(4, dtype=np.float64)
        m1_map = np.nan
        m1_se = np.nan
        m2_map = np.nan
        m2_se = np.nan
        m3_map = np.nan
        m3_se = np.nan

        for m_name, cols_idx in MOD_SPECS:
            act = [j for j in cols_idx if np.ptp(Xc[:, j]) > 1e-8]
            if not act:
                mod_bf[m_name] = 0.0
                mod_lms.append(lmb0)
                continue
            Xf = np.hstack([ones, Xc[:, act]])
            lms_m = []
            for s in prior_scales:
                lm_b, th_b, se_b = fit_gaussian_exact(
                    b, w_eff, Xf, np.array([tau_nuis] + [s] * len(act))
                )
                lms_m.append(lm_b)
                if s == mid_scale:
                    if m_name == "M7_AM_LoF_Constraint":
                        m7_map[0], m7_se[0] = th_b[0], se_b[0]
                        for k_pos, orig_j in enumerate(act):
                            m7_map[1 + orig_j] = th_b[1 + k_pos]
                            m7_se[1 + orig_j] = se_b[1 + k_pos]
                    elif m_name == "M1_LoF_only":
                        m1_map, m1_se = float(th_b[1]), float(se_b[1])
                    elif m_name == "M2_AM_only":
                        m2_map, m2_se = float(th_b[1]), float(se_b[1])
                    elif m_name == "M3_Constraint_only":
                        m3_map, m3_se = float(th_b[1]), float(se_b[1])

            lm_m = float(logsumexp(lms_m) - lnS)
            mod_lms.append(lm_m)
            mod_bf[m_name] = (lm_m - lmb0) / ln10

        lm_bma = float(logsumexp(mod_lms) - ln7)
        l10_bf_bma = (lm_bma - lmb0) / ln10
        lm_slope_only = lm00 + (lm_bma - lmb0)
        lm_joint = float(logsumexp([lm10, lm_slope_only, lm_bma]) - ln3)
        l10_bf_joint = (lm_joint - lm00) / ln10

        # Identify primary atomic driver & directional effect (in SD units)
        atomic = {
            "Intercept": l10_bf_int,
            "pLoF (M1)": mod_bf["M1_LoF_only"],
            "AlphaMissense (M2)": mod_bf["M2_AM_only"],
            "HMM Constraint (M3)": mod_bf["M3_Constraint_only"],
        }
        primary_driver = max(atomic.items(), key=lambda kv: kv[1])[0]
        if primary_driver == "Intercept":
            dir_beta = float(th_int_mid[0])
        elif primary_driver == "pLoF (M1)":
            dir_beta = float(m1_map) if np.isfinite(m1_map) else float(m7_map[3])
        elif primary_driver == "AlphaMissense (M2)":
            dir_beta = float(m2_map) if np.isfinite(m2_map) else float(m7_map[2])
        else:
            dir_beta = float(m3_map) if np.isfinite(m3_map) else float(m7_map[1])

        stature_dir = "Short (-)" if dir_beta < 0 else "Tall (+)"

        rec = {
            "gene_id": gid,
            "gene_name": gname,
            "chr": chrom,
            "n_variants": n,
            "n_pLoF": n_plof,
            "n_missense": n_mis,
            "sum_mac": int(round(sum_mac)),
            "mad_gene": round(mad_g, 4),
            "precision_W0": round(W0, 3),
            "alpha_map": round(float(th_int_mid[0]), 5),
            "alpha_se": round(float(se_int_mid[0]), 5),
            "beta_con_map": round(float(m7_map[1]), 5),
            "beta_am_map": round(float(m7_map[2]), 5),
            "beta_plof_map": round(float(m7_map[3]), 5),
            "beta_m1_lof_map": round(float(m1_map), 5) if np.isfinite(m1_map) else np.nan,
            "beta_m2_am_map": round(float(m2_map), 5) if np.isfinite(m2_map) else np.nan,
            "beta_m3_con_map": round(float(m3_map), 5) if np.isfinite(m3_map) else np.nan,
            "primary_driver": primary_driver,
            "driver_effect_sd": round(dir_beta, 5),
            "stature_direction": stature_dir,
            "log10_BF_intercept": round(l10_bf_int, 5),
            "log10_BF_beta_BMA": round(l10_bf_bma, 5),
            "log10_BF_beta_M7": round(mod_bf["M7_AM_LoF_Constraint"], 5),
            "log10_BF_joint": round(l10_bf_joint, 5),
        }
        for m_name, _ in MOD_SPECS:
            rec[f"log10_BF_beta_{m_name}"] = round(mod_bf[m_name], 5)
        out.append(rec)
    return out


def fit_dataset_gaussian(df_in: pd.DataFrame, prior_scales=(0.25, 0.50, 1.00), min_variants: int = 25, n_workers: int = 8):
    t0 = time.time()
    df = df_in.copy().reset_index(drop=True)
    eps = 0.01
    p_con = np.clip(df["prob_0"].fillna(df["prob_0"].mean()).to_numpy(np.float64), eps, 1.0 - eps)
    p_am = np.clip(df["am_pathogenicity"].fillna(df["am_pathogenicity"].mean()).to_numpy(np.float64), eps, 1.0 - eps)

    df["x_con"] = -np.log1p(-p_con)
    df["x_am"] = -np.log1p(-p_am)
    df["x_lof"] = df["consequence"].isin(PLOF_SET).to_numpy(np.float64)

    b_adj, w_all, cal_info = calibrate_height_gaussian(df)
    cal_info["prior_scales"] = list(prior_scales)

    X_arr = df[["x_con", "x_am", "x_lof"]].to_numpy(np.float64)
    lof_int = (df["x_lof"].to_numpy() > 0.5).astype(np.int32)
    mis_int = (df["consequence"].to_numpy() == "missense_variant").astype(np.int32)
    mac_arr = df["mac"].to_numpy(np.float64)
    chr_arr = df["chr"].to_numpy()

    packets = []
    for (gid, gname), ii_raw in df.groupby(["gene_id", "gene_name"], observed=True, sort=False).groups.items():
        ii = np.asarray(ii_raw, dtype=np.int64)
        if len(ii) < min_variants:
            continue
        packets.append((
            str(gid), str(gname), str(chr_arr[ii[0]]),
            b_adj[ii], w_all[ii], X_arr[ii],
            int(np.sum(lof_int[ii])), int(np.sum(mis_int[ii])), float(np.sum(mac_arr[ii])),
        ))

    chunk_sz = max(1, (len(packets) + n_workers * 4 - 1) // (n_workers * 4))
    chunks = [(packets[k: k + chunk_sz], cal_info["tau0_used"], prior_scales) for k in range(0, len(packets), chunk_sz)]
    all_rows = []
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for res_chunk in ex.map(_fit_gene_chunk, chunks):
            all_rows.extend(res_chunk)

    res_df = pd.DataFrame(all_rows).sort_values("log10_BF_joint", ascending=False).reset_index(drop=True)
    print(f"    Fitted {len(res_df):,} genes (Gaussian exact, S={prior_scales}) in {time.time()-t0:.1f}s | cal={cal_info}", flush=True)
    return res_df, cal_info


def load_kosmicki_gene_based():
    """Parse Locke_2026.sumstats.gene_based.tsv.gz into one clean gene-level benchmark table."""
    t0 = time.time()
    print("[Kosmicki Benchmark] Loading Locke_2026.sumstats.gene_based.tsv.gz...", flush=True)
    gb = pd.read_csv(GENE_BASED_PATH, sep="\t", low_memory=False)
    parsed = gb["Name"].str.extract(r"^([^\(]+)\((ENSG[0-9]+)\)\.GENE(?:\.(.*))?$")
    gb["kosmicki_symbol"] = parsed[0]
    gb["gene_id"] = parsed[1]
    gb["mask"] = parsed[2].fillna("AGGREGATE")

    gp = gb[gb["Model"] == "GENE_P_NonSyn"][["gene_id", "kosmicki_symbol", "Pval", "Info"]].copy()
    gp["kosmicki_strongest_mask"] = gp["Info"].str.extract(r"STRONGEST_MASK=([^;]+)")
    gp = gp.rename(columns={"Pval": "kosmicki_gene_p_nonsyn"}).drop(columns=["Info"]).drop_duplicates("gene_id")

    # Add rank of GENE_P_NonSyn
    gp = gp.sort_values("kosmicki_gene_p_nonsyn").reset_index(drop=True)
    gp["kosmicki_gene_p_rank"] = np.arange(1, len(gp) + 1)

    for model_name, col_out in [
        ("ADD-WGR-BURDEN-ACAT_NonSyn", "kosmicki_burden_acat_p"),
        ("ADD-WGR-SKATO-ACAT_NonSyn", "kosmicki_skato_acat_p"),
        ("ADD-WGR-ACATV-ACAT_NonSyn", "kosmicki_acatv_acat_p"),
        ("ADD-WGR-BURDEN-SBAT_NonSyn", "kosmicki_sbat_p"),
    ]:
        sub = gb[gb["Model"] == model_name][["gene_id", "Pval"]].drop_duplicates("gene_id").rename(columns={"Pval": col_out})
        gp = pd.merge(gp, sub, on="gene_id", how="left")

    # Min p across all non-synonymous masks (both ADD-WGR-LR only and ALL models)
    ns = gb[~gb["mask"].str.startswith("synonymous")]
    min_all = ns.groupby("gene_id", observed=True)["Pval"].min().rename("kosmicki_min_all_nonsyn_p")
    min_lr = ns[ns["Model"] == "ADD-WGR-LR"].groupby("gene_id", observed=True)["Pval"].min().rename("kosmicki_min_lr_nonsyn_p")
    gp = pd.merge(gp, min_all, on="gene_id", how="left")
    gp = pd.merge(gp, min_lr, on="gene_id", how="left")

    # Also record pLoF.0.001 and pLoF.singleton burden effects & p-values
    for mask_key, pfx in [("pLoF.0.001", "kosmicki_plof_001"), ("pLoF.singleton", "kosmicki_plof_sing")]:
        sub = gb[(gb["mask"] == mask_key) & (gb["Model"] == "ADD-WGR-LR")][["gene_id", "Effect", "Pval"]].drop_duplicates("gene_id")
        sub = sub.rename(columns={"Effect": f"{pfx}_eff", "Pval": f"{pfx}_p"})
        gp = pd.merge(gp, sub, on="gene_id", how="left")

    print(f"    Parsed {len(gp):,} genes from Kosmicki et al. (2026) gene-based stats in {time.time()-t0:.1f}s", flush=True)
    return gp


def main():
    t_start = time.time()
    print("[1/5] Loading curated height rare coding variants...", flush=True)
    df_all = pd.read_parquet(IN_PARQUET)
    print(f"      Loaded {len(df_all):,} rows across {df_all['gene_id'].nunique():,} genes", flush=True)

    # Separate IGLL5 exclusion & audit
    igll5_raw = df_all[df_all["gene_name"].isin(SHM_PARALOG_EXCLUSION_GENES)].copy()
    df_main_raw = df_all[~df_all["gene_name"].isin(SHM_PARALOG_EXCLUSION_GENES)].copy().reset_index(drop=True)
    print(f"      Excluded IGLL5 ({len(igll5_raw):,} variants) from primary scan for dedicated audit.", flush=True)

    # [2/5] Ephemeral UKB LD pruning (|r| <= 0.05) — reuse pruned parquet if already generated cleanly
    if os.path.exists(PRUNED_PARQUET):
        print(f"[2/5] Loading existing LD-pruned parquet {PRUNED_PARQUET}...", flush=True)
        df_pruned = pd.read_parquet(PRUNED_PARQUET)
        n_ld_coupled = None
    else:
        print("[2/5] Streaming chr1..chrX UKB LD tarballs ephemerally (|r| > 0.05 pruned; 0 B LD kept)...", flush=True)
        target_vids = set(df_main_raw["variantID"].unique().tolist())
        adj = build_ephemeral_r005_gt_adjacency(target_vids)
        n_ld_coupled = len(adj)
        df_pruned = greedy_prune_dataframe(df_main_raw, adj)
        del adj
        df_pruned.to_parquet(PRUNED_PARQUET, index=False)
        print(f"      Saved LD-pruned height coding parquet ({len(df_pruned):,} variants) -> {PRUNED_PARQUET}", flush=True)

    # Audit IGLL5 separately (using unpruned IGLL5 rows)
    igll5_audit = {}
    if len(igll5_raw) >= 10:
        ig_res, _ = fit_dataset_gaussian(igll5_raw, prior_scales=(0.25, 0.50, 1.00), min_variants=10, n_workers=1)
        if len(ig_res):
            igll5_audit = ig_res.iloc[0].to_dict()
            print(f"      IGLL5 audit: n={len(igll5_raw)}, log10_BF_joint={igll5_audit['log10_BF_joint']:.3f}", flush=True)

    # [3/5] Fit primary Bayesian Gaussian Meta-Regression (AAF <= 0.001, S = {0.25, 0.50, 1.00})
    #       + sensitivity grid S = {0.10, 0.25, 0.50} + ultra-rare AAF <= 0.0001
    print("\n[3/5] Running Exact Bayesian Gaussian Meta-Regression...", flush=True)
    res_primary, cal_primary = fit_dataset_gaussian(df_pruned, prior_scales=(0.25, 0.50, 1.00), min_variants=25, n_workers=8)
    res_small_s, cal_small_s = fit_dataset_gaussian(df_pruned, prior_scales=(0.10, 0.25, 0.50), min_variants=25, n_workers=8)
    df_ur = df_pruned[df_pruned["aaf"] <= 0.0001].copy().reset_index(drop=True)
    res_ur, cal_ur = fit_dataset_gaussian(df_ur, prior_scales=(0.25, 0.50, 1.00), min_variants=25, n_workers=8)

    # Attach small-scale & ultra-rare log10_BF_joint onto primary table for cross-checking
    res_primary = pd.merge(
        res_primary,
        res_small_s[["gene_id", "log10_BF_joint"]].rename(columns={"log10_BF_joint": "log10_BF_joint_S010_050"}),
        on="gene_id", how="left",
    )
    res_primary = pd.merge(
        res_primary,
        res_ur[["gene_id", "n_variants", "log10_BF_joint"]].rename(columns={
            "n_variants": "n_variants_af0001",
            "log10_BF_joint": "log10_BF_joint_af0001",
        }),
        on="gene_id", how="left",
    )

    # [4/5] Cross-reference against Kosmicki, Ganel et al. (Nature 2026) gene-based results
    print("\n[4/5] Cross-referencing against Kosmicki, Ganel et al. (Nature 2026)...", flush=True)
    kos_df = load_kosmicki_gene_based()
    res_primary = pd.merge(res_primary, kos_df, on="gene_id", how="left")

    # Define Kosmicki tiers cleanly
    EXOME_BONF = 0.05 / 19105.0  # 2.6171e-6
    TOP207_P = float(kos_df.loc[kos_df["kosmicki_gene_p_rank"] == 207, "kosmicki_gene_p_nonsyn"].iloc[0])

    res_primary["in_kosmicki_top207"] = res_primary["kosmicki_gene_p_nonsyn"].fillna(1.0) <= TOP207_P
    res_primary["in_kosmicki_genep_bonf"] = res_primary["kosmicki_gene_p_nonsyn"].fillna(1.0) < EXOME_BONF
    res_primary["in_kosmicki_any_nonsyn_bonf"] = res_primary["kosmicki_min_all_nonsyn_p"].fillna(1.0) < EXOME_BONF
    res_primary["new_beyond_kosmicki_genep_bonf"] = (res_primary["log10_BF_joint"] >= 4.0) & (~res_primary["in_kosmicki_genep_bonf"])
    res_primary["new_beyond_kosmicki_all_masks"] = (res_primary["log10_BF_joint"] >= 4.0) & (~res_primary["in_kosmicki_any_nonsyn_bonf"])
    res_primary["new_beyond_kosmicki_top207"] = (res_primary["log10_BF_joint"] >= 4.0) & (~res_primary["in_kosmicki_top207"])

    # [5/5] Save full results + print comprehensive scientific audit
    out_tsv = f"{OUT_DIR}/height_bayesian_gaussian_af001_r005.tsv"
    res_primary.to_csv(out_tsv, sep="\t", index=False)
    res_small_s.to_csv(f"{OUT_DIR}/height_bayesian_gaussian_af001_S010_050_r005.tsv", sep="\t", index=False)
    res_ur.to_csv(f"{OUT_DIR}/height_bayesian_gaussian_af0001_r005.tsv", sep="\t", index=False)

    summary = {
        "n_raw_coding_excl_igll5": int(len(df_main_raw)),
        "n_pruned_r005": int(len(df_pruned)),
        "n_ld_coupled_vids": n_ld_coupled,
        "n_genes_tested": int(len(res_primary)),
        "cal_primary": cal_primary,
        "cal_small_s": cal_small_s,
        "cal_ur": cal_ur,
        "igll5_audit": igll5_audit,
        "kosmicki_exome_bonf_p": EXOME_BONF,
        "kosmicki_top207_p_cutoff": TOP207_P,
        "counts_primary": {
            "log10BF_ge_4": int((res_primary["log10_BF_joint"] >= 4.0).sum()),
            "log10BF_ge_3": int((res_primary["log10_BF_joint"] >= 3.0).sum()),
            "log10BF_ge_2": int((res_primary["log10_BF_joint"] >= 2.0).sum()),
            "new_beyond_top207_ge_4": int(res_primary["new_beyond_kosmicki_top207"].sum()),
            "new_beyond_genep_bonf_ge_4": int(res_primary["new_beyond_kosmicki_genep_bonf"].sum()),
            "new_beyond_all_masks_ge_4": int(res_primary["new_beyond_kosmicki_all_masks"].sum()),
            "new_beyond_genep_bonf_ge_3": int(((res_primary["log10_BF_joint"] >= 3.0) & (~res_primary["in_kosmicki_genep_bonf"])).sum()),
            "new_beyond_all_masks_ge_3": int(((res_primary["log10_BF_joint"] >= 3.0) & (~res_primary["in_kosmicki_any_nonsyn_bonf"])).sum()),
        },
        "counts_small_s": {
            "log10BF_ge_4": int((res_small_s["log10_BF_joint"] >= 4.0).sum()),
            "log10BF_ge_3": int((res_small_s["log10_BF_joint"] >= 3.0).sum()),
        },
        "counts_ur": {
            "log10BF_ge_4": int((res_ur["log10_BF_joint"] >= 4.0).sum()),
            "log10BF_ge_3": int((res_ur["log10_BF_joint"] >= 3.0).sum()),
        },
    }
    with open(f"{OUT_DIR}/height_calibration_and_summary.json", "w") as f:
        json.dump(summary, f, indent=2)

    print("\n" + "=" * 90)
    print(f"STANDING HEIGHT BAYESIAN GAUSSIAN META-REGRESSION COMPLETE ({time.time()-t_start:.1f}s)")
    print("=" * 90)
    print(json.dumps(summary["counts_primary"], indent=2))
    print("Small-scale S={0.10,0.25,0.50} counts:", summary["counts_small_s"])
    print("Ultra-rare AAF<=0.0001 counts:", summary["counts_ur"])

    # Giant coding gene negative-control check
    giants = ["TTN", "MUC16", "OBSCN", "SYNE1", "SYNE2", "NEB", "RYR1", "RYR2", "USH2A", "HMCN1", "DST", "PCLO", "DNAH5", "DNAH11"]
    print("\n--- Giant Coding Gene Calibration Audit ---")
    print(res_primary[res_primary["gene_name"].isin(giants)][[
        "gene_name", "n_variants", "mad_gene", "log10_BF_joint", "log10_BF_intercept",
        "log10_BF_beta_M1_LoF_only", "log10_BF_beta_M2_AM_only", "kosmicki_gene_p_nonsyn"
    ]].to_string(index=False))

    # Top 25 overall discoveries
    print("\n--- Top 25 Standing Height Discoveries (log10_BF_joint) ---")
    cols_show = [
        "gene_name", "chr", "n_variants", "log10_BF_joint", "primary_driver",
        "driver_effect_sd", "stature_direction", "kosmicki_gene_p_nonsyn", "kosmicki_min_all_nonsyn_p"
    ]
    print(res_primary[cols_show].head(25).to_string(index=False))

    # Top NEW discoveries missed by Kosmicki GENE_P_NonSyn (< 2.62e-6) at log10BF >= 3.0!
    new_genep = res_primary[(res_primary["log10_BF_joint"] >= 3.0) & (~res_primary["in_kosmicki_genep_bonf"])]
    print(f"\n--- NEW Standing Height Genes Missed by Kosmicki GENE_P_NonSyn (p >= 2.62e-6), log10BF >= 3.0 (n={len(new_genep)}) ---")
    print(new_genep[[
        "gene_name", "chr", "n_variants", "n_pLoF", "log10_BF_joint", "log10_BF_joint_S010_050",
        "log10_BF_intercept", "log10_BF_beta_M1_LoF_only", "log10_BF_beta_M2_AM_only", "log10_BF_beta_M3_Constraint_only",
        "primary_driver", "driver_effect_sd", "stature_direction",
        "kosmicki_gene_p_nonsyn", "kosmicki_min_all_nonsyn_p"
    ]].head(50).to_string(index=False))


if __name__ == "__main__":
    main()
