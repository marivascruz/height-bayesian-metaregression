#!/usr/bin/env python3
"""
3Blue1Brown-Style Mathematical Animation & Neural Voiceover Generator for Standing Height:
"Exact Bayesian Gaussian Meta-Regression of 826,066 Exomes Uncovers 43 New Standing Height
 Genes Beyond Kosmicki, Ganel et al. (Nature 2026)"

8 Scenes, 1920x1080 @ 24 fps H.264 + AAC (en-US-AndrewNeural):
  1. Beyond Discrete Masks: 826,066 Exomes & Standing Height
  2. Exact Closed-Form Conjugate Bayesian Gaussian Meta-Regression
  3. Four Orthogonal Axes & Bidirectional Stature Biology (Short vs. Tall)
  4. Zero Giant-Gene & Clonal Hematopoiesis False Positives
  5. Head-to-Head vs. Kosmicki et al. (Nature 2026): The Bayesian Rescue Zone
  6. Continuous AlphaMissense Rescues: Linker Histones, Casein Kinase & Proteostasis
  7. Tall-Stature Growth Brakes, Growth-Plate ECM & Somatic-vs-Germline Separation
  8. Six Physiological Axes & Exact-Universe Pathway Convergence

STRICT VOICEOVER GUARANTEES:
  - ZERO spoken alphanumeric gene or protein symbols (enforced by regex check on every line).
  - ALWAYS explicitly speaks "log-ten Bayes factor" (never bare "Bayes factor" for log10 values).
  - Renders exact gene symbols, log10(BF) equations, and live data curves visually on screen.
"""
import argparse
import asyncio
import json
import math
import os
import re
import shutil
import subprocess
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
import edge_tts
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle

plt.rcParams["mathtext.fontset"] = "cm"
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial", "Helvetica"]

REPO_DIR = "/Users/bonanza/.gemini/antigravity/scratch/height-bayesian-metaregression"
ART_DIR = "/Users/bonanza/.gemini/antigravity/brain/2469b714-7d0e-430c-8918-b79c0c957ef5"
OUT_MP4 = f"{ART_DIR}/height_bayesian_gaussian_3b1b_explainer.mp4"
SITE_MP4 = f"{REPO_DIR}/public/video/height_bayesian_gaussian_3b1b_explainer.mp4"
CHAPTERS_JSON = f"{REPO_DIR}/public/data/video_chapters.json"
PREVIEW_DIR = f"{REPO_DIR}/_vid_preview"

FPS = 24
W_PX, H_PX, DPI = 1920, 1080, 120
VOICE = "en-US-AndrewNeural"
VOICE_RATE = "+4%"

BG_DARK   = "#080c16"
BG_PANEL  = "#101727"
BG_CARD   = "#0d1424"
GRID_COL  = "#1e293b"
FG_WHITE  = "#f8fafc"
FG_MUTED  = "#94a3b8"
C_CYAN    = "#58C4DD"   # Intercept / Accent Blue
C_CORAL   = "#FC6255"   # Shortening (-) / pLoF
C_GOLD    = "#FACC15"   # AlphaMissense slope
C_PURPLE  = "#c084fc"   # Constraint / Epigenetics
C_EMERALD = "#4ADE80"   # Tall (+) / Calibration pass

# Load real analysis data once at import
with open(f"{REPO_DIR}/public/data/height_summary.json") as _f:
    SUMMARY = json.load(_f)
with open(f"{REPO_DIR}/public/data/height_discoveries.json") as _f:
    DISCOVERIES = json.load(_f)
with open(f"{REPO_DIR}/public/data/height_variant_gradients.json") as _f:
    GRADIENTS = json.load(_f)
with open(f"{REPO_DIR}/public/data/height_pathways.json") as _f:
    PATHWAYS = json.load(_f)
ALL_DF = pd.read_csv(f"{REPO_DIR}/results/height_bayesian_gaussian_af001_r005.tsv", sep="\t")


def smooth(t: float) -> float:
    x = max(0.0, min(1.0, t))
    return x * x * (3.0 - 2.0 * x)


def ramp(t: float, t0: float, t1: float) -> float:
    if t1 <= t0:
        return 1.0 if t >= t0 else 0.0
    return smooth((t - t0) / (t1 - t0))


def probe_duration(path: str) -> float:
    out = subprocess.check_output([
        "ffprobe", "-v", "error", "-show_entries", "format=duration",
        "-of", "default=noprint_wrappers=1:nokey=1", path,
    ], text=True).strip()
    return float(out)


def fmt_mmss(sec: float) -> str:
    s = int(round(sec))
    return f"{s // 60}:{s % 60:02d}"


ALLOWED_CAPS = {"AI", "DNA", "RNA", "FDA", "UK", "US", "III", "II", "IV"}


def assert_clean_narration(text: str):
    """Strictly forbid spoken alphanumeric gene symbols and bare non-log10 Bayes factor mentions."""
    # Check any token containing uppercase + digit or all-caps 3+ letters not in ALLOWED_CAPS
    tokens = re.findall(r"\b[A-Za-z0-9-]+\b", text)
    bad = []
    for tok in tokens:
        if tok in ALLOWED_CAPS:
            continue
        if re.match(r"^[A-Z][A-Z0-9-]{2,}$", tok):
            bad.append(tok)
        elif re.search(r"[A-Z]", tok) and re.search(r"[0-9]", tok):
            bad.append(tok)
    if bad:
        raise ValueError(f"Forbidden spoken symbol(s) in narration: {bad}\nText: {text}")
    if re.search(r"(?<!log-ten )(?<!log ten )Bayes factor", text, flags=re.IGNORECASE):
        raise ValueError(f"Found bare 'Bayes factor' without 'log-ten' in narration:\n{text}")


def synth_subbeat(text: str, out_wav: str, pad_after: float = 0.28) -> float:
    assert_clean_narration(text)
    if os.path.exists(out_wav) and os.path.getsize(out_wav) > 1000:
        return probe_duration(out_wav)
    tts_text = text.replace("—", ", ").replace("–", " to ")
    raw_mp3 = out_wav + ".mp3"

    async def _run():
        comm = edge_tts.Communicate(tts_text, VOICE, rate=VOICE_RATE)
        await comm.save(raw_mp3)

    last_err = None
    for attempt in range(8):
        try:
            time.sleep(0.45)
            asyncio.run(_run())
            if os.path.exists(raw_mp3) and os.path.getsize(raw_mp3) > 100:
                break
        except Exception as e:
            last_err = e
            time.sleep(1.5 + attempt * 1.2)
    else:
        raise RuntimeError(f"edge_tts failed: {last_err}")

    subprocess.check_call([
        "ffmpeg", "-y", "-i", raw_mp3,
        "-af", f"apad=pad_dur={pad_after:.2f}",
        "-ar", "48000", "-ac", "1", "-c:a", "pcm_s16le", out_wav,
    ], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    os.remove(raw_mp3)
    return probe_duration(out_wav)


# === NARRATION SCRIPT (ZERO SPOKEN GENE SYMBOLS; ALWAYS "log-ten Bayes factor") ===
SCENES = [
    {
        "id": 1,
        "title": "Beyond Discrete Masks: 826,066 Exomes & Standing Height",
        "short": "Beyond Discrete Masks",
        "beats": [
            "In November twenty twenty-six, Kosmicki, Ganel, and colleagues published a landmark standing-height exome study across more than eight hundred twenty-six thousand individuals, already conditioned on three thousand thirty-four common height variants.",
            "Standard gene-burden pipelines slice missense variation into rigid binary boxes and test more than seventy overlapping allele-frequency masks per gene—diluting smooth molecular dose-response gradients and paying a steep multiple-testing penalty.",
            "What happens when we replace rigid binary masks with an exact Bayesian Gaussian meta-regression across eleven point nine million independent protein-altering variants? We uncover forty-three new standing-height genes missed by the published exome-wide scan."
        ],
    },
    {
        "id": 2,
        "title": "Exact Closed-Form Conjugate Bayesian Gaussian Meta-Regression",
        "short": "Exact Gaussian Marginal Likelihood",
        "beats": [
            "Because rank-inverse-normal standing height is a continuous quantitative trait, every rare variant—even a single carrier out of eight hundred twenty-six thousand people—carries an exact, unbiased effect size and standard error with zero pseudocounts.",
            "Each variant is weighted by its calibrated inverse variance after removing within-gene linkage disequilibrium above zero point zero five, while modeling three continuous functional covariates: protein truncation, deep structural missense pathogenicity, and evolutionary constraint.",
            "With precision-weighted centering, the gene-level baseline intercept is strictly orthogonal to all functional slopes—yielding an exact, closed-form conjugate Gaussian marginal likelihood with zero Laplace approximation error across all nineteen thousand nine protein-coding genes."
        ],
    },
    {
        "id": 3,
        "title": "Four Orthogonal Axes & Bidirectional Stature Polarity",
        "short": "4-Axis & Bidirectional Height",
        "beats": [
            "Bayesian model averaging across all seven covariate combinations and three prior scales produces an omnibus log-ten Bayes factor alongside four exact atomic log-ten Bayes factors: baseline intercept, truncating slope, AlphaMissense slope, and constraint slope.",
            "Unlike case-control disease studies where risk moves mostly in one direction, standing height is richly bidirectional: across two hundred twenty-eight exome-wide discoveries, one hundred sixty-six genes reduce adult stature while sixty-two genes act as growth brakes whose disruption makes carriers taller.",
            "Ninety-three percent of our forty-three newly discovered genes are powered directly by continuous AlphaMissense and truncating slopes rather than flat intercepts—capturing dose-response curves that binary masks wash out."
        ],
    },
    {
        "id": 4,
        "title": "Zero Giant-Gene & Clonal Hematopoiesis False Positives",
        "short": "Calibration & Zero False Positives",
        "beats": [
            "Before trusting a single new discovery, we audit calibration on the hardest negative controls in human exome sequencing: giant coding genes carrying up to seventeen thousand eight hundred rare coding variants, plus adult-blood clonal hematopoiesis mutations.",
            "Every classic giant negative control collapses cleanly below zero in log-ten Bayes factor—while genuinely height-associated giant structural genes replicate cleanly alongside the published study.",
            "Equally vital, all three canonical blood clonal hematopoiesis controls and the excluded immunoglobulin-like paralog remain strictly negative—confirming zero gene-length inflation and zero age-related somatic confounding."
        ],
    },
    {
        "id": 5,
        "title": "Head-to-Head vs. Kosmicki et al.: The Bayesian Rescue Zone",
        "short": "The Bayesian Rescue Zone",
        "beats": [
            "Plotting the published gene-level significance horizontally against our Bayesian Gaussian log-ten Bayes factor vertically reveals crisp agreement across canonical growth-plate giants, alongside a striking rescue zone on the upper left.",
            "Forty-three genes reach a log-ten Bayes factor of at least two while missing the published exome-wide Bonferroni threshold—including twenty-three genes missed by every single one of the study's seventy-plus non-synonymous masks.",
            "At our stringent primary tier of log-ten Bayes factor three or higher, twelve new standing-height genes emerge—every single one verified by leave-one-out auditing—while ninety-eight discoveries extend beyond the two hundred seven headline published genes."
        ],
    },
    {
        "id": 6,
        "title": "Continuous AlphaMissense Rescues: Chromatin, Kinases & Proteostasis",
        "short": "AlphaMissense Dose-Response Rescues",
        "beats": [
            "Why were some of our strongest discoveries completely invisible in the published gene-burden tables? Look directly at the variant-level dose-response gradients across AlphaMissense pathogenicity strata.",
            "Our top new discovery, a linker histone governing chromatin compaction, shows benign missense variants flat at zero while thirty-six high-pathogenicity variants drop adult height by nearly four centimeters—matching its protein-truncating alleles.",
            "Even more dramatically, a casein kinase catalytic subunit, an insulin-like growth factor chromatin regulator whose mouse knockout causes severe dwarfism, and a proteasome deubiquitinase all sat near nominal noise in discrete masks—yet continuous AlphaMissense resolves razor-sharp multi-variant gradients across dozens of rare alleles."
        ],
    },
    {
        "id": 7,
        "title": "Tall-Stature Growth Brakes, Growth-Plate Matrix & Somatic Separation",
        "short": "Growth Brakes & Somatic Separation",
        "beats": [
            "On the tall-stature side, our model rescues four textbook negative-feedback growth brakes missed by the published gene-level test: the canonical transforming growth factor beta transcription factor of Marfanoid tall stature, the growth-hormone receptor feedback brake of classic mouse gigantism, an axial vertebral morphogen inhibitor, and the cyclin-dependent kinase cell-cycle brake.",
            "In the epiphyseal growth plate, we recover the chondroitin sulfate synthase that builds aggrecan's glycosaminoglycan chains, a procollagen galactosyltransferase, the Refilin partner of Filamin B, and C-type natriuretic peptide—the exact ligand of the achondroplasia drug Vosoritide.",
            "Finally, look at a remarkable DNA demethylase paralog: seven hundred forty-three adult-blood clonal hematopoiesis truncations sit completely flat at zero because blood mutations arise after skeletal fusion—yet our multi-axis model cleanly ignores them and isolates two hundred ninety-one germline damaging missense variants driving taller stature."
        ],
    },
    {
        "id": 8,
        "title": "Six Physiological Axes & Exact-Universe Pathway Convergence",
        "short": "Six Biological Axes & Portal",
        "beats": [
            "Exact-universe and variant-count-matched pathway enrichment across nineteen thousand nine genes confirms extraordinary biological specificity: over one thousand significant skeletal terms, uniting dwarfism in height-reducing genes with Marfanoid arachnodactyly in height-increasing genes.",
            "Even restricted strictly to the forty-three new genes missed by the published gene-level scan, human phenotype skeletal fusion terms remain exome-wide significant at nearly fifty-fold enrichment—organizing into six coherent endocrine, chromatin, extracellular matrix, morphogen, proteostasis, and RNA-modification axes.",
            "Explore every gene, four-axis log-ten Bayes factor meter, variant dose-response curve, and the complete technical report in our interactive web portal."
        ],
    },
]


def setup_canvas(scene_idx: int, title: str, subtitle: str, prog: float):
    fig = plt.figure(figsize=(W_PX / DPI, H_PX / DPI), dpi=DPI, facecolor=BG_DARK)
    ax_bg = fig.add_axes([0, 0, 1, 1], facecolor=BG_DARK)
    ax_bg.set_xlim(0, 16)
    ax_bg.set_ylim(0, 9)
    ax_bg.axis("off")

    # Subtle top bar & progress strip
    ax_bg.add_patch(Rectangle((0, 8.22), 16, 0.78, facecolor="#0c1322", edgecolor="none", zorder=1))
    ax_bg.plot([0, 16], [8.22, 8.22], color="#1e3a5f", lw=1.2, zorder=2)
    ax_bg.add_patch(Rectangle((0, 8.93), 16 * max(0.01, min(1.0, prog)), 0.07, facecolor=C_CYAN, edgecolor="none", zorder=3))

    ax_bg.text(0.45, 8.60, f"PART {scene_idx} / 8", fontsize=11, fontweight="bold", color=C_CYAN, va="center", zorder=4)
    ax_bg.text(1.75, 8.60, title, fontsize=15.0, fontweight="bold", color=FG_WHITE, va="center", zorder=4)
    ax_bg.text(15.55, 8.60, "Rivas Lab • Standing Height (N = 826,066)",
               fontsize=10.2, color=FG_MUTED, ha="right", va="center", zorder=4)

    # Bottom subtitle ribbon (wraps cleanly up to 3 lines so zero words are ever clipped)
    ax_bg.add_patch(Rectangle((0, 0), 16, 0.90, facecolor="#060911", edgecolor="none", zorder=10))
    ax_bg.plot([0, 16], [0.90, 0.90], color="#1e293b", lw=0.9, zorder=11)
    words = subtitle.split()
    max_chars = 124
    lines, cur = [], ""
    for w in words:
        if len(cur) + len(w) + 1 <= max_chars:
            cur = (cur + " " + w).strip()
        else:
            lines.append(cur)
            cur = w
    if cur:
        lines.append(cur)
    sub_txt = "\n".join(lines[:3])
    fs_sub = 10.6 if len(lines) >= 3 else 11.8
    ax_bg.text(8.0, 0.45, sub_txt, fontsize=fs_sub, color="#e2e8f0", ha="center", va="center", zorder=12, linespacing=1.24)
    return fig, ax_bg


def card(ax, x, y, w, h, fc=BG_CARD, ec="#1e3a5f", lw=1.3, alpha=1.0):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.06,rounding_size=0.14",
                                facecolor=fc, edgecolor=ec, linewidth=lw, alpha=alpha, zorder=2))


def draw_scene_1(fig, ax, t):
    # Left panel: Discrete masks (rigid steps) vs Right panel: Continuous Bayesian meta-regression
    a1 = ramp(t, 0.0, 0.20)
    a2 = ramp(t, 0.28, 0.55)
    a3 = ramp(t, 0.62, 0.90)

    # Top KPI strip
    kpis = [
        ("826,066", "Discovery Exomes\n(Kosmicki et al. 2026)", C_CYAN),
        ("11.92M", "LD-Pruned Coding\nVariants (|r| ≤ 0.05)", C_GOLD),
        ("19,009", "Protein-Coding Genes\n(Exact Gaussian)", C_PURPLE),
        ("43 New", "Genes Missed by\nKosmicki GENE_P", C_EMERALD),
    ]
    for i, (val, lbl, col) in enumerate(kpis):
        x0 = 0.55 + i * 3.82
        al = ramp(t, i * 0.06, i * 0.06 + 0.16)
        if al > 0.01:
            card(ax, x0, 6.72, 3.55, 1.15, fc="#0e172a", ec=col, lw=1.4, alpha=al)
            ax.text(x0 + 1.77, 7.45, val, fontsize=22, fontweight="bold", color=col, ha="center", va="center", alpha=al, zorder=4)
            ax.text(x0 + 1.77, 6.98, lbl, fontsize=9.8, color=FG_MUTED, ha="center", va="center", alpha=al, zorder=4)

    # Left subplot: Discrete binary mask paradigm
    axL = fig.add_axes([0.05, 0.17, 0.42, 0.50], facecolor=BG_PANEL)
    axR = fig.add_axes([0.53, 0.17, 0.42, 0.50], facecolor=BG_PANEL)
    rng = np.random.default_rng(42)
    x_am = np.linspace(0.05, 0.98, 70)
    y_true = -0.58 * (-np.log1p(-np.clip(x_am, 0.01, 0.96)) / 3.2)
    y_obs = y_true + rng.normal(0, 0.14, size=len(x_am))

    for ax_p, ttl, ec_col in [(axL, "Discrete Burden Masks (70+ Rigid Boxes)", C_CORAL),
                              (axR, "Exact Bayesian Gaussian Meta-Regression", C_CYAN)]:
        ax_p.tick_params(colors=FG_MUTED, labelsize=10)
        for sp in ax_p.spines.values():
            sp.set_color("#334155")
        ax_p.grid(color=GRID_COL, alpha=0.55)
        ax_p.set_xlim(0.0, 1.03)
        ax_p.set_ylim(-0.95, 0.35)
        ax_p.axhline(0, color="#475569", lw=1.0)
        ax_p.set_xlabel("Continuous AlphaMissense Pathogenicity", fontsize=11.5, color=FG_WHITE, fontweight="bold")
        ax_p.set_ylabel("Variant Height Shift (SD units)", fontsize=11.5, color=FG_WHITE, fontweight="bold")
        ax_p.set_title(ttl, fontsize=13.5, fontweight="bold", color=ec_col, pad=10)

    n_show = max(1, int(len(x_am) * ramp(t, 0.08, 0.32)))
    axL.scatter(x_am[:n_show], y_obs[:n_show], s=38, color="#64748b", alpha=0.75 * a1, zorder=3)
    if a2 > 0.01:
        axL.axvline(0.56, color=C_CORAL, ls="--", lw=2.0, alpha=a2)
        axL.add_patch(Rectangle((0.0, -0.95), 0.56, 1.30, facecolor=C_CORAL, alpha=0.07 * a2))
        axL.hlines(-0.08, 0.02, 0.56, color=C_CORAL, lw=3.0, alpha=a2, label="Flat mask average (diluted)")
        axL.hlines(-0.32, 0.56, 0.98, color=C_GOLD, lw=3.0, alpha=a2, label="Hard 5-algo cutoff (misses gradient)")
        axL.text(0.28, 0.22, "Binary cutoff discards\npathogenicity ordering", fontsize=10.5, color=C_CORAL, ha="center", fontweight="bold", alpha=a2)
        axL.legend(loc="lower left", facecolor=BG_CARD, edgecolor="#334155", labelcolor=FG_WHITE, fontsize=9.5)

    axR.scatter(x_am[:n_show], y_obs[:n_show], s=42, c=x_am[:n_show], cmap="plasma", alpha=0.88 * a1, zorder=3)
    if a3 > 0.01:
        xs_c = np.linspace(0.02, 0.98, 150)
        ys_c = -0.58 * (-np.log1p(-np.clip(xs_c, 0.01, 0.96)) / 3.2)
        k_c = max(2, int(len(xs_c) * a3))
        axR.plot(xs_c[:k_c], ys_c[:k_c], color=C_CYAN, lw=3.4, zorder=5, label=r"Smooth slope $\beta_{\mathrm{AM}}\,x_{\mathrm{AM},i}$")
        axR.fill_between(xs_c[:k_c], ys_c[:k_c] - 0.08, ys_c[:k_c] + 0.08, color=C_CYAN, alpha=0.18 * a3, zorder=4)
        axR.text(0.42, 0.20, "Continuous functional slope\n+ exact inverse-variance weights", fontsize=10.5, color=C_EMERALD, ha="center", fontweight="bold", alpha=a3)
        axR.legend(loc="lower left", facecolor=BG_CARD, edgecolor="#334155", labelcolor=FG_WHITE, fontsize=9.5)


def draw_scene_2(fig, ax, t):
    # Equation blackboard derivation of Exact Closed-Form Conjugate Bayesian Gaussian Meta-Regression
    a1 = ramp(t, 0.0, 0.22)
    a2 = ramp(t, 0.24, 0.52)
    a3 = ramp(t, 0.55, 0.88)

    # Step 1 card: Exact Unbiased Quantitative Likelihood
    card(ax, 0.55, 5.75, 14.9, 2.05, fc="#0e172a", ec=C_CYAN, lw=1.6, alpha=a1)
    ax.text(0.9, 7.42, "1. EXACT QUANTITATIVE GAUSSIAN LIKELIHOOD (ZERO PSEUDOCOUNTS, EVEN AT MAC = 1)",
            fontsize=11.5, fontweight="bold", color=C_CYAN, alpha=a1, zorder=4)
    ax.text(8.0, 6.72,
            r"$\hat{\beta}_i - \mu_{\mathrm{meta}} \;\sim\; \mathcal{N}\left(\alpha_g + \tilde{x}_{i,\mathrm{con}}\beta_{\mathrm{con}} + \tilde{x}_{i,\mathrm{AM}}\beta_{\mathrm{AM}} + \tilde{x}_{i,\mathrm{LoF}}\beta_{\mathrm{LoF}},\;\; w_i^{-1}\right), \quad w_i = \frac{1}{\lambda_{\mathrm{meta}}\,\lambda_g\,\mathrm{SE}_i^2}$",
            fontsize=15.5, color=FG_WHITE, ha="center", va="center", alpha=a1, zorder=4)
    ax.text(8.0, 6.08,
            r"Rank-INT standing height ($\sigma_Y^2 = 1.0$, conditioned on 3,034 common variants) $\;\Rightarrow\;$ singleton $\mathrm{SE}_i \approx 0.88\;\mathrm{SD}$, $\lambda_{\mathrm{meta}} = 1.061$, $\hat{\tau}_0 = 0.010\;\mathrm{SD}$",
            fontsize=11.5, color=FG_MUTED, ha="center", va="center", alpha=a1, zorder=4)

    # Step 2 card: Precision-Weighted Centering -> Exact Block-Diagonality
    if a2 > 0.01:
        card(ax, 0.55, 3.65, 7.20, 1.80, fc="#0e172a", ec=C_GOLD, lw=1.5, alpha=a2)
        ax.text(0.9, 5.12, "2. PRECISION-WEIGHTED COVARIATE CENTERING", fontsize=11.2, fontweight="bold", color=C_GOLD, alpha=a2, zorder=4)
        ax.text(4.15, 4.48, r"$\tilde{X}_g = X_g - \frac{\mathbf{w}_g^\top X_g}{\sum_i w_{g,i}} \;\;\Longrightarrow\;\; \mathbf{1}^\top \mathbf{W}_g \tilde{X}_g = \mathbf{0}$",
                fontsize=15.0, color=FG_WHITE, ha="center", va="center", alpha=a2, zorder=4)
        ax.text(4.15, 3.92, "Intercept α is 100% orthogonal to all three slopes", fontsize=10.8, color=FG_MUTED, ha="center", alpha=a2, zorder=4)

        card(ax, 8.25, 3.65, 7.20, 1.80, fc="#0e172a", ec=C_PURPLE, lw=1.5, alpha=a2)
        ax.text(8.6, 5.12, "3. THREE CONTINUOUS FUNCTIONAL AXES", fontsize=11.2, fontweight="bold", color=C_PURPLE, alpha=a2, zorder=4)
        ax.text(11.85, 4.48, r"$x_{\mathrm{con}} = -\ln(1 - p_{\mathrm{HMM}}),\quad x_{\mathrm{AM}} = -\ln(1 - p_{\mathrm{AM}}),\quad x_{\mathrm{LoF}} \in \{0,1\}$",
                fontsize=13.5, color=FG_WHITE, ha="center", va="center", alpha=a2, zorder=4)
        ax.text(11.85, 3.92, "96.6% AlphaMissense + 86.2% RGC-ME HMM + 100% canonical splice pLoFs", fontsize=10.2, color=FG_MUTED, ha="center", alpha=a2, zorder=4)

    # Step 3 card: Exact Closed-Form Conjugate Marginal Likelihood
    if a3 > 0.01:
        card(ax, 0.55, 1.25, 14.9, 2.10, fc="#0a1f1c", ec=C_EMERALD, lw=2.0, alpha=a3)
        ax.text(0.9, 3.00, "4. EXACT CLOSED-FORM CONJUGATE MARGINAL LIKELIHOOD (ZERO LAPLACE ERROR!)",
                fontsize=11.8, fontweight="bold", color=C_EMERALD, alpha=a3, zorder=4)
        ax.text(8.0, 2.25,
                r"$\log p(\mathbf{b}_g \mid M, \boldsymbol{\sigma}) - C_g \;=\; \frac{1}{2}\,\mathbf{r}^\top \mathbf{J}^{-1}\mathbf{r} \;-\; \frac{1}{2}\log\det\left(\mathbf{I}_d + \mathbf{D}_\sigma\,\mathbf{H}_{\mathrm{lik}}\,\mathbf{D}_\sigma\right)$",
                fontsize=18.0, color=FG_WHITE, ha="center", va="center", alpha=a3, zorder=4)
        ax.text(8.0, 1.56,
                r"$\mathbf{H}_{\mathrm{lik}} = X^\top \mathbf{W}_g X,\;\; \mathbf{r} = X^\top \mathbf{W}_g \mathbf{b}_g,\;\; \mathbf{J} = \mathbf{H}_{\mathrm{lik}} + \mathbf{D}_\sigma^{-2}$   •   Fits all 19,009 genes $\times$ 21 BMA models in 16 seconds!",
                fontsize=11.5, color="#a7f3d0", ha="center", va="center", alpha=a3, zorder=4)


def draw_scene_3(fig, ax, t):
    # Left: 4-Axis Atomic log10(BF) BMA schematic | Right: Real bidirectional Short vs Tall breakdown across 228 & 43 new genes
    a1 = ramp(t, 0.0, 0.25)
    a2 = ramp(t, 0.30, 0.62)
    a3 = ramp(t, 0.65, 0.92)

    card(ax, 0.45, 1.30, 5.95, 6.55, fc=BG_PANEL, ec="#1e3a5f", lw=1.4, alpha=a1)
    ax.text(3.42, 7.42, "4 Orthogonal Atomic log10(BF) Axes", fontsize=13.5, fontweight="bold", color=FG_WHITE, ha="center", alpha=a1, zorder=4)
    ax.text(3.42, 6.95, r"$\mathrm{BF}_{\mathrm{joint}} = \frac{1}{3}\left(\mathrm{BF}_{\alpha} + \mathrm{BF}_{\beta,\mathrm{BMA}} + \mathrm{BF}_{\mathrm{both}}\right)$",
            fontsize=13.2, color=C_CYAN, ha="center", alpha=a1, zorder=4)

    axes_cards = [
        ("Baseline Intercept (α)", "Uniform shift across all rare coding variants", C_CYAN, "26 total • 2 new"),
        ("Slope of pLoF (M1)", "Truncating vs. missense effect contrast", C_CORAL, "119 total • 21 new"),
        ("Slope of AlphaMissense (M2)", "Continuous structural pathogenicity gradient", C_GOLD, "82 total • 19 new"),
        ("Slope of HMM Constraint (M3)", "RGC-ME evolutionary intolerance gradient", C_PURPLE, "1 total • 1 new"),
    ]
    for i, (nm, desc, col, cnt) in enumerate(axes_cards):
        al = ramp(t, 0.06 + i * 0.07, 0.24 + i * 0.07)
        y0 = 5.65 - i * 1.32
        if al > 0.01:
            card(ax, 0.70, y0, 5.45, 1.08, fc="#0b1222", ec=col, lw=1.4, alpha=al)
            ax.text(0.92, y0 + 0.72, nm, fontsize=11.0, fontweight="bold", color=col, alpha=al, zorder=4)
            ax.text(5.98, y0 + 0.72, cnt, fontsize=9.8, fontweight="bold", color=FG_WHITE, ha="right", alpha=al, zorder=4)
            ax.text(0.92, y0 + 0.28, desc, fontsize=9.5, color=FG_MUTED, alpha=al, zorder=4)

    # Right plot: Real stacked Short (-) vs Tall (+) bars
    axR = fig.add_axes([0.52, 0.19, 0.44, 0.61], facecolor=BG_PANEL)
    axR.tick_params(colors=FG_WHITE, labelsize=10.5)
    for sp in axR.spines.values():
        sp.set_color("#334155")
    axR.grid(axis="x", color=GRID_COL, alpha=0.55)

    labels = ["pLoF Slope\n(M1)", "AlphaMissense\nSlope (M2)", "Baseline\nIntercept (α)", "Constraint\nSlope (M3)"]
    s_all = np.array([87, 56, 22, 1]) * a2
    t_all = np.array([32, 26, 4, 0]) * a2
    s_new = np.array([16, 14, 2, 1]) * a3
    t_new = np.array([5, 5, 0, 0]) * a3
    yy = np.arange(4)
    h = 0.35

    axR.barh(yy - h / 2, s_all, height=h, color=C_CORAL, alpha=0.88, label="All 228: Short (−) [166]")
    axR.barh(yy - h / 2, t_all, left=s_all, height=h, color=C_EMERALD, alpha=0.88, label="All 228: Tall (+) [62]")
    axR.barh(yy + h / 2, s_new, height=h, color="#991b1b", hatch="//", edgecolor="#fecaca", label="43 New: Short (−) [33]")
    axR.barh(yy + h / 2, t_new, left=s_new, height=h, color="#047857", hatch="//", edgecolor="#bbf7d0", label="43 New: Tall (+) [10]")

    if a2 > 0.3:
        for i, (sa, ta) in enumerate(zip([87, 56, 22, 1], [32, 26, 4, 0])):
            axR.text((sa + ta) * a2 + 2.2, yy[i] - h / 2, f"{sa+ta} ({sa}S / {ta}T)", va="center", fontsize=10, color=FG_WHITE, fontweight="bold", alpha=a2)
    if a3 > 0.3:
        for i, (sn, tn) in enumerate(zip([16, 14, 2, 1], [5, 5, 0, 0])):
            axR.text((sn + tn) * a3 + 2.2, yy[i] + h / 2, f"{sn+tn} new ({sn}S / {tn}T)", va="center", fontsize=10, color=C_CYAN, fontweight="bold", alpha=a3)

    axR.set_yticks(yy)
    axR.set_yticklabels(labels, fontsize=11, fontweight="bold", color=FG_WHITE)
    axR.invert_yaxis()
    axR.set_xlim(0, 165)
    axR.set_xlabel("Discovered Standing Height Genes (log10 BF_joint ≥ 2.0)", fontsize=11.5, color=FG_WHITE, fontweight="bold")
    axR.set_title("Bidirectional Height Architecture: 166 Short (−) vs. 62 Tall (+)\n93% of 43 New Genes Driven by pLoF & AlphaMissense Slopes",
                  fontsize=12.5, fontweight="bold", color=C_GOLD, pad=10)
    axR.legend(loc="lower right", facecolor=BG_CARD, edgecolor="#334155", labelcolor=FG_WHITE, fontsize=9.8)


def draw_scene_4(fig, ax, t):
    # Giant Coding Genes & Somatic CHIP Negative Controls Calibration Audit
    a1 = ramp(t, 0.0, 0.38)
    a2 = ramp(t, 0.42, 0.78)
    a3 = ramp(t, 0.75, 0.96)

    axP = fig.add_axes([0.16, 0.16, 0.50, 0.66], facecolor=BG_PANEL)
    axP.tick_params(colors=FG_WHITE, labelsize=10.5)
    for sp in axP.spines.values():
        sp.set_color("#334155")
    axP.grid(axis="x", color=GRID_COL, alpha=0.55)

    items = [
        ("MUC16  (Giant: 17,823 vars)", -1.68, "#64748b", a1),
        ("SYNE1  (Giant: 9,024 vars)", -1.75, "#64748b", a1),
        ("NEB  (Giant: 8,163 vars)", -1.18, "#64748b", a1),
        ("SYNE2  (Giant: 7,309 vars)", -1.53, "#64748b", a1),
        ("DNAH11  (Giant: 6,414 vars)", -1.50, "#64748b", a1),
        ("USH2A  (Giant: 6,084 vars)", -1.59, "#64748b", a1),
        ("RYR1  (Giant: 5,677 vars)", -1.58, "#64748b", a1),
        ("PCLO  (Giant: 5,344 vars)", -1.61, "#64748b", a1),
        ("RYR2  (Giant: 4,151 vars)", -1.59, "#64748b", a1),
        ("DNMT3A  (CHIP: 331 pLoFs)", -1.24, C_CORAL, a2),
        ("PPM1D  (CHIP: 90 pLoFs)", -1.27, C_CORAL, a2),
        ("ASXL1  (CHIP: 230 pLoFs)", -0.12, C_CORAL, a2),
        ("IGLL5  (SHM Excluded Audit)", -1.03, C_PURPLE, a2),
        ("TTN  (True Skeletal Muscle)", +3.04, C_EMERALD, a3),
        ("HMCN1  (True ECM Height)", +4.63, C_EMERALD, a3),
    ]
    yy = np.arange(len(items))
    vals = [v * al for _, v, _, al in items]
    cols = [c for _, _, c, _ in items]
    axP.barh(yy, vals, color=cols, height=0.68, alpha=0.90)
    axP.axvline(0.0, color=FG_WHITE, lw=1.2)
    axP.axvline(2.0, color=C_CYAN, ls="--", lw=1.6, label="Discovery cutoff (log10 BF = +2.0)")
    for i, (lbl, v, c, al) in enumerate(items):
        if al > 0.2:
            if v < 0:
                axP.text(0.10, i, f"{v:+.2f}", va="center", ha="left", fontsize=9.8, fontweight="bold", color=FG_MUTED, alpha=al)
            else:
                axP.text(v * al + 0.10, i, f"{v:+.2f}  (Kosmicki P < 1e-12)", va="center", ha="left", fontsize=9.8, fontweight="bold", color=C_EMERALD, alpha=al)

    axP.set_yticks(yy)
    axP.set_yticklabels([x[0] for x in items], fontsize=9.8, fontweight="bold", color=FG_WHITE)
    axP.invert_yaxis()
    axP.set_xlim(-2.2, 7.6)
    axP.set_xlabel(r"Omnibus $\log_{10}\mathrm{BF}_{\mathrm{joint}}$", fontsize=12, fontweight="bold", color=FG_WHITE)
    axP.set_title("Negative-Control Calibration: Zero Giant-Gene & Zero CHIP Artifacts", fontsize=13.5, fontweight="bold", color=C_EMERALD, pad=10)
    axP.legend(loc="lower right", facecolor=BG_CARD, edgecolor="#334155", labelcolor=FG_WHITE, fontsize=9.8)

    # Right summary callout cards
    card(ax, 11.15, 5.25, 4.35, 2.35, fc="#0b1c15", ec=C_EMERALD, lw=1.5, alpha=a1)
    ax.text(13.32, 7.12, "0 / 11", fontsize=30, fontweight="bold", color=C_EMERALD, ha="center", alpha=a1, zorder=4)
    ax.text(13.32, 6.42, "Giant-Gene False Positives", fontsize=12.5, fontweight="bold", color=FG_WHITE, ha="center", alpha=a1, zorder=4)
    ax.text(13.32, 5.75, "Every null giant coding gene\n(up to 17,823 variants) scores\nbelow −0.95 in log10(BF)", fontsize=10.0, color=FG_MUTED, ha="center", alpha=a1, zorder=4)

    card(ax, 11.15, 2.20, 4.35, 2.65, fc="#1e1116", ec=C_CORAL, lw=1.5, alpha=a2)
    ax.text(13.32, 4.32, "0 / 3", fontsize=30, fontweight="bold", color=C_CORAL, ha="center", alpha=a2, zorder=4)
    ax.text(13.32, 3.62, "Somatic CHIP False Positives", fontsize=12.5, fontweight="bold", color=FG_WHITE, ha="center", alpha=a2, zorder=4)
    ax.text(13.32, 2.82, "651 blood-sequencing pLoFs\nin DNMT3A, ASXL1, & PPM1D\ncollapse strictly below zero;\nIGLL5 excluded (−1.03)", fontsize=9.8, color=FG_MUTED, ha="center", alpha=a2, zorder=4)


def draw_scene_5(fig, ax, t):
    # Live Head-to-Head Scatter: Kosmicki GENE_P vs Bayesian Gaussian log10BF_joint (Discovery Boundary Zoom)
    a1 = ramp(t, 0.0, 0.25)
    a2 = ramp(t, 0.30, 0.65)
    a3 = ramp(t, 0.68, 0.95)

    axS = fig.add_axes([0.07, 0.17, 0.58, 0.65], facecolor=BG_PANEL)
    axS.tick_params(colors=FG_WHITE, labelsize=10.5)
    for sp in axS.spines.values():
        sp.set_color("#334155")
    axS.grid(color=GRID_COL, alpha=0.5)

    exome_x = -math.log10(0.05 / 19105.0)  # 5.582
    top207_x = -math.log10(SUMMARY["counts"]["kosmicki_top207_genes"] * 0 + 1.93511e-9)  # 8.713

    axS.add_patch(Rectangle((0, 2.0), exome_x, 6.5, facecolor=C_CYAN, alpha=0.11 * a2, zorder=0))
    axS.add_patch(Rectangle((exome_x, 2.0), top207_x - exome_x, 6.5, facecolor=C_GOLD, alpha=0.08 * a2, zorder=0))

    dp = ALL_DF.copy()
    dp["nlp"] = np.clip(-np.log10(np.clip(dp["kosmicki_gene_p_nonsyn"].fillna(1.0), 1e-180, 1.0)), 0, 10.6)
    dp["bf"] = np.clip(dp["log10_BF_joint"], -1.5, 8.2)
    dp = dp[dp["nlp"] <= 10.5]

    bg = dp[dp["log10_BF_joint"] < 2.0]
    axS.scatter(bg["nlp"], bg["bf"], s=10, color="#475569", alpha=0.35 * a1, linewidths=0)

    top_c = dp[(dp["log10_BF_joint"] >= 2.0) & (dp["in_kosmicki_top207"])]
    axS.scatter(top_c["nlp"], top_c["bf"], s=34, color="#94a3b8", edgecolor=FG_WHITE, lw=0.4, alpha=0.8 * a1)

    elev = dp[(dp["log10_BF_joint"] >= 2.0) & (~dp["in_kosmicki_top207"]) & (dp["in_kosmicki_genep_bonf"])]
    axS.scatter(elev["nlp"], elev["bf"], s=52 * a2, color=C_GOLD, edgecolor="#78350f", lw=0.6, alpha=0.92 * a2, zorder=4)

    new23 = dp[(dp["log10_BF_joint"] >= 2.0) & (dp["log10_BF_joint"] < 3.0) & (~dp["in_kosmicki_genep_bonf"])]
    new12 = dp[(dp["log10_BF_joint"] >= 3.0) & (~dp["in_kosmicki_genep_bonf"])]
    axS.scatter(new23["nlp"], new23["bf"], s=65 * a2, color="#38bdf8", edgecolor=FG_WHITE, lw=0.7, alpha=0.95 * a2, zorder=5)
    axS.scatter(new12["nlp"], new12["bf"], s=115 * a3, marker="D", color=C_CYAN, edgecolor=FG_WHITE, lw=1.0, alpha=a3, zorder=6)

    axS.axvline(exome_x, color=C_CYAN, ls="--", lw=1.6)
    axS.axvline(top207_x, color=C_GOLD, ls=":", lw=1.4)
    axS.axhline(2.0, color=FG_MUTED, ls=":", lw=1.0)
    axS.axhline(3.0, color=C_CYAN, ls="--", lw=1.2)

    if a3 > 0.25:
        lbls = {
            "H1-10": (-44, 14), "SMAD3": (-52, 14), "H2AC21": (-58, 6), "CHSY1": (10, -14),
            "KLHL36": (-56, 18), "CSNK2A2": (10, 8), "HP1BP3": (-20, 18), "TLK2": (-34, -12),
            "USP14": (10, 6), "COLGALT1": (-62, -10), "SOCS2": (-10, -24), "NPPC": (12, 4),
            "SPIN4": (12, 10), "ICE1": (10, 4), "SOCS5": (8, 5), "AKT1": (10, 5),
        }
        for g, (dx, dy) in lbls.items():
            rr = dp[dp["gene_name"] == g]
            if len(rr):
                r0 = rr.iloc[0]
                col = C_CYAN if not r0["in_kosmicki_genep_bonf"] else C_GOLD
                axS.annotate(g, (r0["nlp"], r0["bf"]), xytext=(dx, dy), textcoords="offset points",
                             fontsize=9.2, fontweight="bold", color=col, alpha=a3,
                             arrowprops=dict(arrowstyle="-", lw=0.6, color="#64748b", alpha=0.75 * a3))

    axS.text(exome_x + 0.12, -1.2, "Kosmicki GENE_P = 2.62e-6", fontsize=9.2, color=C_CYAN, fontweight="bold")
    axS.text(top207_x + 0.12, -1.2, "Top-207 (1.94e-9)", fontsize=9.2, color=C_GOLD, fontweight="bold")
    axS.set_xlim(-0.1, 10.4)
    axS.set_ylim(-1.5, 8.1)
    axS.set_xlabel(r"Kosmicki et al. (2026) $-\log_{10}(P_{\mathrm{GENE\_P}})$", fontsize=12, fontweight="bold", color=FG_WHITE)
    axS.set_ylabel(r"Bayesian Gaussian $\log_{10}\mathrm{BF}_{\mathrm{joint}}$", fontsize=12, fontweight="bold", color=FG_WHITE)
    axS.set_title("Bayesian Rescue Zone vs. Kosmicki, Ganel et al. (Nature 2026)", fontsize=13.8, fontweight="bold", color=C_CYAN, pad=10)

    # Right legend / tier ledger cards
    cards = [
        ("43 New Genes", "Missed by Kosmicki GENE_P\n(P ≥ 2.62×10⁻⁶, log10 BF ≥ 2.0)", C_CYAN, a2),
        ("23 Invisible Across ALL Masks", "Fail Bonferroni across every single\none of Kosmicki's 70+ masks", C_CORAL, a2),
        ("12 Primary New Hits (≥ 3.0)", "100% pass leave-one-out audit\n(all LOO-1 log10 BF ≥ +2.48)", C_EMERALD, a3),
        ("98 Beyond Top-207", "Elevates NPPC, SPIN4, AKT1,\nWNT7A, PHEX, SOCS5, KDM3B", C_GOLD, a3),
    ]
    for i, (h_txt, sub_t, col, al) in enumerate(cards):
        y0 = 6.28 - i * 1.56
        if al > 0.01:
            card(ax, 10.85, y0, 4.65, 1.32, fc="#0e172a", ec=col, lw=1.5, alpha=al)
            ax.text(11.15, y0 + 0.88, h_txt, fontsize=14.0, fontweight="bold", color=col, alpha=al, zorder=4)
            ax.text(11.15, y0 + 0.34, sub_t, fontsize=10.0, color=FG_MUTED, alpha=al, zorder=4)


def draw_scene_6(fig, ax, t):
    # 4 live dose-response gradient panels: H1-10, CSNK2A2, HP1BP3, USP14
    panels = [
        ("H1-10", "Linker Histone H1.10 • #1 New Gene", "Kosmicki P = 4.8e-6 | log10 BF = +4.97", C_CYAN, 0.05, 0.35),
        ("CSNK2A2", "Casein Kinase II α' • Okur-Chung Paralog", "Kosmicki P = 0.014! | log10 BF = +3.84", C_CORAL, 0.25, 0.55),
        ("HP1BP3", "H1 Chromatin • Mouse IGF-1 Dwarfism", "Kosmicki P = 8.6e-4 | log10 BF = +3.63", C_PURPLE, 0.45, 0.75),
        ("USP14", "26S Proteasome DUB • Wnt/axJ Growth", "Kosmicki P = 0.0105! | log10 BF = +3.22", C_GOLD, 0.62, 0.92),
    ]
    coords = [
        [0.06, 0.56, 0.41, 0.27],
        [0.54, 0.56, 0.41, 0.27],
        [0.06, 0.14, 0.41, 0.27],
        [0.54, 0.14, 0.41, 0.27],
    ]
    x_lbls = ["AM<0.34", "0.34–0.56", "0.56–0.85", "AM≥0.85", "pLoF"]
    for (g, title_s, stat_s, col, t0, t1), pos in zip(panels, coords):
        al = ramp(t, t0, t1)
        axP = fig.add_axes(pos, facecolor=BG_PANEL)
        axP.tick_params(colors=FG_WHITE, labelsize=9.5)
        for sp in axP.spines.values():
            sp.set_color("#334155")
        axP.grid(axis="y", color=GRID_COL, alpha=0.5)
        bins = GRADIENTS[g]["bins"]
        xs = np.arange(5)
        ys = np.array([b["mean_sd"] if b["mean_sd"] is not None else 0.0 for b in bins]) * al
        es = np.array([1.96 * b["se_sd"] if b["se_sd"] is not None else 0.0 for b in bins]) * al
        ns = [b["n"] for b in bins]
        bar_cols = ["#475569", "#64748b", "#38bdf8", col, "#e2e8f0"]
        axP.bar(xs, ys, yerr=es, capsize=4, color=bar_cols, edgecolor=BG_DARK, lw=0.8, alpha=0.92,
                error_kw={"ecolor": "#cbd5e1", "lw": 1.1})
        axP.axhline(0, color=FG_WHITE, lw=1.0)
        if al > 0.3:
            for xi, yi, ei, ni in zip(xs, ys, es, ns):
                yt = yi + ei + 0.03 if yi >= 0 else yi - ei - 0.04
                va = "bottom" if yi >= 0 else "top"
                axP.text(xi, yt, f"n={ni}", ha="center", va=va, fontsize=8.8, fontweight="bold", color="#e2e8f0", alpha=al)
        axP.set_xticks(xs)
        axP.set_xticklabels(x_lbls, fontsize=9.2, fontweight="bold", color=FG_WHITE)
        axP.set_ylabel("Height Shift (SD)", fontsize=9.8, fontweight="bold", color=FG_WHITE)
        axP.set_title(f"{g}: {title_s}\n{stat_s}", fontsize=10.8, fontweight="bold", color=col, pad=5)
        ylo = min(b["mean_sd"] - 1.96 * b["se_sd"] for b in bins if b["mean_sd"] is not None) - 0.18
        axP.set_ylim(min(ylo, -0.45), 0.28)


def draw_scene_7(fig, ax, t):
    # Left: Tall (+) Growth Brakes & ECM Card Grid | Right: TET2 Germline AM Tall (+) vs 743 CHIP pLoFs Null!
    a1 = ramp(t, 0.0, 0.30)
    a2 = ramp(t, 0.34, 0.64)
    a3 = ramp(t, 0.66, 0.94)

    # Left Top: Tall (+) Negative-Feedback Growth Brakes
    card(ax, 0.42, 4.78, 7.25, 3.08, fc="#091c16", ec=C_EMERALD, lw=1.6, alpha=a1)
    ax.text(0.68, 7.52, "TALL (+) NEGATIVE-FEEDBACK GROWTH BRAKES MISSED BY KOSMICKI",
            fontsize=10.3, fontweight="bold", color=C_EMERALD, alpha=a1, zorder=4)
    brakes = [
        ("SMAD3", "+4.26", "+4.2 cm LoF", "Loeys-Dietz type 3 TGF-β tall stature"),
        ("SOCS2", "+2.06", "+6.4 cm LoF", "GHR/STAT5B mouse gigantism brake"),
        ("GDF11", "+2.23", "+6.9 cm LoF", "Axial vertebral TGF-β brake"),
        ("CDKN1B", "+2.11", "+5.5 cm LoF", "p27Kip1 cell-cycle brake (MEN4)"),
    ]
    for i, (g, bf, eff, desc) in enumerate(brakes):
        y0 = 6.95 - i * 0.56
        ax.text(0.72, y0, g, fontsize=11.0, fontweight="bold", color=C_EMERALD, alpha=a1, zorder=4)
        ax.text(1.88, y0, f"log10 BF {bf}", fontsize=9.8, fontweight="bold", color=FG_WHITE, alpha=a1, zorder=4)
        ax.text(3.32, y0, eff, fontsize=9.8, fontweight="bold", color=C_GOLD, alpha=a1, zorder=4)
        ax.text(4.56, y0, desc, fontsize=9.0, color=FG_MUTED, alpha=a1, zorder=4)

    # Left Bottom: Growth-Plate ECM & Therapeutic Axis
    card(ax, 0.42, 1.25, 7.25, 3.15, fc="#13162a", ec=C_CYAN, lw=1.6, alpha=a2)
    ax.text(0.68, 4.08, "GROWTH-PLATE ECM, CHONDROCYTE & THERAPEUTIC AXIS",
            fontsize=10.3, fontweight="bold", color=C_CYAN, alpha=a2, zorder=4)
    ecms = [
        ("CHSY1", "+3.96", "−4.9 cm LoF", "Temtamy syndrome; ACAN CS chains"),
        ("COLGALT1", "+3.28", "+1.4 cm LoF", "Procollagen ER galactosyltransferase"),
        ("RFLNA", "+2.85", "−4.4 cm LoF", "Filamin-B chondrocyte partner"),
        ("NPPC*", "+4.27", "−3.9 cm AM", "CNP ligand of NPR2 / Vosoritide"),
    ]
    for i, (g, bf, eff, desc) in enumerate(ecms):
        y0 = 3.52 - i * 0.56
        ax.text(0.72, y0, g, fontsize=11.0, fontweight="bold", color=C_CYAN, alpha=a2, zorder=4)
        ax.text(1.88, y0, f"log10 BF {bf}", fontsize=9.8, fontweight="bold", color=FG_WHITE, alpha=a2, zorder=4)
        ax.text(3.32, y0, eff, fontsize=9.8, fontweight="bold", color=C_CORAL if "−" in eff else C_EMERALD, alpha=a2, zorder=4)
        ax.text(4.56, y0, desc, fontsize=9.0, color=FG_MUTED, alpha=a2, zorder=4)

    # Right Big Spotlight Plot: TET2 Germline AM Tall (+) vs 743 Somatic CHIP pLoFs Null!
    axT = fig.add_axes([0.56, 0.17, 0.40, 0.64], facecolor=BG_PANEL)
    axT.tick_params(colors=FG_WHITE, labelsize=10)
    for sp in axT.spines.values():
        sp.set_color("#334155")
    axT.grid(axis="y", color=GRID_COL, alpha=0.55)
    bins = GRADIENTS["TET2"]["bins"]
    xs = np.arange(5)
    ys = np.array([b["mean_sd"] for b in bins]) * a3
    es = np.array([1.96 * b["se_sd"] for b in bins]) * a3
    ns = [b["n"] for b in bins]
    bar_cols = ["#475569", "#64748b", "#38bdf8", C_EMERALD, "#334155"]
    axT.bar(xs, ys, yerr=es, capsize=5, color=bar_cols, edgecolor=FG_WHITE, lw=0.8, alpha=0.92,
            error_kw={"ecolor": "#cbd5e1", "lw": 1.2})
    axT.axhline(0, color=FG_WHITE, lw=1.1)
    if a3 > 0.35:
        for xi, yi, ei, ni in zip(xs, ys, es, ns):
            axT.text(xi, yi + ei + 0.014, f"n={ni}", ha="center", va="bottom", fontsize=9.5, fontweight="bold", color=FG_WHITE, alpha=a3)
        axT.annotate("743 adult-blood somatic\nCHIP pLoFs = NULL!\n(log10 BF_M1 = −1.24)",
                     xy=(4.0, ys[4] + es[4] + 0.015), xytext=(2.05, 0.245),
                     fontsize=9.8, fontweight="bold", color="#fecaca", alpha=a3,
                     arrowprops=dict(arrowstyle="->", color=C_CORAL, lw=1.6),
                     bbox=dict(boxstyle="round,pad=0.35", facecolor="#3b0d14", edgecolor=C_CORAL, lw=1.3))
        axT.annotate("291 germline AM ≥ 0.85\nTall (+) mirroring TET1!\n(log10 BF_M2 = +3.24)",
                     xy=(3.0, ys[3] + 0.01), xytext=(0.15, 0.235),
                     fontsize=9.8, fontweight="bold", color="#bbf7d0", alpha=a3,
                     arrowprops=dict(arrowstyle="->", color=C_EMERALD, lw=1.6),
                     bbox=dict(boxstyle="round,pad=0.35", facecolor="#09291e", edgecolor=C_EMERALD, lw=1.3))

    axT.set_xticks(xs)
    axT.set_xticklabels(["AM<0.34", "0.34–0.56", "0.56–0.85", "AM≥0.85", "pLoF\n(CHIP)"], fontsize=9.8, fontweight="bold", color=FG_WHITE)
    axT.set_ylabel("Mean Height Shift (SD units; 1 SD ≈ 8 cm)", fontsize=10.8, fontweight="bold", color=FG_WHITE)
    axT.set_title("TET2: Automatic Somatic CHIP vs. Germline Separation\nKosmicki GENE_P = 1.12e-3 → Rescued by AlphaMissense Slope",
                  fontsize=11.8, fontweight="bold", color=C_GOLD, pad=10)
    axT.set_ylim(-0.08, 0.34)


def draw_scene_8(fig, ax, t):
    # Left: Exact-universe pathway enrichment | Right: 6 Physiological Axes + Portal Banner
    a1 = ramp(t, 0.0, 0.32)
    a2 = ramp(t, 0.35, 0.70)
    a3 = ramp(t, 0.72, 0.96)

    axE = fig.add_axes([0.23, 0.25, 0.32, 0.56], facecolor=BG_PANEL)
    axE.tick_params(colors=FG_WHITE, labelsize=9.8)
    for sp in axE.spines.values():
        sp.set_color("#334155")
    axE.grid(axis="x", color=GRID_COL, alpha=0.55)

    pw_items = [
        ("DisGeNET: Body Height (All 228)", 21.76, "FE 10.6x (vc 8.2x)", C_CYAN),
        ("DisGeNET: Dwarfism (Short 166)", 14.42, "FE 11.1x (vc 9.3x)", C_CORAL),
        ("Reactome: ECM Organization", 10.68, "FE 7.2x (vc 4.7x)", C_PURPLE),
        ("GO BP: Skeletal Development", 10.12, "FE 10.8x (vc 9.8x)", C_CYAN),
        ("GO BP: Collagen Fibrils", 6.84, "FE 19.8x (vc 11.7x)", C_GOLD),
        ("WP: Endochondral Ossification", 5.91, "FE 13.4x (vc 13.0x)", C_CYAN),
        ("HPO: Arachnodactyly (Tall 62)", 2.77, "FE 27.9x (vc 21.0x)", C_EMERALD),
        ("GO BP: SMAD Signaling (New 98)", 1.62, "FE 19.0x (vc 18.5x)", C_EMERALD),
        ("HPO: Tarsal Synostosis (New 43!)", 1.60, "FE 47.4x (vc 49.5x)", C_GOLD),
    ]
    yy = np.arange(len(pw_items))
    vals = [v * a1 for _, v, _, _ in pw_items]
    cols = [c for _, _, _, c in pw_items]
    axE.barh(yy, vals, color=cols, height=0.66, alpha=0.90)
    axE.axvline(-math.log10(0.05), color=FG_WHITE, ls="--", lw=1.1)
    if a1 > 0.3:
        for i, (_, v, tag, _) in enumerate(pw_items):
            axE.text(v * a1 + 0.4, i, tag, va="center", fontsize=8.8, fontweight="bold", color=FG_WHITE, alpha=a1)
    axE.set_yticks(yy)
    axE.set_yticklabels([x[0] for x in pw_items], fontsize=9.2, fontweight="bold", color=FG_WHITE)
    axE.invert_yaxis()
    axE.set_xlim(0, 32.5)
    axE.set_xlabel(r"$-\log_{10}(\mathrm{BH\ FDR}\ q)$  [Exact Universe $M=19{,}009$]", fontsize=10.2, fontweight="bold", color=FG_WHITE)
    axE.set_title("Exact-Universe & Variant-Count-Matched Enrichment", fontsize=11.8, fontweight="bold", color=C_CYAN, pad=8)

    # Right: 6 Physiological Axes Cards
    mods = [
        ("1. Endocrine GH/TGF-β/CNP", "SMAD3, SOCS2, GDF11, CDKN1B, NPPC, GAB1", C_EMERALD),
        ("2. Linker Histone & Chromatin", "H1-10, HP1BP3, TLK2, H2AC21, SETDB1, KMT2A, TET2", C_CYAN),
        ("3. Growth-Plate ECM & Collagen", "CHSY1, COLGALT1, MMP14, RFLNA, PHEX", C_GOLD),
        ("4. Wnt / β-Catenin & CK2", "CSNK2A2, BCL9L, WNT7A", C_PURPLE),
        ("5. Ubiquitin-Proteasome", "KLHL36, USP51, USP14, ZYG11B, UBE2Z", C_CORAL),
        ("6. RNA Epitranscriptomics", "ALKBH5, PUS7, MEX3B", "#f472b6"),
    ]
    ax.text(12.35, 7.62, "Six Newly Expanded Skeletal & Growth Axes", fontsize=13.0, fontweight="bold", color=FG_WHITE, ha="center", alpha=a2, zorder=4)
    for i, (m_t, m_g, col) in enumerate(mods):
        al = ramp(t, 0.30 + i * 0.06, 0.46 + i * 0.06)
        y0 = 6.52 - i * 0.85
        if al > 0.01:
            card(ax, 9.25, y0, 6.25, 0.72, fc="#0e172a", ec=col, lw=1.3, alpha=al)
            ax.text(9.48, y0 + 0.45, m_t, fontsize=10.5, fontweight="bold", color=col, alpha=al, zorder=4)
            ax.text(9.48, y0 + 0.14, m_g, fontsize=9.2, color="#e2e8f0", alpha=al, zorder=4)

    # Bottom portal callout
    if a3 > 0.01:
        card(ax, 0.50, 1.00, 15.0, 0.56, fc="#0b2239", ec=C_CYAN, lw=1.6, alpha=a3)
        ax.text(8.0, 1.28,
                "Interactive Portal & Technical Report:  https://marivascruz.github.io/height-bayesian-metaregression/",
                fontsize=12.2, fontweight="bold", color=C_CYAN, ha="center", va="center", alpha=a3, zorder=4)


SCENE_FUNCS = {
    1: draw_scene_1,
    2: draw_scene_2,
    3: draw_scene_3,
    4: draw_scene_4,
    5: draw_scene_5,
    6: draw_scene_6,
    7: draw_scene_7,
    8: draw_scene_8,
}


def render_frame_task(args):
    scene_id, title, subtitle, t_scene, prog_global, out_png = args
    fig, ax = setup_canvas(scene_id, title, subtitle, prog_global)
    SCENE_FUNCS[scene_id](fig, ax, t_scene)
    fig.savefig(out_png, dpi=DPI, facecolor=BG_DARK)
    plt.close(fig)
    return out_png


def run_preview():
    os.makedirs(PREVIEW_DIR, exist_ok=True)
    for sc in SCENES:
        for b in sc["beats"]:
            assert_clean_narration(b)
    print("Narration regex check PASSED (0 forbidden gene symbols, 100% explicit log-ten Bayes factor)!", flush=True)
    tasks = []
    for i, sc in enumerate(SCENES):
        out_png = os.path.join(PREVIEW_DIR, f"scene_{sc['id']:02d}_preview.png")
        tasks.append((sc["id"], sc["title"], sc["beats"][-1], 0.92, (i + 0.8) / len(SCENES), out_png))
    with ProcessPoolExecutor(max_workers=8) as ex:
        list(ex.map(render_frame_task, tasks))
    print(f"Rendered 8 scene preview frames to {PREVIEW_DIR}/", flush=True)


def run_full_render():
    t0 = time.time()
    for sc in SCENES:
        for b in sc["beats"]:
            assert_clean_narration(b)
    print("[1/4] Narration audit PASSED! Synthesizing neural voiceover (en-US-AndrewNeural)...", flush=True)

    work_dir = tempfile.mkdtemp(prefix="height_3b1b_")
    frames_dir = os.path.join(work_dir, "frames")
    audio_dir = os.path.join(work_dir, "audio")
    os.makedirs(frames_dir, exist_ok=True)
    os.makedirs(audio_dir, exist_ok=True)

    try:
        beat_entries = []
        chapters = []
        cursor = 0.0
        for sc in SCENES:
            sc_start = cursor
            sc_beats = []
            for bi, txt in enumerate(sc["beats"]):
                wav = os.path.join(audio_dir, f"s{sc['id']:02d}_b{bi:02d}.wav")
                dur = synth_subbeat(txt, wav, pad_after=0.35 if bi == len(sc["beats"]) - 1 else 0.25)
                sc_beats.append({"wav": wav, "text": txt, "dur": dur, "start": cursor})
                cursor += dur
            sc_dur = cursor - sc_start
            chapters.append({
                "id": sc["id"],
                "title": sc["title"],
                "short": sc["short"],
                "start": round(sc_start, 2),
                "duration": round(sc_dur, 2),
                "timestamp": fmt_mmss(sc_start),
            })
            beat_entries.append((sc, sc_start, sc_dur, sc_beats))
            print(f"      Scene {sc['id']}: {sc['short']:32s} {fmt_mmss(sc_start)} -> {fmt_mmss(cursor)} ({sc_dur:.1f}s)", flush=True)

        total_dur = cursor
        print(f"      Total audio duration: {fmt_mmss(total_dur)} ({total_dur:.2f}s) in {time.time()-t0:.1f}s", flush=True)

        # Concatenate all WAVs seamlessly
        concat_txt = os.path.join(audio_dir, "concat.txt")
        with open(concat_txt, "w") as cf:
            for _, _, _, sbs in beat_entries:
                for b in sbs:
                    cf.write(f"file '{b['wav']}'\n")
        full_wav = os.path.join(audio_dir, "full_narration.wav")
        subprocess.check_call([
            "ffmpeg", "-y", "-f", "concat", "-safe", "0", "-i", concat_txt,
            "-af", "loudnorm=I=-16:TP=-1.5:LRA=11",
            "-ar", "48000", "-ac", "1", "-c:a", "pcm_s16le", full_wav,
        ], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

        # Build frame task schedule
        print("[2/4] Scheduling 1080p @ 24 fps animation frames...", flush=True)
        tasks = []
        n_frames = int(round(total_dur * FPS))
        for fi in range(n_frames):
            t_abs = fi / float(FPS)
            # Locate active scene and beat
            chosen = beat_entries[-1]
            for entry in beat_entries:
                if t_abs < entry[1] + entry[2]:
                    chosen = entry
                    break
            sc, sc_start, sc_dur, sbs = chosen
            t_scene = max(0.0, min(1.0, (t_abs - sc_start) / max(sc_dur, 1e-6)))
            sub_txt = sbs[-1]["text"]
            for b in sbs:
                if t_abs < b["start"] + b["dur"]:
                    sub_txt = b["text"]
                    break
            out_png = os.path.join(frames_dir, f"frame_{fi:06d}.png")
            tasks.append((sc["id"], sc["title"], sub_txt, t_scene, t_abs / max(total_dur, 1e-6), out_png))

        print(f"[3/4] Rendering {len(tasks):,} frames across 8 CPU cores...", flush=True)
        t_r = time.time()
        with ProcessPoolExecutor(max_workers=8) as ex:
            for done_i, _ in enumerate(ex.map(render_frame_task, tasks, chunksize=16), 1):
                if done_i % 600 == 0 or done_i == len(tasks):
                    print(f"      Rendered {done_i:,}/{len(tasks):,} frames ({time.time()-t_r:.1f}s)", flush=True)

        print("[4/4] Encoding 1080p H.264 + AAC MP4...", flush=True)
        os.makedirs(os.path.dirname(SITE_MP4), exist_ok=True)
        subprocess.check_call([
            "ffmpeg", "-y",
            "-framerate", str(FPS),
            "-i", os.path.join(frames_dir, "frame_%06d.png"),
            "-i", full_wav,
            "-c:v", "libx264", "-preset", "medium", "-crf", "20", "-pix_fmt", "yuv420p",
            "-c:a", "aac", "-b:a", "192k", "-movflags", "+faststart", "-shortest",
            SITE_MP4,
        ], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        shutil.copy2(SITE_MP4, OUT_MP4)
        with open(CHAPTERS_JSON, "w") as f:
            json.dump({"total_duration": round(total_dur, 2), "total_mmss": fmt_mmss(total_dur), "chapters": chapters}, f, indent=2)

        sz_mb = os.path.getsize(SITE_MP4) / (1024 * 1024)
        print(f"DONE! Video saved ({sz_mb:.1f} MB, {fmt_mmss(total_dur)}) -> {SITE_MP4} & {OUT_MP4} in {time.time()-t0:.1f}s", flush=True)
    finally:
        shutil.rmtree(work_dir, ignore_errors=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--preview", action="store_true")
    ap.add_argument("--render", action="store_true")
    args = ap.parse_args()
    if args.preview:
        run_preview()
    if args.render:
        run_full_render()
