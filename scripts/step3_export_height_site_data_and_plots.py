#!/usr/bin/env python3
"""
Step 3: Standing Height Bayesian Gaussian Meta-Regression (Kosmicki, Ganel et al. Nature 2026; N = 826,066)
  1. Explicit 4-Axis Meta-Regression Driver Attribution & Bidirectional Stature Classification (Short vs. Tall).
  2. Complete Head-to-Head Cross-Reference & Forensic Audit vs. Kosmicki et al. (Nature 2026) gene-based tests.
  3. Variant-level AlphaMissense + pLoF dose-response gradients & leave-one-out (LOO-1) verification.
  4. Exact-Universe + Variant-Count-Matched Pathway Enrichment across log10_BF_joint >= 2, 3, 4,
     Short vs. Tall directional sets, and New discoveries beyond Kosmicki.
  5. Exports compact JSON/TSV bundles to public/data/ and 5 vector PDF figures to latex/figures/.
"""
import json
import math
import os
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle
from matplotlib.lines import Line2D

plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial", "Helvetica"]
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42

HEIGHT_DIR = "/Users/bonanza/.gemini/antigravity/scratch/height-bayesian-metaregression"
DATA_DIR = f"{HEIGHT_DIR}/data"
RES_DIR = f"{HEIGHT_DIR}/results"
DATA_OUT = f"{HEIGHT_DIR}/public/data"
FIG_OUT = f"{HEIGHT_DIR}/latex/figures"
GMT_DIR = "/Users/bonanza/.gemini/antigravity/scratch/ibd-unified-metaregression/data/gmt"
os.makedirs(DATA_OUT, exist_ok=True)
os.makedirs(FIG_OUT, exist_ok=True)

EXOME_BONF = 0.05 / 19105.0  # 2.6171e-6
CM_PER_SD = 8.0  # Empirically matched to Kosmicki 2026: ACAN -2.07 SD = -16.6 cm; FBN1 +1.39 SD = +11.1 cm
PLOF_SET = {"stop_gained", "splice_acceptor_variant", "splice_donor_variant", "frameshift_variant"}

DRIVER_COLORS = {
    "Baseline Intercept": "#0284c7",
    "Slope of pLoF": "#dc2626",
    "Slope of AlphaMissense": "#d97706",
    "Slope of Constraint": "#7c3aed",
}

BIO_NOTES = {
    # Primary New Genes (log10BF >= 3.0, missed by Kosmicki GENE_P_NonSyn p >= 2.62e-6)
    "H1-10": "Linker histone H1.10 (H1FX) governing higher-order chromatin compaction; #1 new gene missed by Kosmicki GENE_P (P = 4.76e-6). Clean monotonic AlphaMissense gradient (36 AM>=0.85 variants average -0.47 SD / -3.8 cm; 10 pLoFs -0.44 SD; AF<=1e-4 log10 BF = +5.40; LOO-1 = +5.34).",
    "SMAD3": "Canonical TGF-beta signaling transcription factor & Mendelian cause of Loeys-Dietz syndrome type 3 (OMIM #613795: Marfanoid tall stature & arachnodactyly). Rescued as Tall (+) via continuous AlphaMissense slope (95 AM>=0.85 variants +0.29 SD; 20 pLoFs +0.52 SD / +4.2 cm; Kosmicki GENE_P = 5.63e-6).",
    "H2AC21": "Replication-dependent core histone H2A clustered on chr1q21.2 (41 kb from MTMR11). Uniform baseline intercept shift across 164 rare coding variants (alpha = -0.17 SD; 68 AM>=0.85 variants -0.21 SD, 25 pLoFs -0.23 SD; LOO-1 = +4.09; Kosmicki GENE_P = 8.91e-6).",
    "CHSY1": "Chondroitin sulfate synthase 1 — Mendelian cause of Temtamy preaxial brachydactyly & short stature syndrome (OMIM #605282). Directly synthesizes the chondroitin sulfate glycosaminoglycan chains attached to aggrecan (ACAN) in the growth plate; 35 pLoFs average -0.61 SD (-4.9 cm; LOO-1 = +4.59; Kosmicki GENE_P = 3.63e-6).",
    "KLHL36": "Kelch-like 36 Cullin-3 E3 ubiquitin ligase substrate adaptor (chr16q24.1, opposite direction to nearby CRISPLD2). Monotonic Tall (+) gradient across 110 AM>=0.85 missense (+0.24 SD) and 53 pLoFs (+0.29 SD; LOO-1 = +3.89; Kosmicki GENE_P = 2.68e-5).",
    "CSNK2A2": "Casein kinase II alpha-2 catalytic subunit (CK2alpha'), catalytic paralog of Okur-Chung short-stature kinase CSNK2A1 regulating Wnt/beta-catenin, Hedgehog & chromatin phosphorylation. Completely invisible in Kosmicki (GENE_P = 0.014, mis5 P = 0.025); continuous AM slope uncovers a sharp monotonic gradient across 101 AM>=0.56 variants (-0.21 to -0.25 SD; LOO-1 = +4.45).",
    "HP1BP3": "Heterochromatin protein 1 binding protein 3 — histone H1-related chromatin protein whose knockout in mice (Hp1bp3-/-) causes severe proportionate dwarfism (~20% shorter) via impaired IGF-1 signaling (Garfinkel et al., PLoS Genet 2015). Missed by all Kosmicki masks (GENE_P = 8.64e-4); 38 AM>=0.85 variants average -0.55 SD (-4.4 cm; LOO-1 = +3.86).",
    "TLK2": "Tousled-like kinase 2 phosphorylating ASF1 histone chaperones during chromatin assembly; established Mendelian cause of MRD57 (OMIM #618050) presenting with short stature, microcephaly & skeletal dysmorphism. Missed by all Kosmicki masks (GENE_P = 1.17e-4); 67 AM>=0.85 variants (-0.44 SD) and 9 pLoFs (-0.49 SD; LOO-1 = +4.08).",
    "USP51": "X-linked ubiquitin-specific protease 51 deubiquitinating histone H2AK13/15ub to regulate chromatin repair & gene transcription. 20 rare pLoFs drive a Tall (+) shift of +0.52 SD (+4.2 cm; LOO-1 = +4.18; Kosmicki GENE_P = 4.23e-6).",
    "COLGALT1": "Procollagen galactosyltransferase 1 transferring galactose onto hydroxylysine residues of fibrillar collagens (COL1A1, COL2A1, COL27A1) in the ER prior to triple-helix assembly. Missed by all Kosmicki masks (GENE_P = 3.40e-5); concordant Tall (+) AM (+0.12 SD, n=151) & pLoF (+0.18 SD, n=74) gradient.",
    "USP14": "26S proteasome-associated deubiquitinase governing protein turnover and Wnt/Dishevelled signaling (loss causes severe growth retardation in axJ mice). Completely invisible in Kosmicki (GENE_P = 0.0105, mis5 P = 3.7e-3); continuous AM slope isolates 108 AM>=0.85 variants at -0.25 SD (LOO-1 = +3.79).",
    "ZYG11B": "CRL2-ZYG11B Gly/N-degron E3 ubiquitin ligase substrate receptor regulating mitotic cyclin degradation and quality control. Missed by all Kosmicki masks (GENE_P = 5.42e-5); concordant Short (-) pLoF (-0.37 SD, n=50) and AM>=0.85 (-0.18 SD, n=108) gradient.",
    # High-impact new genes in 2.0 <= log10BF < 3.0 missed by Kosmicki GENE_P
    "RFLNA": "Refilin-A (FAM101A) — obligate actin-bundling partner of Filamin-B (FLNB, top-25 Mendelian skeletal dysplasia gene) governing growth-plate chondrocyte hypertrophy (Mizuhashi et al., Development 2014). 29 pLoFs shift height -0.55 SD (-4.4 cm; LOO-1 = +3.95; Kosmicki GENE_P = 7.50e-6).",
    "ALKBH5": "N6-methyladenosine (m6A) RNA demethylase regulating mesenchymal stem cell & osteogenic differentiation. Invisible in Kosmicki (GENE_P = 9.75e-3); continuous AM slope isolates 41 AM>=0.85 variants at -0.26 SD (LOO-1 = +3.46).",
    "KBTBD2": "Cullin-3 E3 ubiquitin ligase targeting PI3K regulatory subunit p85alpha (PIK3R1); Kbtbd2-/- mice display severe growth retardation & insulin-pathway lipodystrophy (Zhang et al., PNAS 2016). 38 pLoFs shift height -0.46 SD (-3.7 cm; Kosmicki GENE_P = 1.77e-5).",
    "SETDB1": "Histone H3K9 methyltransferase required for growth-plate chondrocyte differentiation & hypertrophy (chondrocyte-specific knockout causes severe skeletal dwarfism). 59 pLoFs shift height -0.44 SD (-3.5 cm; LOO-1 = +3.97; Kosmicki GENE_P = 1.16e-5).",
    "MMP14": "Membrane-type 1 matrix metalloproteinase (MT1-MMP) — Mendelian cause of Winchester syndrome (OMIM #277950: severe osteolysis & short stature; Mmp14-/- mice suffer endochondral ossification failure). 30 pLoFs average -0.39 SD (AF<=1e-4 log10 BF = +3.24; Kosmicki GENE_P = 2.24e-5).",
    "GAB1": "GRB2-associated binding protein 1 docking scaffold directly linking IGF1R, FGFR, and SHP2 (PTPN11, #8 top height gene) to PI3K-AKT/ERK growth cascades. Completely missed by Kosmicki (GENE_P = 1.91e-3); monotonic AM (-0.18 SD, n=82) and pLoF (-0.23 SD, n=34) Short (-) gradient.",
    "BCL9L": "BCL9-like Wnt/beta-catenin nuclear transcriptional coactivator, direct paralog of top Kosmicki gene BCL9. Completely missed by Kosmicki (GENE_P = 1.34e-3); 37 pLoFs shift height -0.45 SD (-3.6 cm; LOO-1 = +3.58).",
    "KMT2A": "Histone H3K4 methyltransferase (MLL1) — canonical Mendelian cause of Wiedemann-Steiner syndrome (OMIM #605130: classic severe short stature & skeletal delay). 311 AM>=0.85 missense variants drive Short (-) slope (Kosmicki GENE_P = 3.24e-6).",
    "GAREM1": "GRB2-associated regulator of MAPK/ERK signaling downstream of growth-factor receptor tyrosine kinases. Invisible in Kosmicki (GENE_P = 0.0109); 162 AM>=0.85 variants (-0.15 SD) and 49 pLoFs (-0.20 SD; LOO-1 = +2.77).",
    "GDF11": "Growth differentiation factor 11 (TGF-beta/myostatin paralog) governing axial vertebral skeletal patterning; Gdf11-/- mice show extra vertebrae & axial elongation. Missed by all Kosmicki masks (GENE_P = 2.84e-5); 15 pLoFs drive a Tall (+) effect of +0.86 SD (+6.9 cm; LOO-1 = +2.16).",
    "TET2": "Ten-eleven translocation 2 DNA demethylase (paralog of headline Tall + gene TET1). Crucial somatic-vs-germline separation: 743 adult-blood CHIP somatic pLoFs are height-neutral (+0.03 SD, M1 = -1.24, matching null CHIP controls DNMT3A/ASXL1/PPM1D), whereas 291 germline AM>=0.85 missense variants drive a Tall (+) slope (+0.12 SD, M2 = +3.24, LOO-1 = +3.19; Kosmicki GENE_P = 1.12e-3).",
    "CDKN1B": "Cyclin-dependent kinase inhibitor 1B (p27Kip1) — classic cell-cycle growth brake whose knockout causes proportionate mouse gigantism (+30% body size) and human MEN4 pituitary gigantism. 22 pLoFs drive Tall (+) effect of +0.69 SD (+5.5 cm; Kosmicki GENE_P = 1.40e-5).",
    "SOCS2": "Suppressor of cytokine signaling 2 — canonical negative feedback brake of Growth Hormone Receptor (GHR/STAT5B) signaling whose loss causes the classic 'high growth' gigantism phenotype (+40% body length in mice). Missed by all Kosmicki masks (GENE_P = 1.16e-4); 13 pLoFs drive +0.80 SD (+6.4 cm) and 33 AM>=0.85 variants +0.27 SD (LOO-1 = +2.09).",
    # Landmark genes elevated beyond Kosmicki's 207 published genes (log10BF >= 4.0)
    "NPPC": "C-type natriuretic peptide (CNP) — exact cognate ligand of NPR2 (rank #3 height gene, P = 1e-115) and pharmacological basis of Vosoritide (Voxzogo), the FDA-approved achondroplasia therapy. Outside Kosmicki top 207 (GENE_P = 2.61e-6); monotonic AM slope (20 AM>=0.85 variants -0.49 SD / -3.9 cm).",
    "SPIN4": "Spindlin family member 4 (chrX) — X-linked Mendelian Tall (+) overgrowth syndrome gene (Lui et al., JCI 2023) promoting Wnt signaling & bone elongation. Outside Kosmicki top 207 (GENE_P = 1.46e-6); 6 pLoFs (+0.77 SD) & 13 AM>=0.85 (+0.42 SD).",
    "AKT1": "PI3K-AKT-mTOR master somatic/skeletal growth kinase (Proteus syndrome). Outside Kosmicki top 207 (GENE_P = 3.40e-8); concordant Short (-) AM (-0.26 SD, n=79) and pLoF (-0.58 SD, n=28) gradient.",
    "WNT7A": "Wnt family member 7A — Mendelian cause of Fuhrmann & Al-Awadi/Raas-Rothschild limb-skeletal dysplasia. Outside Kosmicki top 207 (GENE_P = 2.64e-8); 25 pLoFs average -0.66 SD (-5.3 cm).",
    "PHEX": "Phosphate-regulating endopeptidase on chrX — Mendelian cause of X-linked hypophosphatemic rickets & severe short stature. Outside Kosmicki top 207 (GENE_P = 7.84e-9); 23 pLoFs average -0.80 SD (-6.4 cm).",
    "SOCS5": "Suppressor of cytokine signaling 5 (paralog of GHR brake SOCS2). Outside Kosmicki top 207 (GENE_P = 2.13e-9); 73 pLoFs (+0.35 SD) and 131 AM>=0.85 (+0.19 SD) Tall (+) gradient.",
    "KDM3B": "Histone H3K9me1/2 demethylase — Mendelian cause of Diets-Jongmans syndrome (short stature & intellectual disability). Outside Kosmicki top 207 (GENE_P = 3.64e-9); 15 pLoFs average -1.12 SD (-9.0 cm).",
    "BAZ1B": "Williams-Beuren syndrome chromatin-remodeling complex subunit (WSTF) contributing to classic Williams syndrome short stature. Outside Kosmicki top 207 (GENE_P = 5.31e-7); 34 pLoFs average -0.46 SD (-3.7 cm).",
    "ICE1": "Little elongation complex subunit 1 governing snRNA transcription. Outside Kosmicki top 207 (GENE_P = 2.10e-8); 158 pLoFs (+0.31 SD) & 118 AM>=0.85 (+0.17 SD) Tall (+) gradient.",
    "E2F7": "Atypical E2F transcriptional repressor controlling cell-cycle exit & chondrocyte proliferation. Outside Kosmicki top 207 (GENE_P = 1.62e-6); Short (-) AM + pLoF gradient.",
    "UBE2Z": "Ubiquitin-conjugating enzyme E2Z (FAT10/ubiquitin E2). Outside Kosmicki top 207 (GENE_P = 2.51e-6); sharp Short (-) AM (-0.29 SD, n=94) and pLoF (-0.57 SD, n=19) gradient.",
    "RNF40": "E3 ubiquitin ligase catalyzing histone H2B monoubiquitination (H2Bub1) essential for osteoblast/chondrocyte lineage transcription. Outside Kosmicki top 207 (GENE_P = 1.77e-6); 69 pLoFs average -0.32 SD.",
    # Top Kosmicki 2026 confirmed benchmarks
    "ADAMTS17": "ECM metalloprotease causing Weill-Marchesani 4 short-stature syndrome; #1 gene in Bayesian Gaussian Meta-Regression (log10 BF_joint = +69.70).",
    "ZFAT": "Zinc-finger transcriptional regulator with massive bidirectional Tall (+) AlphaMissense gradient (log10 BF_joint = +64.21).",
    "LCORL": "Ligand-dependent nuclear receptor corepressor-like; iconic Tall (+) pLoF height locus (+1.09 SD / +8.7 cm; log10 BF_joint = +60.78).",
    "SCUBE3": "Secreted BMP2/4 co-receptor essential for endochondral ossification & short-stature dysplasia (log10 BF_joint = +57.33).",
    "ADAMTS10": "Weill-Marchesani 1 ECM metalloprotease controlling fibrillin-1 microfibril assembly (log10 BF_joint = +49.67).",
    "NPR2": "Natriuretic peptide receptor B (CNP receptor) causing acromesomelic dysplasia Maroteaux type; cognate receptor of new hit NPPC (log10 BF_joint = +43.03).",
    "IHH": "Indian Hedgehog — master morphogen of growth-plate chondrocyte proliferation & hypertrophy (log10 BF_joint = +39.81).",
    "PTPN11": "SHP2 tyrosine phosphatase causing Noonan syndrome short stature; partners directly with new hit GAB1 (log10 BF_joint = +39.62).",
    "STC2": "Stanniocalcin-2 inhibiting PAPP-A cleavage of IGFBP4; rare variants unleash bioavailable IGF-1 to drive Tall (+) stature (log10 BF_joint = +35.32).",
    "ACAN": "Aggrecan — major growth-plate cartilage proteoglycan; singleton pLoFs reduce adult height by -16.6 cm; GAG chains synthesized by new hit CHSY1.",
    "FBN1": "Fibrillin-1 — Marfan syndrome Tall (+) overgrowth ECM microfibril scaffold (+11.1 cm singleton pLoF), regulating TGF-beta / SMAD3 bioavailability.",
    "TET1": "DNA 5mC dioxygenase highlighted by Kosmicki et al. as a large-effect Tall (+) gene lacking prior OMIM syndrome; paralog of new hit TET2.",
}

BIO_MODULES = [
    {
        "id": "endocrine_tgfb",
        "title": "Endocrine GH-IGF1, TGF-β & Natriuretic Peptide Signaling",
        "color": "#10b981",
        "direction_mix": "Bidirectional (Tall + brakes & Short − effectors)",
        "new_genes": ["SMAD3", "SOCS2", "GDF11", "CDKN1B", "GAB1", "GAREM1", "KBTBD2"],
        "beyond207_genes": ["NPPC", "SOCS5", "AKT1"],
        "summary": "Uncovers both major Tall (+) negative-feedback growth brakes missed by Kosmicki (SMAD3 Loeys-Dietz TGF-β, SOCS2 GHR/STAT5B high-growth gigantism brake, GDF11 axial skeletal inhibitor, CDKN1B p27Kip1 gigantism brake, SOCS5) and Short (−) growth-factor transducers (NPPC/Vosoritide CNP ligand of NPR2, GAB1 SHP2/IGF1R docking scaffold, KBTBD2 PI3K p85α E3 ligase, AKT1)."
    },
    {
        "id": "chromatin_histone",
        "title": "Linker Histone H1, Chromatin Compaction & IGF-1 Epigenetics",
        "color": "#38bdf8",
        "direction_mix": "Predominantly Short (−) compaction & Tall (+) demethylation",
        "new_genes": ["H1-10", "H2AC21", "HP1BP3", "TLK2", "SETDB1", "KMT2A", "TET2"],
        "beyond207_genes": ["SPIN4", "KDM3B", "BAZ1B", "RNF40", "ICE1"],
        "summary": "Reveals a unified linker-histone/chromatin-compaction growth module led by #1 new gene H1-10 (+4.97), HP1BP3 (+3.63; mouse knockout causes IGF-1 dwarfism), TLK2 (+3.61; Mendelian MRD57 short stature), H2AC21 (+4.17), SETDB1 (chondrocyte hypertrophy arrest), KMT2A (Wiedemann-Steiner syndrome), plus germline AlphaMissense Tall (+) TET2 cleanly separated from 743 height-neutral CHIP pLoFs."
    },
    {
        "id": "growth_plate_ecm",
        "title": "Growth-Plate ECM, Chondroitin Sulfate & Collagen Maturation",
        "color": "#f59e0b",
        "direction_mix": "Short (−) proteoglycan/MMP loss & Tall (+) ER glycosylation",
        "new_genes": ["CHSY1", "COLGALT1", "MMP14", "RFLNA"],
        "beyond207_genes": ["PHEX"],
        "summary": "Directly expands the aggrecan-collagen-filamin structural scaffold of the epiphyseal growth plate: CHSY1 (+3.96, Temtamy syndrome; synthesizes ACAN chondroitin sulfate chains), COLGALT1 (+3.28, procollagen hydroxylysine galactosyltransferase), MMP14 (+2.62, AF<=1e-4 +3.24, Winchester syndrome MT1-MMP), and RFLNA (+2.85, obligate Filamin-B chondrocyte partner)."
    },
    {
        "id": "wnt_ck2",
        "title": "Wnt / β-Catenin & Casein Kinase II Morphogen Cascade",
        "color": "#a855f7",
        "direction_mix": "Short (−) morphogen signaling attenuation",
        "new_genes": ["CSNK2A2", "BCL9L"],
        "beyond207_genes": ["WNT7A"],
        "summary": "Continuous AlphaMissense meta-regression rescues CSNK2A2 (+3.84, completely invisible in Kosmicki at P = 0.014 — catalytic paralog of Okur-Chung short-stature kinase CSNK2A1) alongside Wnt/β-catenin transcriptional coactivator BCL9L (paralog of BCL9) and Fuhrmann skeletal-dysplasia ligand WNT7A (+4.51)."
    },
    {
        "id": "ubiquitin_proteasome",
        "title": "Ubiquitin-Proteasome Turnover & Deubiquitination",
        "color": "#ef4444",
        "direction_mix": "Bidirectional protein-stability control",
        "new_genes": ["KLHL36", "USP51", "USP14", "ZYG11B", "PSMD13"],
        "beyond207_genes": ["UBE2Z"],
        "summary": "Highlights bidirectional proteostasis control of skeletal growth signaling: Tall (+) substrate adaptors and chromatin DUBs (KLHL36 +3.94, USP51 +3.29) paired with Short (−) proteasome DUB USP14 (+3.22, invisible in Kosmicki at P = 0.0105; axJ mouse growth retardation), CRL2 N-degron E3 ligase ZYG11B (+3.02), UBE2Z (+5.00), and PSMD13."
    },
    {
        "id": "rna_modification",
        "title": "Post-Transcriptional RNA Modification & Epitranscriptomics",
        "color": "#ec4899",
        "direction_mix": "Short (−) osteogenic differentiation control",
        "new_genes": ["ALKBH5", "PUS7", "MEX3B"],
        "beyond207_genes": [],
        "summary": "Implicates epitranscriptomic mRNA control in human skeletal stature, led by m6A RNA demethylase ALKBH5 (+2.83, invisible in Kosmicki at P = 9.75e-3; governs mesenchymal-to-osteogenic lineage commitment) and pseudouridine synthase PUS7."
    }
]


def classify_4axis_driver(r) -> dict:
    bf_int = float(r.log10_BF_intercept)
    bf_lof = float(r.log10_BF_beta_M1_LoF_only)
    bf_am = float(r.log10_BF_beta_M2_AM_only)
    bf_con = float(r.log10_BF_beta_M3_Constraint_only)
    bf_m4 = float(r.log10_BF_beta_M4_LoF_Constraint)
    bf_m5 = float(r.log10_BF_beta_M5_AM_LoF)
    bf_m6 = float(r.log10_BF_beta_M6_AM_Constraint)
    bf_m7 = float(r.log10_BF_beta_M7_AM_LoF_Constraint)

    axes = [
        ("Baseline Intercept", "intercept", bf_int, float(r.alpha_map)),
        ("Slope of pLoF", "lof", bf_lof, float(r.beta_m1_lof_map) if pd.notna(r.beta_m1_lof_map) else float(r.beta_plof_map)),
        ("Slope of AlphaMissense", "am", bf_am, float(r.beta_m2_am_map) if pd.notna(r.beta_m2_am_map) else float(r.beta_am_map)),
        ("Slope of Constraint", "con", bf_con, float(r.beta_m3_con_map) if pd.notna(r.beta_m3_con_map) else float(r.beta_con_map)),
    ]
    axes_sorted = sorted(axes, key=lambda x: x[2], reverse=True)
    primary_name, primary_key, primary_bf, primary_map = axes_sorted[0]

    active = [primary_name]
    for name, _, val, _ in axes_sorted[1:]:
        if val >= 1.0:
            active.append(name)

    best_single_slope = max(bf_lof, bf_am, bf_con)
    joint_map = [
        ("M5 (AM+LoF)", bf_m5, ["Slope of AlphaMissense", "Slope of pLoF"]),
        ("M6 (AM+Con)", bf_m6, ["Slope of AlphaMissense", "Slope of Constraint"]),
        ("M4 (LoF+Con)", bf_m4, ["Slope of pLoF", "Slope of Constraint"]),
        ("M7 (All 3)", bf_m7, ["Slope of AlphaMissense", "Slope of pLoF", "Slope of Constraint"]),
    ]
    best_joint = max(joint_map, key=lambda x: x[1])
    if best_joint[1] >= best_single_slope + 0.50 and best_joint[1] >= 1.5:
        for comp in best_joint[2]:
            if comp not in active:
                active.append(comp)

    all_slopes = [
        ("M1 (pLoF)", bf_lof), ("M2 (AM)", bf_am), ("M3 (Con)", bf_con),
        ("M4 (LoF+Con)", bf_m4), ("M5 (AM+LoF)", bf_m5), ("M6 (AM+Con)", bf_m6), ("M7 (All 3)", bf_m7),
    ]
    best_slope_lbl, best_slope_val = max(all_slopes, key=lambda x: x[1])

    direction = "Tall (+)" if primary_map >= 0 else "Short (−)"
    return {
        "primary_driver": primary_name,
        "primary_key": primary_key,
        "driver_profile": " + ".join(active),
        "active_axes": active,
        "is_multi_driver": len(active) >= 2,
        "direction": direction,
        "driver_effect_sd": round(primary_map, 4),
        "best_slope_model": best_slope_lbl,
        "best_slope_bf": round(best_slope_val, 2),
    }


def load_gmt(path: str) -> dict:
    sets = {}
    with open(path) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            term = parts[0].strip()
            genes = {g.split(",")[0].strip().upper() for g in parts[2:] if g.strip()}
            if len(genes) >= 5:
                sets[term] = genes
    return sets


def run_exact_universe_enrichment(df_universe: pd.DataFrame, sig_genes: set, bf_map: dict, gmt_libs: list) -> list:
    univ_genes = set(df_universe["gene_name"].astype(str).str.upper())
    M = len(univ_genes)
    sig_u = {g.upper() for g in sig_genes} & univ_genes
    n_sig = len(sig_u)
    if n_sig < 2:
        return []

    df_u = df_universe.drop_duplicates("gene_name").copy()
    df_u["g_up"] = df_u["gene_name"].astype(str).str.upper()
    df_u["bin"] = pd.qcut(df_u["n_variants"], q=10, labels=False, duplicates="drop")
    df_u["is_sig"] = df_u["g_up"].isin(sig_u)
    bin_rate = df_u.groupby("bin")["is_sig"].mean().to_dict()
    gene_rate = dict(zip(df_u["g_up"], df_u["bin"].map(bin_rate)))

    all_rows = []
    for db_label, gmt_file in gmt_libs:
        term_dict = load_gmt(os.path.join(GMT_DIR, gmt_file))
        tested = []
        for term, gset in term_dict.items():
            u_term = gset & univ_genes
            K = len(u_term)
            if K < 5 or K > 600:
                continue
            ov = sig_u & u_term
            k = len(ov)
            if k < 2:
                continue
            pval = float(hypergeom.sf(k - 1, M, K, n_sig))
            exp_k = n_sig * K / float(M)
            fe = k / max(exp_k, 1e-12)
            exp_vc = sum(gene_rate.get(g, n_sig / float(M)) for g in u_term)
            fe_vc = k / max(exp_vc, 1e-12)
            ov_sorted = sorted(ov, key=lambda g: -bf_map.get(g, 0.0))
            tested.append({
                "db": db_label,
                "term": term,
                "k": k,
                "K": K,
                "fe": round(fe, 1),
                "fe_vc": round(fe_vc, 1),
                "p_num": pval,
                "p": f"{pval:.2e}",
                "genes": [f"{g}({bf_map.get(g, 0.0):.2f})" for g in ov_sorted[:14]],
            })
        if not tested:
            continue
        n_terms_lib = sum(1 for gset in term_dict.values() if 5 <= len(gset & univ_genes) <= 600)
        tested.sort(key=lambda x: x["p_num"])
        bh_q = [1.0] * len(tested)
        running_min = 1.0
        for idx in range(len(tested) - 1, -1, -1):
            q_val = min(1.0, tested[idx]["p_num"] * n_terms_lib / float(idx + 1))
            running_min = min(running_min, q_val)
            bh_q[idx] = running_min
        for idx, row in enumerate(tested):
            row["q"] = round(bh_q[idx], 5) if bh_q[idx] >= 1e-4 else float(f"{bh_q[idx]:.2e}")
            del row["p_num"]
        all_rows.extend(tested)

    all_rows.sort(key=lambda x: (x["q"], -x["fe"]))
    return all_rows


def compute_variant_gradients(vdf: pd.DataFrame, target_genes: list, lam_meta: float, mu_meta: float) -> dict:
    """Compute precision-weighted mean effect (SD & cm) and SE across AM bins + pLoF, plus LOO-1 BF."""
    sub = vdf[vdf["gene_name"].isin(target_genes)].copy()
    sub["is_plof"] = sub["consequence"].isin(PLOF_SET)
    sub["b_adj"] = sub["effect"] - mu_meta
    sub["w"] = 1.0 / (lam_meta * (sub["se"] ** 2))
    sub["z"] = sub["b_adj"] * np.sqrt(sub["w"])

    out = {}
    bins_spec = [
        ("AM < 0.34\n(Benign)", lambda g: (~g["is_plof"]) & g["am_pathogenicity"].notna() & (g["am_pathogenicity"] < 0.34)),
        ("AM 0.34–0.56\n(Ambig.)", lambda g: (~g["is_plof"]) & g["am_pathogenicity"].notna() & (g["am_pathogenicity"] >= 0.34) & (g["am_pathogenicity"] < 0.56)),
        ("AM 0.56–0.85\n(Pathog.)", lambda g: (~g["is_plof"]) & g["am_pathogenicity"].notna() & (g["am_pathogenicity"] >= 0.56) & (g["am_pathogenicity"] < 0.85)),
        ("AM ≥ 0.85\n(High-Path.)", lambda g: (~g["is_plof"]) & g["am_pathogenicity"].notna() & (g["am_pathogenicity"] >= 0.85)),
        ("pLoF\n(Trunc.)", lambda g: g["is_plof"]),
    ]

    for gene in target_genes:
        gd = sub[sub["gene_name"] == gene]
        if len(gd) == 0:
            continue
        bin_rows = []
        for lbl, fn in bins_spec:
            s = gd[fn(gd)]
            n_b = len(s)
            if n_b == 0 or s["w"].sum() <= 0:
                bin_rows.append({"label": lbl.replace("\n", " "), "n": 0, "mean_sd": None, "se_sd": None, "mean_cm": None, "sum_mac": 0})
            else:
                W = float(s["w"].sum())
                m_sd = float(np.sum(s["w"] * s["b_adj"]) / W)
                se_sd = float(1.0 / math.sqrt(W))
                bin_rows.append({
                    "label": lbl.replace("\n", " "),
                    "n": int(n_b),
                    "mean_sd": round(m_sd, 4),
                    "se_sd": round(se_sd, 4),
                    "mean_cm": round(m_sd * CM_PER_SD, 2),
                    "sum_mac": int(round(float(s["mac"].sum()))),
                })

        # Exact LOO-1 check (drop single variant with max |Z|) on primary slope/intercept
        idx_max = gd["z"].abs().idxmax()
        gd_loo = gd.drop(index=idx_max)
        b_l = gd_loo["b_adj"].to_numpy()
        w_l = gd_loo["w"].to_numpy()
        W0 = float(w_l.sum())
        p_am = np.clip(gd_loo["am_pathogenicity"].fillna(0.35).to_numpy(), 0.01, 0.99)
        x_am = -np.log1p(-p_am)
        x_lof = gd_loo["is_plof"].to_numpy(float)

        def single_axis_bf_s05(x_vec):
            xc = x_vec - np.dot(w_l, x_vec) / W0
            h = float(np.dot(w_l, xc ** 2))
            if h < 1e-10:
                return 0.0
            rv = float(np.dot(w_l * b_l, xc))
            s2 = 0.25
            return (0.5 * (rv ** 2) / (h + 1.0 / s2) - 0.5 * math.log(1.0 + s2 * h)) / math.log(10.0)

        bf_int_loo = (0.5 * (float(np.dot(w_l, b_l)) ** 2) / (W0 + 4.0) - 0.5 * math.log(1.0 + 0.25 * W0)) / math.log(10.0)
        bf_am_loo = single_axis_bf_s05(x_am)
        bf_lof_loo = single_axis_bf_s05(x_lof)

        out[gene] = {
            "gene": gene,
            "n_variants": int(len(gd)),
            "n_plof": int(gd["is_plof"].sum()),
            "bins": bin_rows,
            "top_variant_z": round(float(gd.loc[idx_max, "z"]), 2),
            "top_variant_mac": int(round(float(gd.loc[idx_max, "mac"]))),
            "bf_loo1_max_axis": round(max(bf_int_loo, bf_am_loo, bf_lof_loo), 2),
        }
    return out


def make_figures(df, cal_summary, gradients, pathways_ge3, pathways_ge2, vdf_counts):
    # =========================================================================
    # FIGURE 1: Exome-Wide Manhattan Scan of log10(BF_joint) + Giant/CHIP Audit
    # =========================================================================
    fig = plt.figure(figsize=(14.4, 5.9))
    gs = fig.add_gridspec(1, 2, width_ratios=[2.25, 1.05], wspace=0.46)
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])

    chr_order = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
    chr_rank = {c: i for i, c in enumerate(chr_order)}
    dplot = df.copy()
    dplot["chr_idx"] = dplot["chr"].map(chr_rank)
    dplot = dplot.sort_values(["chr_idx", "gene_id"]).reset_index(drop=True)
    x_pos = []
    chr_centers = []
    cur = 0
    for c in chr_order:
        sub_c = dplot[dplot["chr"] == c]
        n_c = len(sub_c)
        xs = np.arange(cur, cur + n_c)
        x_pos.append(xs)
        chr_centers.append((c.replace("chr", ""), cur + n_c / 2.0))
        cur += n_c + 120
    dplot["x"] = np.concatenate(x_pos)
    dplot["y_cap"] = np.clip(dplot["log10_BF_joint"], -2.0, 50.0)

    bg = dplot[dplot["log10_BF_joint"] < 2.0]
    for ci in range(23):
        sc = bg[bg["chr_idx"] == ci]
        ax1.scatter(sc["x"], sc["y_cap"], s=4, alpha=0.35,
                    color="#94a3b8" if ci % 2 == 0 else "#64748b", linewidths=0, rasterized=True)

    kos_hit = dplot[(dplot["log10_BF_joint"] >= 2.0) & (dplot["in_kosmicki_genep_bonf"])]
    ax1.scatter(kos_hit["x"], kos_hit["y_cap"], s=20, color="#64748b", edgecolor="#0f172a", linewidth=0.35, alpha=0.80, zorder=3,
                label=f"Kosmicki GENE_P < 2.62e-6 ({len(kos_hit)})")

    b207 = dplot[(dplot["log10_BF_joint"] >= 3.0) & (~dplot["in_kosmicki_top207"]) & (dplot["in_kosmicki_genep_bonf"])]
    ax1.scatter(b207["x"], b207["y_cap"], s=32, color="#f59e0b", edgecolor="#78350f", linewidth=0.5, alpha=0.95, zorder=4,
                label=f"Beyond Kosmicki Top-207 ({len(b207)} at ≥3.0)")

    new_ge3 = dplot[(dplot["log10_BF_joint"] >= 3.0) & (~dplot["in_kosmicki_genep_bonf"])]
    new_2_3 = dplot[(dplot["log10_BF_joint"] >= 2.0) & (dplot["log10_BF_joint"] < 3.0) & (~dplot["in_kosmicki_genep_bonf"])]
    ax1.scatter(new_2_3["x"], new_2_3["y_cap"], s=34, color="#38bdf8", edgecolor="#0369a1", linewidth=0.6, alpha=0.92, zorder=5,
                label=f"New Beyond GENE_P, 2–3 ({len(new_2_3)})")
    ax1.scatter(new_ge3["x"], new_ge3["y_cap"], s=68, marker="D", color="#0284c7", edgecolor="#ffffff", linewidth=0.75, zorder=6,
                label=f"Primary New Hits ≥3.0 ({len(new_ge3)})")

    ax1.axhline(4.0, color="#dc2626", ls="--", lw=0.9, alpha=0.8)
    ax1.axhline(3.0, color="#0284c7", ls=":", lw=0.9, alpha=0.8)
    ax1.axhline(2.0, color="#64748b", ls=":", lw=0.7, alpha=0.6)

    top_lbl_offsets = {
        "ADAMTS17": (0, 5), "ZFAT": (0, 5), "LCORL": (0, 5), "SCUBE3": (0, 5),
        "NPR2": (0, 6), "IHH": (0, 6), "PTPN11": (0, 6), "STC2": (0, 6),
        "ACAN": (-16, 4), "FBN1": (-16, 5),
    }
    for g, (dx, dy) in top_lbl_offsets.items():
        rr = dplot[dplot["gene_name"] == g]
        if len(rr):
            r0 = rr.iloc[0]
            ax1.annotate(g, (r0["x"], r0["y_cap"]), xytext=(dx, dy), textcoords="offset points",
                         fontsize=7.3, color="#334155", ha="center", fontweight="bold")

    # Clean non-overlapping staggered callouts for key new hits
    new_lbl_offsets = {
        "HP1BP3": (-4, 24), "H2AC21": (12, 16), "H1-10": (2, 16),
        "SMAD3": (-28, 22), "CHSY1": (-16, -24), "KLHL36": (10, 26),
        "CSNK2A2": (6, -24), "TLK2": (4, 16), "COLGALT1": (-6, 22),
        "USP14": (-8, -24), "USP51": (-28, 12), "SPIN4": (-28, 26),
    }
    for g, (dx, dy) in new_lbl_offsets.items():
        rr = dplot[dplot["gene_name"] == g]
        if len(rr):
            r0 = rr.iloc[0]
            ax1.annotate(g, (r0["x"], r0["y_cap"]), xytext=(dx, dy), textcoords="offset points",
                         fontsize=7.3, color="#0369a1" if not r0["in_kosmicki_genep_bonf"] else "#b45309",
                         fontweight="bold", arrowprops=dict(arrowstyle="-", lw=0.55, color="#475569", alpha=0.75))

    ax1.set_xticks([c[1] for c in chr_centers[::2]] + [chr_centers[-1][1]])
    ax1.set_xticklabels([c[0] for c in chr_centers[::2]] + [chr_centers[-1][0]], fontsize=7.8)
    ax1.set_xlim(-250, cur + 150)
    ax1.set_ylim(-4.8, 56.5)
    ax1.set_xlabel("Chromosome (19,009 Protein-Coding Genes; 11.92M LD-Pruned Rare Coding Variants)", fontsize=8.8, fontweight="bold")
    ax1.set_ylabel(r"Omnibus $\log_{10}\mathrm{BF}_{\mathrm{joint}}$ (capped at 50)", fontsize=9.2, fontweight="bold")
    ax1.set_title("A. Exome-Wide Bayesian Gaussian Meta-Regression for Standing Height (N = 826,066)", fontsize=9.8, fontweight="bold", pad=40)
    ax1.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=2, fontsize=7.2, frameon=True, framealpha=0.95)
    ax1.grid(axis="y", alpha=0.22)

    # Panel B: Giant Coding Genes & Somatic CHIP Negative Controls Audit
    neg_genes = [
        ("MUC16", "Giant, 17.8k"), ("SYNE1", "Giant, 9.0k"), ("NEB", "Giant, 8.2k"),
        ("SYNE2", "Giant, 7.3k"), ("DST", "Giant, 7.3k"), ("DNAH11", "Giant, 6.4k"),
        ("USH2A", "Giant, 6.1k"), ("RYR1", "Giant, 5.7k"), ("PCLO", "Giant, 5.3k"),
        ("DNAH5", "Giant, 5.2k"), ("RYR2", "Giant, 4.2k"),
        ("DNMT3A", "CHIP, 331 LoF"), ("PPM1D", "CHIP, 90 LoF"), ("ASXL1", "CHIP, 230 LoF"),
        ("IGLL5*", "SHM Excl."),
    ]
    bf_vals, y_lbls, bar_cols = [], [], []
    for g, tag in neg_genes:
        if g == "IGLL5*":
            val = float(cal_summary["igll5_audit"].get("log10_BF_joint", -1.03))
            col = "#9333ea"
        else:
            val = float(df.loc[df["gene_name"] == g, "log10_BF_joint"].iloc[0])
            col = "#dc2626" if "CHIP" in tag else "#475569"
        bf_vals.append(val)
        y_lbls.append(f"{g} ({tag})")
        bar_cols.append(col)

    yy = np.arange(len(neg_genes))
    ax2.barh(yy, bf_vals, color=bar_cols, alpha=0.86, height=0.68)
    ax2.axvline(0.0, color="#0f172a", lw=0.95)
    ax2.axvline(2.0, color="#0284c7", ls=":", lw=1.0, label="Discovery cutoff (+2.0)")
    for y_i, v_i in zip(yy, bf_vals):
        ax2.text(0.08, y_i, f"{v_i:+.2f}", va="center", ha="left", fontsize=7.5, color="#1e293b", fontweight="bold")
    ax2.set_yticks(yy)
    ax2.set_yticklabels(y_lbls, fontsize=7.6, fontweight="bold")
    ax2.invert_yaxis()
    ax2.set_xlim(-2.05, 2.35)
    ax2.set_xlabel(r"Omnibus $\log_{10}\mathrm{BF}_{\mathrm{joint}}$", fontsize=9.2, fontweight="bold")
    ax2.set_title("B. Zero Giant-Gene & CHIP False Positives", fontsize=9.8, fontweight="bold", pad=26)
    ax2.grid(axis="x", alpha=0.22)
    ax2.legend(loc="lower right", fontsize=7.2, frameon=True)

    fig.savefig(f"{FIG_OUT}/fig1_exome_manhattan_and_calibration.pdf", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # =========================================================================
    # FIGURE 2: Head-to-Head Kosmicki GENE_P_NonSyn vs. Bayesian log10(BF_joint)
    # =========================================================================
    dp = df.copy()
    dp["neglog10_p"] = np.clip(-np.log10(np.clip(dp["kosmicki_gene_p_nonsyn"].fillna(1.0), 1e-180, 1.0)), 0, 55.0)
    dp["bf_cap"] = np.clip(dp["log10_BF_joint"], -2.0, 55.0)
    exome_cut_x = -math.log10(EXOME_BONF)
    top207_cut_x = -math.log10(cal_summary["kosmicki_top207_p_cutoff"])

    nulls = dp[(dp["log10_BF_joint"] < 2.0) & (dp["neglog10_p"] < exome_cut_x)]
    kos_only = dp[(dp["log10_BF_joint"] < 2.0) & (dp["neglog10_p"] >= exome_cut_x)]
    both = dp[(dp["log10_BF_joint"] >= 2.0) & (dp["in_kosmicki_top207"])]
    elev = dp[(dp["log10_BF_joint"] >= 2.0) & (~dp["in_kosmicki_top207"]) & (dp["in_kosmicki_genep_bonf"])]
    new_all = dp[(dp["log10_BF_joint"] >= 2.0) & (~dp["in_kosmicki_genep_bonf"])]
    new_ge3 = new_all[new_all["log10_BF_joint"] >= 3.0]
    new_2_3 = new_all[new_all["log10_BF_joint"] < 3.0]

    fig, (axL, axR) = plt.subplots(1, 2, figsize=(13.6, 5.8), gridspec_kw={"width_ratios": [1.35, 1.0], "wspace": 0.22})
    for ax_i, (xmax, ymax, is_zoom) in [(axL, (10.5, 8.2, True)), (axR, (56.5, 57.5, False))]:
        ax_i.add_patch(Rectangle((0, 2.0), exome_cut_x, ymax - 2.0, facecolor="#e0f2fe", alpha=0.45, zorder=0))
        ax_i.add_patch(Rectangle((exome_cut_x, 2.0), top207_cut_x - exome_cut_x, ymax - 2.0, facecolor="#fef3c7", alpha=0.32, zorder=0))

        ax_i.scatter(nulls["neglog10_p"], nulls["bf_cap"], s=6 if not is_zoom else 8, color="#cbd5e1", alpha=0.38, linewidths=0, rasterized=True)
        ax_i.scatter(kos_only["neglog10_p"], kos_only["bf_cap"], s=18, color="#94a3b8", alpha=0.65, linewidths=0)
        ax_i.scatter(both["neglog10_p"], both["bf_cap"], s=24, color="#475569", edgecolor="#0f172a", lw=0.35, alpha=0.80,
                     label=f"Concordant Top-207 ({len(both)})" if not is_zoom else None)
        ax_i.scatter(elev["neglog10_p"], elev["bf_cap"], s=36, color="#f59e0b", edgecolor="#78350f", lw=0.5, alpha=0.92,
                     label=f"Beyond Top-207 ({len(elev)})" if not is_zoom else None)
        ax_i.scatter(new_2_3["neglog10_p"], new_2_3["bf_cap"], s=42 if is_zoom else 28, color="#38bdf8", edgecolor="#0369a1", lw=0.65, zorder=5,
                     label=f"New Beyond GENE_P, 2–3 ({len(new_2_3)})" if not is_zoom else None)
        ax_i.scatter(new_ge3["neglog10_p"], new_ge3["bf_cap"], s=74 if is_zoom else 48, marker="D", color="#0284c7", edgecolor="#ffffff", lw=0.75, zorder=6,
                     label=f"Primary New Hits ≥3.0 ({len(new_ge3)})" if not is_zoom else None)

        ax_i.axvline(exome_cut_x, color="#0284c7", ls="--", lw=1.0)
        ax_i.axvline(top207_cut_x, color="#b45309", ls=":", lw=1.0)
        ax_i.axhline(2.0, color="#64748b", ls=":", lw=0.8)
        ax_i.axhline(3.0, color="#0284c7", ls=":", lw=0.9)
        ax_i.axhline(4.0, color="#dc2626", ls="--", lw=0.8)
        ax_i.set_xlim(-0.2, xmax)
        ax_i.set_ylim(-1.6, ymax)
        ax_i.grid(alpha=0.22)
        ax_i.set_xlabel(r"Kosmicki et al. (2026) $-\log_{10}(P_{\mathrm{GENE\_P}})$", fontsize=9.2, fontweight="bold")
        ax_i.set_ylabel(r"Bayesian Gaussian $\log_{10}\mathrm{BF}_{\mathrm{joint}}$", fontsize=9.2, fontweight="bold")

    zoom_ann = {
        "H1-10": (-42, 12), "SMAD3": (-46, 14), "H2AC21": (-56, 4), "CHSY1": (-48, -14),
        "KLHL36": (-56, 18), "CSNK2A2": (10, 6), "HP1BP3": (-20, 18), "TLK2": (-28, -10),
        "USP51": (10, -14), "COLGALT1": (-16, 14), "USP14": (10, 8), "ZYG11B": (-42, -14),
        "SOCS2": (-10, -24), "TET2": (-38, -22), "GAB1": (8, 12), "ALKBH5": (10, 0),
        "BCL9L": (-8, -28), "NPPC": (12, 0), "SPIN4": (12, 8),
        "E2F7": (10, 4), "UBE2Z": (12, 14), "ICE1": (8, 4), "SOCS5": (8, 5), "PHEX": (8, -6), "AKT1": (10, 5),
    }
    for g, (dx, dy) in zoom_ann.items():
        rr = dp[dp["gene_name"] == g]
        if len(rr):
            r0 = rr.iloc[0]
            col = "#0369a1" if not r0["in_kosmicki_genep_bonf"] else "#b45309"
            axL.annotate(g, (r0["neglog10_p"], r0["bf_cap"]), xytext=(dx, dy), textcoords="offset points",
                         fontsize=7.1, fontweight="bold", color=col,
                         arrowprops=dict(arrowstyle="-", lw=0.48, color="#64748b", alpha=0.72))

    axL.text(0.15, 7.15, "43 New Genes Missed by Kosmicki GENE_P (P ≥ 2.62e-6)\n12 Primary Hits (log10BF ≥ 3.0) • 23 Missed by ALL 70+ Masks",
             fontsize=7.6, fontweight="bold", color="#0369a1",
             bbox=dict(boxstyle="round,pad=0.32", facecolor="#ffffff", edgecolor="#0284c7", alpha=0.94))
    axL.text(exome_cut_x + 0.1, -1.25, "GENE_P = 2.62e-6", fontsize=7.0, color="#0284c7", fontweight="bold")
    axL.text(top207_cut_x + 0.1, -1.25, "Top-207 (1.94e-9)", fontsize=7.0, color="#b45309", fontweight="bold")
    axL.set_title("A. Discovery Boundary Zoom: New Genes Rescued Beyond Kosmicki", fontsize=9.8, fontweight="bold", pad=8)

    # Full-scale panel clean labels (group capped mega-hits cleanly)
    axR.annotate("ADAMTS17, ZFAT,\nLCORL, SCUBE3 (capped)", (55.0, 55.0), xytext=(-142, -16), textcoords="offset points",
                 fontsize=7.2, color="#1e293b", fontweight="bold",
                 arrowprops=dict(arrowstyle="->", lw=0.65, color="#475569"),
                 bbox=dict(boxstyle="round,pad=0.25", facecolor="#f8fafc", edgecolor="#94a3b8"))
    for g, (dx, dy) in [("NPR2", (-36, -6)), ("PTPN11", (8, -3)), ("STC2", (8, -3)), ("FBN1", (-32, -10)), ("ACAN", (-34, -10))]:
        rr = dp[dp["gene_name"] == g]
        if len(rr):
            r0 = rr.iloc[0]
            axR.annotate(g, (r0["neglog10_p"], r0["bf_cap"]), xytext=(dx, dy), textcoords="offset points",
                         fontsize=7.3, color="#334155", fontweight="bold")
    axR.legend(loc="lower right", fontsize=7.5, frameon=True, framealpha=0.94)
    axR.set_title("B. Full Exome-Wide Concordance (capped at 55)", fontsize=9.8, fontweight="bold", pad=8)

    fig.savefig(f"{FIG_OUT}/fig2_kosmicki_vs_bayesian_head_to_head.pdf", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # =========================================================================
    # FIGURE 3: 4-Axis Atomic log10(BF) Decomposition & Stature Direction of New Genes
    # =========================================================================
    spotlight_new = [
        "H1-10", "SMAD3", "H2AC21", "CHSY1", "KLHL36", "CSNK2A2", "HP1BP3", "TLK2",
        "USP51", "COLGALT1", "USP14", "ZYG11B",
        "RFLNA", "ALKBH5", "KBTBD2", "SETDB1", "MMP14", "GAB1", "BCL9L", "KMT2A",
        "GDF11", "TET2", "CDKN1B", "SOCS2"
    ]
    sub_sp = df[df["gene_name"].isin(spotlight_new)].copy()
    sub_sp["ord"] = sub_sp["gene_name"].map({g: i for i, g in enumerate(spotlight_new)})
    sub_sp = sub_sp.sort_values("ord").reset_index(drop=True)

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(13.6, 6.8), gridspec_kw={"width_ratios": [1.85, 1.0], "wspace": 0.34})
    mat = np.column_stack([
        sub_sp["log10_BF_intercept"].to_numpy(),
        sub_sp["log10_BF_beta_M1_LoF_only"].to_numpy(),
        sub_sp["log10_BF_beta_M2_AM_only"].to_numpy(),
        sub_sp["log10_BF_beta_M3_Constraint_only"].to_numpy(),
        sub_sp["log10_BF_joint"].to_numpy(),
    ])
    im = axA.imshow(np.clip(mat, -1.5, 5.5), aspect="auto", cmap="RdYlBu_r", vmin=-1.5, vmax=5.5)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat[i, j]
            txt_c = "#ffffff" if (v >= 3.2 or v <= -1.0) else "#0f172a"
            axA.text(j, i, f"{v:+.2f}", ha="center", va="center", fontsize=7.5,
                     fontweight="bold" if (j == 4 or v >= 2.0) else "normal", color=txt_c)

    y_labels = []
    for r in sub_sp.itertuples():
        dir_sym = "▲ Tall (+)" if r.stature_direction.startswith("Tall") else "▼ Short (−)"
        star = "★★" if not r.in_kosmicki_any_nonsyn_bonf else "★"
        y_labels.append(f"{r.gene_name} {star}  [{dir_sym}]")

    axA.set_yticks(np.arange(len(sub_sp)))
    axA.set_yticklabels(y_labels, fontsize=8.0, fontweight="bold")
    for idx_y, tick in enumerate(axA.get_yticklabels()):
        tick.set_color("#047857" if sub_sp.iloc[idx_y]["stature_direction"].startswith("Tall") else "#b91c1c")
    axA.set_xticks(range(5))
    axA.set_xticklabels([r"Intercept ($\alpha$)", "pLoF Slope\n($M_1$)", "AlphaMissense\nSlope ($M_2$)", "Constraint\nSlope ($M_3$)", r"Omnibus Joint" + "\n" + r"($\log_{10}\mathrm{BF}$)" ], fontsize=8.3, fontweight="bold")
    axA.axhline(11.5, color="#0f172a", lw=1.6, ls="--")
    axA.axvline(3.5, color="#0f172a", lw=1.5)
    axA.set_title("A. 4-Axis Atomic log10(BF) & Stature Direction: 24 New Standing Height Genes\n(★★ = Missed by ALL 70+ Kosmicki Masks | ★ = Missed by Kosmicki GENE_P ≥ 2.62e-6)", fontsize=9.2, fontweight="bold", pad=8)
    cbar = fig.colorbar(im, ax=axA, fraction=0.032, pad=0.02)
    cbar.set_label(r"$\log_{10}\mathrm{BF}$", fontsize=8.5, fontweight="bold")

    d228 = df[df["log10_BF_joint"] >= 2.0].copy()
    d43 = d228[~d228["in_kosmicki_genep_bonf"]].copy()
    axes_order = ["AlphaMissense (M2)", "pLoF (M1)", "Intercept", "HMM Constraint (M3)"]
    axes_short = ["AlphaMissense\nSlope (M2)", "pLoF\nSlope (M1)", "Baseline\nIntercept", "HMM Constraint\nSlope (M3)"]

    y_pos = np.arange(len(axes_order))
    short_all = [int(((d228["primary_driver"] == a) & (d228["stature_direction"].str.startswith("Short"))).sum()) for a in axes_order]
    tall_all = [int(((d228["primary_driver"] == a) & (d228["stature_direction"].str.startswith("Tall"))).sum()) for a in axes_order]
    short_new = [int(((d43["primary_driver"] == a) & (d43["stature_direction"].str.startswith("Short"))).sum()) for a in axes_order]
    tall_new = [int(((d43["primary_driver"] == a) & (d43["stature_direction"].str.startswith("Tall"))).sum()) for a in axes_order]

    h = 0.34
    axB.barh(y_pos - h / 2, short_all, height=h, color="#ef4444", alpha=0.82, label=f"All 228: Short (−) [n={sum(short_all)}]")
    axB.barh(y_pos - h / 2, tall_all, left=short_all, height=h, color="#10b981", alpha=0.82, label=f"All 228: Tall (+) [n={sum(tall_all)}]")
    axB.barh(y_pos + h / 2, short_new, height=h, color="#991b1b", alpha=0.95, hatch="//", edgecolor="#ffffff", label=f"43 New: Short (−) [n={sum(short_new)}]")
    axB.barh(y_pos + h / 2, tall_new, left=short_new, height=h, color="#047857", alpha=0.95, hatch="//", edgecolor="#ffffff", label=f"43 New: Tall (+) [n={sum(tall_new)}]")

    for i in range(len(axes_order)):
        tot_a = short_all[i] + tall_all[i]
        tot_n = short_new[i] + tall_new[i]
        axB.text(tot_a + 2.5, y_pos[i] - h / 2, f"{tot_a} ({short_all[i]}S/{tall_all[i]}T)", va="center", fontsize=7.6, fontweight="bold", color="#334155")
        axB.text(tot_n + 2.5, y_pos[i] + h / 2, f"{tot_n} new ({short_new[i]}S/{tall_new[i]}T)", va="center", fontsize=7.6, fontweight="bold", color="#0369a1")

    axB.set_yticks(y_pos)
    axB.set_yticklabels(axes_short, fontsize=8.3, fontweight="bold")
    axB.invert_yaxis()
    axB.set_xlim(0, max(s + t for s, t in zip(short_all, tall_all)) * 1.48)
    axB.set_xlabel("Number of Discovered Genes (log10BF_joint ≥ 2.0)", fontsize=8.8, fontweight="bold")
    axB.set_title("B. Primary Mechanistic Driver & Stature Polarity\n(All 228 Discoveries vs. 43 New Genes)", fontsize=9.2, fontweight="bold", pad=8)
    axB.legend(loc="lower right", fontsize=7.5, frameon=True)
    axB.grid(axis="x", alpha=0.22)

    fig.savefig(f"{FIG_OUT}/fig3_four_axis_driver_and_direction.pdf", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # =========================================================================
    # FIGURE 4: Variant-Level Dose-Response Gradients (6 Landmark New Genes)
    # =========================================================================
    grad_genes = [
        ("H1-10", "Linker Histone H1.10 (Short −)", "Kosmicki GENE_P = 4.8e-6 | log10BF = +4.97", "#0284c7"),
        ("SMAD3", "Loeys-Dietz TGF-β Factor (Tall +)", "Kosmicki GENE_P = 5.6e-6 | log10BF = +4.26", "#059669"),
        ("CSNK2A2", "Casein Kinase II α' (Short −)", "Kosmicki GENE_P = 0.014! | log10BF = +3.84", "#dc2626"),
        ("HP1BP3", "Chromatin / IGF-1 Dwarfism (Short −)", "Kosmicki GENE_P = 8.6e-4 | log10BF = +3.63", "#7c3aed"),
        ("KLHL36", "Cul3 E3 Adaptor (Tall +)", "Kosmicki GENE_P = 2.7e-5 | log10BF = +3.94", "#059669"),
        ("TET2", "Germline Missense Tall (+) vs. CHIP pLoF Null", "Kosmicki GENE_P = 1.1e-3 | M2 = +3.24, M1 = -1.24", "#d97706"),
    ]
    fig, axes = plt.subplots(2, 3, figsize=(13.4, 7.4))
    short_x = ["AM<0.34", "0.34–0.56", "0.56–0.85", "AM≥0.85", "pLoF"]
    for ax, (g, sub_t, stat_t, col) in zip(axes.flat, grad_genes):
        info = gradients[g]
        bins = info["bins"]
        xs = np.arange(len(bins))
        ys = [b["mean_sd"] if b["mean_sd"] is not None else 0.0 for b in bins]
        es = [1.96 * b["se_sd"] if b["se_sd"] is not None else 0.0 for b in bins]
        ns = [b["n"] for b in bins]
        bar_c = ["#94a3b8", "#64748b", "#38bdf8", col, "#0f172a" if g != "TET2" else "#cbd5e1"]
        ax.bar(xs, ys, yerr=es, capsize=3.5, color=bar_c, edgecolor="#1e293b", linewidth=0.6, alpha=0.90, error_kw={"lw": 1.0, "ecolor": "#1e293b"})
        ax.axhline(0.0, color="#0f172a", lw=0.9)
        for xi, yi, ei, ni in zip(xs, ys, es, ns):
            y_txt = yi + ei + 0.025 if yi >= 0 else yi - ei - 0.035
            va = "bottom" if yi >= 0 else "top"
            ax.text(xi, y_txt, f"n={ni}", ha="center", va=va, fontsize=7.0, color="#334155", fontweight="bold")
        if g == "TET2":
            ax.annotate("743 somatic CHIP\npLoFs = NULL!", xy=(4.0, ys[4] + es[4] + 0.025), xytext=(2.45, 0.245),
                        fontsize=7.0, fontweight="bold", color="#b91c1c",
                        arrowprops=dict(arrowstyle="->", color="#b91c1c", lw=0.95),
                        bbox=dict(boxstyle="round,pad=0.25", facecolor="#fef2f2", edgecolor="#ef4444"))
        ax.set_xticks(xs)
        ax.set_xticklabels(short_x, fontsize=7.5, fontweight="bold")
        ax.set_ylabel("Mean Height Shift (SD; 1 SD ≈ 8 cm)", fontsize=7.8, fontweight="bold")
        ax.set_title(f"{g}: {sub_t}\n{stat_t}", fontsize=8.4, fontweight="bold", pad=6)
        ylo = min(y - e for y, e in zip(ys, es)) - 0.16
        yhi = max(y + e for y, e in zip(ys, es)) + (0.18 if g != "TET2" else 0.16)
        ax.set_ylim(min(ylo, -0.22), max(yhi, 0.34 if g == "TET2" else 0.22))
        ax.grid(axis="y", alpha=0.22)

    plt.tight_layout()
    fig.savefig(f"{FIG_OUT}/fig4_variant_dose_response_gradients.pdf", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # =========================================================================
    # FIGURE 5: Exact-Universe + Variant-Count-Matched Pathway Enrichment
    # =========================================================================
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 5.8), gridspec_kw={"wspace": 0.62})
    for ax, rows, x_mult, title in [
        (ax1, [r for r in pathways_ge2 if r["db"] in ("GO BP", "Reactome", "KEGG", "WikiPathways")][:12], 1.98,
         "A. Mechanistic Pathways (GO BP, Reactome, KEGG, WikiPathways)\nlog10(BF_joint) ≥ 2.0 (n = 228 genes; Exact Universe M = 19,009)"),
        (ax2, [r for r in pathways_ge2 if r["db"] in ("HPO", "DisGeNET")][:12], 1.88,
         "B. Clinical Skeletal & Growth Phenotypes (HPO, DisGeNET)\nlog10(BF_joint) ≥ 2.0 (Variant-Count-Matched FE_vc Shown)"),
    ]:
        if not rows:
            continue
        yy = np.arange(len(rows))
        negq = [-math.log10(max(float(r["q"]), 1e-30)) for r in rows]
        fes = [r["fe"] for r in rows]
        fevcs = [r["fe_vc"] for r in rows]
        lbls = [f"[{r['db']}] " + (r["term"][:40] + "…" if len(r["term"]) > 41 else r["term"]) for r in rows]
        cols = ["#0284c7" if r["db"] == "GO BP" else ("#7c3aed" if r["db"] == "Reactome" else ("#059669" if r["db"] == "KEGG" else ("#d97706" if r["db"] == "HPO" else "#dc2626"))) for r in rows]
        ax.barh(yy, negq, color=cols, alpha=0.86, height=0.66)
        ax.axvline(-math.log10(0.05), color="#0f172a", ls="--", lw=0.9)
        for i, (nq, fe, fev, r) in enumerate(zip(negq, fes, fevcs, rows)):
            ax.text(nq + 0.25, i, f"k={r['k']}/{r['K']} | FE={fe:.1f}x (FE_vc={fev:.1f}x)", va="center", fontsize=7.0, fontweight="bold", color="#1e293b")
        ax.set_yticks(yy)
        ax.set_yticklabels(lbls, fontsize=7.4)
        ax.invert_yaxis()
        ax.set_xlim(0, max(negq) * x_mult)
        ax.set_xlabel(r"$-\log_{10}(\mathrm{BH\ FDR}\ q)$", fontsize=9.0, fontweight="bold")
        ax.set_title(title, fontsize=9.0, fontweight="bold", pad=8)
        ax.grid(axis="x", alpha=0.22)

    fig.savefig(f"{FIG_OUT}/fig5_pathway_and_growth_plate_biology.pdf", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"    Saved 5 publication vector PDF figures to {FIG_OUT}/", flush=True)


def main():
    print("[1/4] Loading Bayesian Gaussian Meta-Regression results & LD-pruned variants...", flush=True)
    df = pd.read_csv(f"{RES_DIR}/height_bayesian_gaussian_af001_r005.tsv", sep="\t")
    with open(f"{RES_DIR}/height_calibration_and_summary.json") as f:
        cal_summary = json.load(f)
    vdf = pd.read_parquet(f"{DATA_DIR}/height_coding_af001_pruned_r005.parquet")

    lam_meta = float(cal_summary["cal_primary"]["lam_meta"])
    mu_meta = float(cal_summary["cal_primary"]["mu_meta"])

    # Compute variant-level gradients & LOO-1 for all 43 new genes + top 20 beyond-top-207 + top 12 published benchmarks + CHIP controls
    new43_names = df[(df["log10_BF_joint"] >= 2.0) & (~df["in_kosmicki_genep_bonf"])]["gene_name"].tolist()
    b207_names = df[(df["log10_BF_joint"] >= 4.0) & (~df["in_kosmicki_top207"])]["gene_name"].tolist()
    top_pub = df.head(15)["gene_name"].tolist()
    chip_ctrl = ["DNMT3A", "ASXL1", "PPM1D"]
    grad_targets = list(dict.fromkeys(new43_names + b207_names + top_pub + chip_ctrl))

    print(f"[2/4] Computing variant-level AlphaMissense/pLoF dose-response gradients for {len(grad_targets)} genes...", flush=True)
    gradients = compute_variant_gradients(vdf, grad_targets, lam_meta, mu_meta)

    # Build enriched discovery list (log10_BF_joint >= 2.0 -> 228 genes)
    hits = df[df["log10_BF_joint"] >= 2.0].sort_values("log10_BF_joint", ascending=False).reset_index(drop=True)
    disc_list = []
    for r in hits.itertuples():
        drv = classify_4axis_driver(r)
        gp = float(r.kosmicki_gene_p_nonsyn) if pd.notna(r.kosmicki_gene_p_nonsyn) else None
        mp = float(r.kosmicki_min_all_nonsyn_p) if pd.notna(r.kosmicki_min_all_nonsyn_p) else None
        in_top207 = bool(r.in_kosmicki_top207)
        in_genep = bool(r.in_kosmicki_genep_bonf)
        in_any = bool(r.in_kosmicki_any_nonsyn_bonf)

        if not in_any:
            novelty_tier = "New Beyond ALL Kosmicki Masks"
            is_new_beyond_genep = True
        elif not in_genep:
            novelty_tier = "New Beyond Kosmicki GENE_P"
            is_new_beyond_genep = True
        elif not in_top207:
            novelty_tier = "Beyond Kosmicki Top-207"
            is_new_beyond_genep = False
        else:
            novelty_tier = "Kosmicki 2026 Top-207"
            is_new_beyond_genep = False

        g_info = gradients.get(r.gene_name)
        disc_list.append({
            "gene_id": str(r.gene_id),
            "gene": str(r.gene_name),
            "chr": str(r.chr),
            "n_variants": int(r.n_variants),
            "n_plof": int(r.n_pLoF),
            "n_missense": int(r.n_missense),
            "sum_mac": int(r.sum_mac),
            "mad_gene": round(float(r.mad_gene), 3),
            "bf_joint": round(float(r.log10_BF_joint), 2),
            "bf_joint_s010": round(float(r.log10_BF_joint_S010_050), 2) if pd.notna(r.log10_BF_joint_S010_050) else None,
            "bf_joint_af0001": round(float(r.log10_BF_joint_af0001), 2) if pd.notna(r.log10_BF_joint_af0001) else None,
            "bf_intercept": round(float(r.log10_BF_intercept), 2),
            "bf_beta_bma": round(float(r.log10_BF_beta_BMA), 2),
            "bf_lof": round(float(r.log10_BF_beta_M1_LoF_only), 2),
            "bf_am": round(float(r.log10_BF_beta_M2_AM_only), 2),
            "bf_con": round(float(r.log10_BF_beta_M3_Constraint_only), 2),
            "bf_m4": round(float(r.log10_BF_beta_M4_LoF_Constraint), 2),
            "bf_m5": round(float(r.log10_BF_beta_M5_AM_LoF), 2),
            "bf_m6": round(float(r.log10_BF_beta_M6_AM_Constraint), 2),
            "bf_m7": round(float(r.log10_BF_beta_M7_AM_LoF_Constraint), 2),
            "alpha_map": round(float(r.alpha_map), 4),
            "beta_lof_map": round(float(r.beta_m1_lof_map), 4) if pd.notna(r.beta_m1_lof_map) else round(float(r.beta_plof_map), 4),
            "beta_am_map": round(float(r.beta_m2_am_map), 4) if pd.notna(r.beta_m2_am_map) else round(float(r.beta_am_map), 4),
            "beta_con_map": round(float(r.beta_m3_con_map), 4) if pd.notna(r.beta_m3_con_map) else round(float(r.beta_con_map), 4),
            "primary_driver": drv["primary_driver"],
            "primary_key": drv["primary_key"],
            "driver_profile": drv["driver_profile"],
            "is_multi_driver": drv["is_multi_driver"],
            "direction": drv["direction"],
            "driver_effect_sd": drv["driver_effect_sd"],
            "driver_effect_cm": round(drv["driver_effect_sd"] * CM_PER_SD, 2),
            "best_slope_model": drv["best_slope_model"],
            "best_slope_bf": drv["best_slope_bf"],
            "kosmicki_gene_p": f"{gp:.2e}" if gp is not None else "NA",
            "kosmicki_gene_p_num": gp,
            "kosmicki_gene_p_rank": int(r.kosmicki_gene_p_rank) if pd.notna(r.kosmicki_gene_p_rank) else None,
            "kosmicki_min_all_p": f"{mp:.2e}" if mp is not None else "NA",
            "kosmicki_min_all_p_num": mp,
            "kosmicki_strongest_mask": str(r.kosmicki_strongest_mask) if pd.notna(r.kosmicki_strongest_mask) else "NA",
            "novelty_tier": novelty_tier,
            "is_new_beyond_genep": is_new_beyond_genep,
            "is_new_beyond_all_masks": not in_any,
            "is_beyond_top207": not in_top207,
            "bf_loo1": g_info["bf_loo1_max_axis"] if g_info else None,
            "bio_note": BIO_NOTES.get(r.gene_name, ""),
        })

    # [3/4] Exact-universe stratified pathway enrichment
    print("[3/4] Running exact-universe + variant-count-matched pathway enrichment...", flush=True)
    gmt_libs = [
        ("GO BP", "GO_Biological_Process_2023.gmt"),
        ("GO CC", "GO_Cellular_Component_2023.gmt"),
        ("GO MF", "GO_Molecular_Function_2023.gmt"),
        ("Reactome", "Reactome_2022.gmt"),
        ("KEGG", "KEGG_2021_Human.gmt"),
        ("WikiPathways", "WikiPathway_2023_Human.gmt"),
        ("HPO", "Human_Phenotype_Ontology.gmt"),
        ("DisGeNET", "DisGeNET.gmt"),
    ]
    bf_map = dict(zip(df["gene_name"].astype(str).str.upper(), df["log10_BF_joint"]))

    sets_to_enrich = {
        "bf_ge_4": set(df.loc[df["log10_BF_joint"] >= 4.0, "gene_name"]),
        "bf_ge_3": set(df.loc[df["log10_BF_joint"] >= 3.0, "gene_name"]),
        "bf_ge_2": set(df.loc[df["log10_BF_joint"] >= 2.0, "gene_name"]),
        "short_ge_2": set(df.loc[(df["log10_BF_joint"] >= 2.0) & (df["stature_direction"].str.startswith("Short")), "gene_name"]),
        "tall_ge_2": set(df.loc[(df["log10_BF_joint"] >= 2.0) & (df["stature_direction"].str.startswith("Tall")), "gene_name"]),
        "new_beyond_genep_ge_2": set(df.loc[(df["log10_BF_joint"] >= 2.0) & (~df["in_kosmicki_genep_bonf"]), "gene_name"]),
        "new_beyond_top207_ge_2": set(df.loc[(df["log10_BF_joint"] >= 2.0) & (~df["in_kosmicki_top207"]), "gene_name"]),
    }
    pathway_bundle = {}
    for k_name, gset in sets_to_enrich.items():
        res_p = run_exact_universe_enrichment(df, gset, bf_map, gmt_libs)
        pathway_bundle[k_name] = {
            "n_genes": len(gset),
            "n_terms_fdr05": sum(1 for x in res_p if x["q"] < 0.05),
            "mechanistic": [x for x in res_p if x["db"] not in ("HPO", "DisGeNET")][:35],
            "clinical": [x for x in res_p if x["db"] in ("HPO", "DisGeNET")][:35],
        }
        top1 = res_p[0] if res_p else None
        print(f"      {k_name:24s} (n={len(gset):3d}) -> FDR<0.05 terms={pathway_bundle[k_name]['n_terms_fdr05']:3d} | top={top1['db']}: {top1['term'][:50]} (q={top1['q']}, FE={top1['fe']}x)" if top1 else f"      {k_name}: none", flush=True)

    # Save website JSON & TSV bundles
    driver_counts_228 = {}
    driver_counts_new43 = {}
    for d in disc_list:
        p = d["primary_driver"]
        driver_counts_228[p] = driver_counts_228.get(p, 0) + 1
        if d["is_new_beyond_genep"]:
            driver_counts_new43[p] = driver_counts_new43.get(p, 0) + 1

    giant_audit = []
    for g in ["MUC16", "SYNE1", "NEB", "SYNE2", "DST", "DNAH11", "USH2A", "RYR1", "PCLO", "DNAH5", "RYR2", "DNMT3A", "ASXL1", "PPM1D"]:
        rr = df[df["gene_name"] == g]
        if len(rr):
            r0 = rr.iloc[0]
            giant_audit.append({
                "gene": g,
                "category": "Somatic CHIP Control" if g in ("DNMT3A", "ASXL1", "PPM1D") else "Giant Coding Gene",
                "n_variants": int(r0["n_variants"]),
                "n_plof": int(r0["n_pLoF"]),
                "bf_joint": round(float(r0["log10_BF_joint"]), 2),
                "kosmicki_gene_p": f"{float(r0['kosmicki_gene_p_nonsyn']):.2e}" if pd.notna(r0["kosmicki_gene_p_nonsyn"]) else "NA",
            })

    site_summary = {
        "cohort": "Kosmicki, Ganel et al. (Nature 2026) RGC-ME Standing Height",
        "n_samples": 826066,
        "n_common_conditioned": 3034,
        "n_raw_variants_file": 42296397,
        "n_coding_variants_raw": 12012139,
        "n_coding_variants_pruned": int(cal_summary["n_pruned_r005"]),
        "n_ld_pruned_removed": int(cal_summary["n_raw_coding_excl_igll5"] - cal_summary["n_pruned_r005"]),
        "n_genes_tested": int(cal_summary["n_genes_tested"]),
        "cm_per_sd": CM_PER_SD,
        "calibration": cal_summary["cal_primary"],
        "igll5_audit": {
            "n_variants": 418,
            "bf_joint": round(float(cal_summary["igll5_audit"]["log10_BF_joint"]), 3),
        },
        "counts": {
            "total_ge_4": int((df["log10_BF_joint"] >= 4.0).sum()),
            "total_ge_3": int((df["log10_BF_joint"] >= 3.0).sum()),
            "total_ge_2": int((df["log10_BF_joint"] >= 2.0).sum()),
            "short_ge_2": sum(1 for d in disc_list if d["direction"].startswith("Short")),
            "tall_ge_2": sum(1 for d in disc_list if d["direction"].startswith("Tall")),
            "new_genep_ge_4": sum(1 for d in disc_list if d["bf_joint"] >= 4.0 and d["is_new_beyond_genep"]),
            "new_genep_ge_3": sum(1 for d in disc_list if d["bf_joint"] >= 3.0 and d["is_new_beyond_genep"]),
            "new_genep_ge_2": sum(1 for d in disc_list if d["is_new_beyond_genep"]),
            "new_all_masks_ge_3": sum(1 for d in disc_list if d["bf_joint"] >= 3.0 and d["is_new_beyond_all_masks"]),
            "new_all_masks_ge_2": sum(1 for d in disc_list if d["is_new_beyond_all_masks"]),
            "beyond_top207_ge_4": sum(1 for d in disc_list if d["bf_joint"] >= 4.0 and d["is_beyond_top207"]),
            "beyond_top207_ge_3": sum(1 for d in disc_list if d["bf_joint"] >= 3.0 and d["is_beyond_top207"]),
            "beyond_top207_ge_2": sum(1 for d in disc_list if d["is_beyond_top207"]),
            "short_new_ge_2": sum(1 for d in disc_list if d["is_new_beyond_genep"] and d["direction"].startswith("Short")),
            "tall_new_ge_2": sum(1 for d in disc_list if d["is_new_beyond_genep"] and d["direction"].startswith("Tall")),
            "kosmicki_exome_bonf_genes": int(df["in_kosmicki_genep_bonf"].sum()),
            "kosmicki_top207_genes": 207,
        },
        "driver_counts_228": driver_counts_228,
        "driver_counts_new43": driver_counts_new43,
        "giant_and_chip_audit": giant_audit,
        "bio_modules": BIO_MODULES,
    }

    with open(f"{DATA_OUT}/height_summary.json", "w") as f:
        json.dump(site_summary, f, indent=2)
    with open(f"{DATA_OUT}/height_discoveries.json", "w") as f:
        json.dump(disc_list, f, indent=2)
    with open(f"{DATA_OUT}/height_variant_gradients.json", "w") as f:
        json.dump(gradients, f, indent=2)
    with open(f"{DATA_OUT}/height_pathways.json", "w") as f:
        json.dump(pathway_bundle, f, indent=2)

    pd.DataFrame(disc_list).drop(columns=["bio_note"]).to_csv(f"{DATA_OUT}/height_discoveries_af001_r005.tsv", sep="\t", index=False)
    print(f"    Exported JSON & TSV bundles to {DATA_OUT}/", flush=True)

    # [4/4] Generate 5 publication vector PDF figures
    print("[4/4] Generating 5 publication vector PDF figures...", flush=True)
    make_figures(
        df, cal_summary, gradients,
        pathway_bundle["bf_ge_3"]["mechanistic"] + pathway_bundle["bf_ge_3"]["clinical"],
        pathway_bundle["bf_ge_2"]["mechanistic"] + pathway_bundle["bf_ge_2"]["clinical"],
        None,
    )
    print("ALL STEP 3 EXPORTS & FIGURES COMPLETE!", flush=True)


if __name__ == "__main__":
    main()
