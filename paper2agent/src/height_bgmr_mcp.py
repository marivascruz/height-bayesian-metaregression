#!/usr/bin/env python3
"""
Paper2Agent MCP Server: Standing Height Exact Bayesian Gaussian Meta-Regression (N = 826,066 Exomes)
Paper: "Exact Bayesian Gaussian Meta-Regression of 826,066 Exomes Uncovers 43 New Standing Height Genes"
       (Manuel A. Rivas, Stanford University)
Portal: https://marivascruz.github.io/height-bayesian-metaregression/
Repo:   https://github.com/marivascruz/height-bayesian-metaregression
"""

from __future__ import annotations

import argparse
import inspect
import json
import math
import os
import sys
import urllib.request
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional

SERVER_NAME = "height-bgmr-paper2agent"
SERVER_VERSION = "1.0.0"
PROTOCOL_VERSION = "2024-11-05"

SITE_BASE_URL = "https://marivascruz.github.io/height-bayesian-metaregression"
REPO_URL = "https://github.com/marivascruz/height-bayesian-metaregression"
PACKAGE_URL = "https://github.com/marivascruz/gaussian-metaregression"
MANUSCRIPT_PDF_URL = f"{SITE_BASE_URL}/docs/height_bayesian_metaregression_manuscript.pdf"

LOCAL_DATA_CANDIDATES = [
    Path(os.environ.get("PAPER2AGENT_DATA_DIR", "")) if os.environ.get("PAPER2AGENT_DATA_DIR") else None,
    Path(__file__).resolve().parents[2] / "docs" / "data",
    Path(__file__).resolve().parents[2] / "public" / "data",
]
CACHE_DIR = Path.home() / ".cache" / "rivas-paper2agent" / "height-bayesian-metaregression"

PAPER_ABSTRACT = (
    "Applying exact closed-form conjugate Bayesian Gaussian meta-regression across 11.92 million "
    "LD-pruned rare coding variants (AAF <= 10^-3, |r| <= 0.05) in 19,009 genes from 826,066 standing "
    "height exomes (Kosmicki, Ganel et al., Nature 2026), we maintain tight null calibration across "
    "giant-gene and somatic CHIP negative controls (median log10 BF_joint = -1.01), identify 228 "
    "bidirectional standing height genes (166 height-decreasing, 62 height-increasing at log10 BF_joint >= 2.0), "
    "and uncover 43 new height genes missed by Kosmicki GENE_P_NonSyn (23 missed by all 70+ published masks; "
    "12 primary discoveries at log10 BF_joint >= 3.0). Multi-scale effect-size benchmarking against ACAN "
    "(1.0 SD ~ 8.0 cm) resolves six physiological axes spanning tall-stature brakes (SMAD3, SOCS2, GDF11, CDKN1B), "
    "linker-histone chromatin compaction (H1-10, HP1BP3, TLK2), and growth-plate ECM (CHSY1, COLGALT1, RFLNA)."
)

_MEM_CACHE: Dict[str, Any] = {}


def _load_json(rel_path: str) -> Any:
    if rel_path in _MEM_CACHE:
        return _MEM_CACHE[rel_path]
    for base in LOCAL_DATA_CANDIDATES:
        if base and (base / rel_path).is_file():
            data = json.loads((base / rel_path).read_text(encoding="utf-8"))
            _MEM_CACHE[rel_path] = data
            return data
    cache_file = CACHE_DIR / rel_path
    if cache_file.is_file():
        data = json.loads(cache_file.read_text(encoding="utf-8"))
        _MEM_CACHE[rel_path] = data
        return data
    url = f"{SITE_BASE_URL}/data/{rel_path}"
    cache_file.parent.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(url, headers={"User-Agent": f"{SERVER_NAME}/{SERVER_VERSION}"})
    with urllib.request.urlopen(req, timeout=20) as resp:
        raw = resp.read().decode("utf-8")
    cache_file.write_text(raw, encoding="utf-8")
    data = json.loads(raw)
    _MEM_CACHE[rel_path] = data
    return data


# =========================================================================
# PAPER2AGENT SCIENTIFIC TOOLS
# =========================================================================

def get_height_study_summary() -> Dict[str, Any]:
    """Return full Standing Height N=826,066 BGMR calibration, counts, giant-gene/CHIP/IGLL5 audits, and 6 bio modules."""
    return _load_json("height_summary.json")


def query_height_discoveries(
    gene: Optional[str] = None,
    direction: str = "all",
    new_only: bool = False,
    all_mask_missed_only: bool = False,
    primary_driver: Optional[str] = None,
    min_bf: float = 2.0,
    limit: int = 30,
) -> Dict[str, Any]:
    """Query all 228 bidirectional standing height genes with 4-axis BFs, SD/cm effect sizes, and Kosmicki cross-reference.

    Args:
        gene: Optional gene symbol filter (case-insensitive).
        direction: One of 'all', 'short', 'tall'.
        new_only: If true, return only the 43 genes missed by Kosmicki GENE_P_NonSyn.
        all_mask_missed_only: If true, return only the 23 genes missed across all 70+ published Kosmicki masks.
        primary_driver: Optional substring filter ('Intercept', 'pLoF', 'AlphaMissense', 'Constraint').
        min_bf: Minimum omnibus log10(BF_joint) threshold (default 2.0).
        limit: Maximum number of genes to return.
    """
    rows = list(_load_json("height_discoveries.json"))
    if gene:
        gq = gene.strip().upper()
        exact = [r for r in rows if r["gene"].upper() == gq]
        rows = exact if exact else [r for r in rows if gq in r["gene"].upper()]
    d = direction.strip().lower()
    if d == "short":
        rows = [r for r in rows if "short" in str(r.get("direction", "")).lower()]
    elif d == "tall":
        rows = [r for r in rows if "tall" in str(r.get("direction", "")).lower()]
    if new_only:
        rows = [r for r in rows if bool(r.get("new_beyond_genep")) or bool(r.get("is_new_beyond_genep"))]
    if all_mask_missed_only:
        rows = [r for r in rows if bool(r.get("new_beyond_all_masks")) or bool(r.get("is_new_all_masks"))]
    if primary_driver:
        pq = primary_driver.strip().lower()
        rows = [r for r in rows if pq in str(r.get("primary_driver", "")).lower()]
    rows = [r for r in rows if float(r.get("bf_joint", -99)) >= float(min_bf)]
    rows.sort(key=lambda r: float(r.get("bf_joint", -99)), reverse=True)
    cap = max(1, min(int(limit), 230))
    return {"total_matching": len(rows), "returned": min(len(rows), cap), "discoveries": rows[:cap]}


def get_gene_variant_gradient(gene: str) -> Dict[str, Any]:
    """Retrieve the variant-level pathogenicity/MAC effect-size gradient for any of the 81 profiled standing height genes.

    Args:
        gene: HGNC gene symbol (e.g., 'H1-10', 'SMAD3', 'CHSY1', 'HP1BP3', 'TLK2', 'GDF11', 'SOCS2', 'TET2', 'NPR2').
    """
    vg = _load_json("height_variant_gradients.json")
    gq = gene.strip().upper()
    key_map = {k.upper(): k for k in vg.keys()}
    if gq not in key_map:
        return {
            "found": False,
            "gene": gene,
            "available_count": len(vg),
            "sample_available": list(vg.keys())[:25],
        }
    k = key_map[gq]
    return {"found": True, "gene": k, "gradient": vg[k]}


def query_height_pathways(subset: str = "bf_ge_2", limit: int = 15) -> Dict[str, Any]:
    """Query exact-universe and variant-count-matched (FE_vc) standing height pathway enrichments.

    Args:
        subset: One of 'bf_ge_4', 'bf_ge_3', 'bf_ge_2', 'short_ge_2', 'tall_ge_2', 'new_beyond_genep_ge_2', 'new_beyond_top207_ge_2'.
        limit: Maximum number of terms to return.
    """
    pw = _load_json("height_pathways.json")
    if subset not in pw:
        return {"error": f"Unknown subset '{subset}'. Valid keys: {list(pw.keys())}"}
    items = pw[subset]
    cap = max(1, min(int(limit), 50))
    return {"subset": subset, "count": len(items) if isinstance(items, list) else 1, "pathways": items[:cap] if isinstance(items, list) else items}


def get_physiological_axes() -> Dict[str, Any]:
    """Return the six physiological stature axes synthesizing newly rescued standing height genes."""
    s = _load_json("height_summary.json")
    return {"n_modules": len(s.get("bio_modules", [])), "bio_modules": s.get("bio_modules", [])}


def compute_conjugate_bgmr_gene(
    betas: List[float],
    ses: List[float],
    is_plof: List[int],
    am_probs: List[float],
    lam_meta: float = 1.06113,
    mu_meta: float = -0.001211,
    prior_sd: float = 0.50,
) -> Dict[str, Any]:
    """Compute exact closed-form conjugate Bayesian Gaussian Meta-Regression (BGMR) atomic Bayes factors on variant stats.

    Args:
        betas: Single-variant effect sizes in SD units.
        ses: Single-variant standard errors (> 0).
        is_plof: Binary indicator list (1 = pLoF, 0 = missense/inframe).
        am_probs: AlphaMissense probabilities in [0, 1] (use 0.0 for pLoFs).
        lam_meta: Cohort robust dispersion factor (Standing Height default 1.06113).
        mu_meta: Cohort bulk centering offset in SD (Standing Height default -0.001211).
        prior_sd: Gaussian prior SD on intercept/slopes (paper grid {0.25, 0.50, 1.00}).
    """
    n = len(betas)
    if n < 3 or len(ses) != n or len(is_plof) != n or len(am_probs) != n:
        return {"error": "betas, ses, is_plof, and am_probs must have equal length >= 3"}
    ws = [1.0 / max(lam_meta * (float(se) ** 2), 1e-12) for se in ses]
    bs = [float(b) - float(mu_meta) for b in betas]
    sum_w = sum(ws)
    p0 = 1.0 / (float(prior_sd) ** 2)

    # Intercept model (orthogonal after precision centering of covariates)
    r_int = sum(w * b for w, b in zip(ws, bs))
    ln_bf_int = 0.5 * (r_int ** 2) / (sum_w + p0) - 0.5 * math.log(1.0 + sum_w / p0)
    alpha_map = r_int / (sum_w + p0)

    def _single_slope_bf(raw_x: List[float]) -> Dict[str, float]:
        x_bar = sum(w * x for w, x in zip(ws, raw_x)) / sum_w
        xc = [x - x_bar for x in raw_x]
        h = sum(w * (x ** 2) for w, x in zip(ws, xc))
        if h <= 1e-12:
            return {"log10_bf": 0.0, "beta_map_sd": 0.0, "beta_map_cm": 0.0}
        r = sum(w * x * b for w, x, b in zip(ws, xc, bs))
        ln_bf = 0.5 * (r ** 2) / (h + p0) - 0.5 * math.log(1.0 + h / p0)
        bmap = r / (h + p0)
        return {
            "log10_bf": round(ln_bf / math.log(10.0), 4),
            "beta_map_sd": round(bmap, 4),
            "beta_map_cm": round(bmap * 8.0, 2),
        }

    x_lof = [float(int(v)) for v in is_plof]
    x_am = [0.0 if int(lof) == 1 else -math.log(1.0 - min(max(float(a), 0.01), 0.99)) for lof, a in zip(is_plof, am_probs)]

    res_lof = _single_slope_bf(x_lof)
    res_am = _single_slope_bf(x_am)
    return {
        "n_variants": n,
        "cm_per_sd": 8.0,
        "baseline_intercept": {
            "log10_bf": round(ln_bf_int / math.log(10.0), 4),
            "alpha_map_sd": round(alpha_map, 4),
            "alpha_map_cm": round(alpha_map * 8.0, 2),
        },
        "slope_pLoF_M1": res_lof,
        "slope_AlphaMissense_M2": res_am,
    }


RESOURCES: Dict[str, Dict[str, Any]] = {
    "paper://height/metadata": {
        "name": "Standing Height BGMR Paper Metadata",
        "mimeType": "application/json",
        "description": "Paper2Agent metadata, manuscript PDF URL, and bgmr software links.",
        "loader": lambda: {
            "title": "Exact Bayesian Gaussian Meta-Regression of 826,066 Exomes Uncovers 43 New Standing Height Genes",
            "author": "Manuel A. Rivas",
            "affiliation": "Department of Biomedical Data Science, Stanford University",
            "portal_url": SITE_BASE_URL,
            "manuscript_pdf_url": MANUSCRIPT_PDF_URL,
            "repository_url": REPO_URL,
            "package_url": PACKAGE_URL,
        },
    },
    "paper://height/abstract": {
        "name": "Manuscript Abstract",
        "mimeType": "text/plain",
        "description": "Full abstract of the 11-page Standing Height BGMR manuscript.",
        "loader": lambda: PAPER_ABSTRACT,
    },
    "paper://height/summary": {
        "name": "Calibration & Discovery Summary",
        "mimeType": "application/json",
        "description": "Full calibration, giant-gene/CHIP/IGLL5 audits, and discovery tier counts.",
        "loader": lambda: _load_json("height_summary.json"),
    },
    "paper://height/bio-modules": {
        "name": "Six Physiological Axes of Human Stature",
        "mimeType": "application/json",
        "description": "Structured synthesis of newly rescued stature genes across six biological modules.",
        "loader": lambda: _load_json("height_summary.json").get("bio_modules", []),
    },
}

PROMPTS: Dict[str, Dict[str, Any]] = {
    "benchmark_gene_against_acan": {
        "description": "Benchmark a standing height gene's effect size (SD and cm) and variant gradient against ACAN.",
        "arguments": [{"name": "gene", "description": "HGNC gene symbol (e.g., H1-10, HP1BP3, GDF11, SOCS2, SMAD3)", "required": True}],
        "builder": lambda args: (
            f"Call `query_height_discoveries(gene='{args.get('gene', 'H1-10')}')` and "
            f"`get_gene_variant_gradient(gene='{args.get('gene', 'H1-10')}')`. Report its 4-axis Bayes factors, "
            "effect size in SD and cm (1.0 SD ~ 8.0 cm), Kosmicki GENE_P comparison, and biological axis."
        ),
    },
    "explore_new_tall_brakes": {
        "description": "List all newly rescued height-increasing (Tall +) growth brakes missed by Kosmicki GENE_P.",
        "arguments": [],
        "builder": lambda args: (
            "Call `query_height_discoveries(direction='tall', new_only=True, limit=30)` and "
            "`get_physiological_axes()` to summarize newly discovered tall-stature growth brakes such as SMAD3, SOCS2, GDF11, and CDKN1B."
        ),
    },
    "run_bgmr_on_gene": {
        "description": "Guide running exact closed-form conjugate BGMR on user-provided quantitative exome summary statistics.",
        "arguments": [],
        "builder": lambda args: (
            "Use `compute_conjugate_bgmr_gene(betas, ses, is_plof, am_probs)` to evaluate exact analytical "
            "log10 Bayes factors for baseline intercept, pLoF slope, and AlphaMissense slope."
        ),
    },
}

TOOLS: Dict[str, Callable[..., Any]] = {
    "get_height_study_summary": get_height_study_summary,
    "query_height_discoveries": query_height_discoveries,
    "get_gene_variant_gradient": get_gene_variant_gradient,
    "query_height_pathways": query_height_pathways,
    "get_physiological_axes": get_physiological_axes,
    "compute_conjugate_bgmr_gene": compute_conjugate_bgmr_gene,
}


def _py_type_to_schema(ann: Any) -> Dict[str, Any]:
    s = str(ann)
    if "List[float]" in s or "list[float]" in s:
        return {"type": "array", "items": {"type": "number"}}
    if "List[int]" in s or "list[int]" in s:
        return {"type": "array", "items": {"type": "integer"}}
    if ann is bool or "bool" in s:
        return {"type": "boolean"}
    if ann is int or ("int" in s and "float" not in s):
        return {"type": "integer"}
    if ann is float or "float" in s:
        return {"type": "number"}
    return {"type": "string"}


def _tool_descriptor(name: str, fn: Callable[..., Any]) -> Dict[str, Any]:
    sig = inspect.signature(fn)
    props: Dict[str, Any] = {}
    req: List[str] = []
    for pname, param in sig.parameters.items():
        props[pname] = _py_type_to_schema(param.annotation)
        if param.default is inspect.Parameter.empty:
            req.append(pname)
        elif param.default is not None:
            props[pname]["default"] = param.default
    doc = (inspect.getdoc(fn) or "").strip()
    return {
        "name": name,
        "description": doc.splitlines()[0] if doc else name,
        "inputSchema": {"type": "object", "properties": props, "required": req},
    }


def _handle_rpc(msg: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    method, req_id, params = msg.get("method"), msg.get("id"), (msg.get("params") or {})
    if method == "notifications/initialized":
        return None
    if method == "ping":
        return {"jsonrpc": "2.0", "id": req_id, "result": {}}
    if method == "initialize":
        return {
            "jsonrpc": "2.0",
            "id": req_id,
            "result": {
                "protocolVersion": params.get("protocolVersion", PROTOCOL_VERSION),
                "capabilities": {"tools": {}, "resources": {}, "prompts": {}},
                "serverInfo": {"name": SERVER_NAME, "version": SERVER_VERSION},
            },
        }
    if method == "tools/list":
        return {"jsonrpc": "2.0", "id": req_id, "result": {"tools": [_tool_descriptor(n, fn) for n, fn in TOOLS.items()]}}
    if method == "tools/call":
        tname = params.get("name")
        if tname not in TOOLS:
            return {"jsonrpc": "2.0", "id": req_id, "error": {"code": -32601, "message": f"Unknown tool: {tname}"}}
        try:
            res = TOOLS[tname](**(params.get("arguments") or {}))
            return {"jsonrpc": "2.0", "id": req_id, "result": {"content": [{"type": "text", "text": json.dumps(res, indent=2)}], "isError": False}}
        except Exception as exc:
            return {"jsonrpc": "2.0", "id": req_id, "result": {"content": [{"type": "text", "text": f"Tool error: {exc}"}], "isError": True}}
    if method == "resources/list":
        return {"jsonrpc": "2.0", "id": req_id, "result": {"resources": [{"uri": u, "name": m["name"], "mimeType": m["mimeType"], "description": m["description"]} for u, m in RESOURCES.items()]}}
    if method == "resources/read":
        uri = params.get("uri")
        if uri not in RESOURCES:
            return {"jsonrpc": "2.0", "id": req_id, "error": {"code": -32602, "message": f"Unknown resource: {uri}"}}
        m = RESOURCES[uri]
        val = m["loader"]()
        text = val if isinstance(val, str) else json.dumps(val, indent=2)
        return {"jsonrpc": "2.0", "id": req_id, "result": {"contents": [{"uri": uri, "mimeType": m["mimeType"], "text": text}]}}
    if method == "prompts/list":
        return {"jsonrpc": "2.0", "id": req_id, "result": {"prompts": [{"name": k, "description": v["description"], "arguments": v["arguments"]} for k, v in PROMPTS.items()]}}
    if method == "prompts/get":
        pname = params.get("name")
        if pname not in PROMPTS:
            return {"jsonrpc": "2.0", "id": req_id, "error": {"code": -32602, "message": f"Unknown prompt: {pname}"}}
        text = PROMPTS[pname]["builder"](params.get("arguments") or {})
        return {"jsonrpc": "2.0", "id": req_id, "result": {"description": PROMPTS[pname]["description"], "messages": [{"role": "user", "content": {"type": "text", "text": text}}]}}
    if req_id is None:
        return None
    return {"jsonrpc": "2.0", "id": req_id, "error": {"code": -32601, "message": f"Method not found: {method}"}}


def _run_stdio_loop() -> None:
    buf_in, buf_out = sys.stdin.buffer, sys.stdout.buffer
    while True:
        line = buf_in.readline()
        if not line:
            break
        stripped = line.strip()
        if not stripped:
            continue
        use_cl = False
        if stripped.lower().startswith(b"content-length:"):
            use_cl = True
            length = int(stripped.split(b":", 1)[1].strip())
            while True:
                hdr = buf_in.readline()
                if not hdr or hdr in (b"\r\n", b"\n"):
                    break
            body = buf_in.read(length)
        else:
            body = stripped
        try:
            msg = json.loads(body.decode("utf-8"))
        except Exception:
            continue
        resp = _handle_rpc(msg)
        if resp is not None:
            payload = json.dumps(resp).encode("utf-8")
            buf_out.write((f"Content-Length: {len(payload)}\r\n\r\n".encode("ascii") + payload) if use_cl else (payload + b"\n"))
            buf_out.flush()


def _run_self_test() -> Dict[str, Any]:
    s = get_height_study_summary()
    assert s["n_samples"] == 826066 and s["n_genes_tested"] == 19009
    all_d = query_height_discoveries(limit=230)
    assert all_d["total_matching"] == 228
    h1 = get_gene_variant_gradient("H1-10")
    assert h1["found"] is True
    bgmr = compute_conjugate_bgmr_gene(
        betas=[-0.9, -0.8, -0.7, -0.02, 0.01, -0.01, 0.02, 0.00],
        ses=[0.18] * 8,
        is_plof=[1, 1, 1, 0, 0, 0, 0, 0],
        am_probs=[0.0, 0.0, 0.0, 0.1, 0.12, 0.08, 0.15, 0.11],
    )
    assert bgmr["slope_pLoF_M1"]["log10_bf"] > 2.0
    return {
        "server": SERVER_NAME,
        "status": "PASSED",
        "checks": {
            "n_samples": s["n_samples"],
            "n_genes_tested": s["n_genes_tested"],
            "n_bidirectional_discoveries": all_d["total_matching"],
            "h1_10_gradient_found": h1["found"],
            "live_bgmr_plof_log10BF": bgmr["slope_pLoF_M1"]["log10_bf"],
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Paper2Agent MCP server for Standing Height BGMR.")
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--describe", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        print(json.dumps(_run_self_test(), indent=2))
        return
    if args.describe:
        print(json.dumps({
            "server": SERVER_NAME,
            "version": SERVER_VERSION,
            "tools": [_tool_descriptor(n, fn) for n, fn in TOOLS.items()],
            "resources": list(RESOURCES.keys()),
            "prompts": list(PROMPTS.keys()),
        }, indent=2))
        return
    _run_stdio_loop()


if __name__ == "__main__":
    main()
