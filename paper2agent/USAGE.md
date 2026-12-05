# Paper2Agent MCP Server — Standing Height Bayesian Gaussian Meta-Regression

Turns **"Exact Bayesian Gaussian Meta-Regression of 826,066 Exomes Uncovers 43 New Standing Height Genes"** ([Interactive Portal](https://marivascruz.github.io/height-bayesian-metaregression/) · [Manuscript PDF](https://marivascruz.github.io/height-bayesian-metaregression/docs/height_bayesian_metaregression_manuscript.pdf)) into an interactive, verified **Model Context Protocol (MCP)** research agent following the Stanford Paper2Agent architecture.

Zero mandatory third-party packages are required — Python 3.9+ runs the full MCP JSON-RPC 2.0 server out of the box and automatically caches live data from `https://marivascruz.github.io/height-bayesian-metaregression/data/` if run outside a local clone.

---

## Quick Start

### 1. One-Line Install into Claude Code (No Repo Clone Needed)
```bash
mkdir -p ~/.rivas-paper2agent && curl -fsSL https://raw.githubusercontent.com/marivascruz/height-bayesian-metaregression/main/paper2agent/src/height_bgmr_mcp.py -o ~/.rivas-paper2agent/height_bgmr_mcp.py && claude mcp add height-bgmr-paper2agent --scope user -- python3 ~/.rivas-paper2agent/height_bgmr_mcp.py
```

### 2. From a Local Clone
```bash
git clone https://github.com/marivascruz/height-bayesian-metaregression.git
claude mcp add height-bgmr-paper2agent --scope user -- python3 "$(pwd)/height-bayesian-metaregression/paper2agent/src/height_bgmr_mcp.py"
```

### 3. Claude Desktop / Cursor / Antigravity / Windsurf (`mcpServers` JSON)
```json
{
  "mcpServers": {
    "height-bgmr-paper2agent": {
      "command": "python3",
      "args": ["/path/to/height-bayesian-metaregression/paper2agent/src/height_bgmr_mcp.py"]
    }
  }
}
```

### 4. Local Self-Test & Schema Inspection
```bash
python3 paper2agent/src/height_bgmr_mcp.py --self-test
python3 paper2agent/src/height_bgmr_mcp.py --describe
```

---

## Exposed MCP Primitives

### Tools (6)
- **`get_height_study_summary`** — Return full Standing Height N=826,066 BGMR calibration, counts, giant-gene/CHIP/IGLL5 audits, and 6 bio modules.
- **`query_height_discoveries`** — Query all 228 bidirectional standing height genes with 4-axis BFs, SD/cm effect sizes, and Kosmicki cross-reference.
- **`get_gene_variant_gradient`** — Retrieve the variant-level pathogenicity/MAC effect-size gradient for any of the 81 profiled standing height genes.
- **`query_height_pathways`** — Query exact-universe and variant-count-matched (FE_vc) standing height pathway enrichments.
- **`get_physiological_axes`** — Return the six physiological stature axes synthesizing newly rescued standing height genes.
- **`compute_conjugate_bgmr_gene`** — Compute exact closed-form conjugate Bayesian Gaussian Meta-Regression (BGMR) atomic Bayes factors on variant stats.

### Resources (4)
- **`paper://height/metadata`** (`application/json`) — Paper2Agent metadata, manuscript PDF URL, and bgmr software links.
- **`paper://height/abstract`** (`text/plain`) — Full abstract of the 11-page Standing Height BGMR manuscript.
- **`paper://height/summary`** (`application/json`) — Full calibration, giant-gene/CHIP/IGLL5 audits, and discovery tier counts.
- **`paper://height/bio-modules`** (`application/json`) — Structured synthesis of newly rescued stature genes across six biological modules.

### Prompts (3)
- **`benchmark_gene_against_acan`** — Benchmark a standing height gene's effect size (SD and cm) and variant gradient against ACAN.
- **`explore_new_tall_brakes`** — List all newly rescued height-increasing (Tall +) growth brakes missed by Kosmicki GENE_P.
- **`run_bgmr_on_gene`** — Guide running exact closed-form conjugate BGMR on user-provided quantitative exome summary statistics.
