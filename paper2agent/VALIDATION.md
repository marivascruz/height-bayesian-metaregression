# Paper2Agent Validation Report — height-bgmr-paper2agent

- **Verified At:** `2026-12-05T20:05:27Z`
- **Protocol:** MCP JSON-RPC 2.0 (`2024-11-05`) over stdio
- **Server Entrypoint:** `paper2agent/src/height_bgmr_mcp.py`
- **Status:** **PASSED** (`initialize`, `ping`, `tools/list`, `resources/list`, `resources/read`, `prompts/list`, `prompts/get`, and live `tools/call` verified against published paper data)

## Ground-Truth Paper Self-Test Assertions

| Metric / Assertion | Observed Value | Status |
| :--- | :--- | :--- |
| `n_samples` | `826066` | PASS |
| `n_genes_tested` | `19009` | PASS |
| `n_bidirectional_discoveries` | `228` | PASS |
| `h1_10_gradient_found` | `True` | PASS |
| `live_bgmr_plof_log10BF` | `6.4786` | PASS |

## End-to-End MCP `tools/call` Verification

| Tool | Test Arguments | Response Payload | Status |
| :--- | :--- | ---: | :--- |
| `get_height_study_summary` | `{}` | 8,676 B | PASS |
| `query_height_discoveries` | `{"direction": "tall", "new_only": true, "limit": 10}` | 16,410 B | PASS |
| `get_gene_variant_gradient` | `{"gene": "H1-10"}` | 1,118 B | PASS |
| `get_physiological_axes` | `{}` | 4,589 B | PASS |
