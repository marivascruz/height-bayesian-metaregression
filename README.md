<p align="center">
  <img src="https://raw.githubusercontent.com/marivascruz/gaussian-metaregression/main/docs/bgmr_logo.png" alt="bgmr — Exact Bayesian Gaussian Meta-Regression" width="840" />
</p>

<h1 align="center">Standing Height • Exact Bayesian Gaussian Meta-Regression (N = 826,066 Exomes)</h1>

<p align="center">
  <strong>Interactive Portal, 11-Page Nature Genetics-Style Manuscript &amp; 3Blue1Brown Explainer</strong> applying Exact Closed-Form Bayesian Gaussian Meta-Regression to Kosmicki, Ganel et al. (<em>Nature</em> 2026).
</p>

- **Interactive Discovery Portal:** https://marivascruz.github.io/height-bayesian-metaregression/
- **Nature Genetics-Style Manuscript PDF (11 pp.):** https://marivascruz.github.io/height-bayesian-metaregression/docs/height_bayesian_metaregression_manuscript.pdf ([LaTeX Source](manuscript/height_bayesian_metaregression_manuscript.tex))
- **Effect-Size Rankings vs. `ACAN`:** https://marivascruz.github.io/height-bayesian-metaregression/#rankings
- **Standalone Python Package, CLI &amp; Claude Code Skills (`bgmr`):** https://github.com/marivascruz/gaussian-metaregression
- **Companion Binary Case-Control Package (`bbmr`):** https://github.com/marivascruz/betabinom-metaregression

### Quick Install (`bgmr` + Claude Code Skills)
```bash
# Claude Code Plugin:
/plugin marketplace add marivascruz/gaussian-metaregression
/plugin install bgmr@gaussian-metaregression

# Python Package & CLI:
pip install "bgmr[all] @ git+https://github.com/marivascruz/gaussian-metaregression.git"
bgmr demo --out ./bgmr_demo_out --plot
```
