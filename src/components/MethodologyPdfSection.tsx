import React from 'react';
import { FileText, Download, ShieldCheck, ExternalLink, BookOpen, Code2 } from 'lucide-react';
import { MathTex } from './MathTex';
import type { HeightSummary } from '../types';

interface Props {
  summary: HeightSummary;
}

const MANUSCRIPT_PDF = './docs/height_bayesian_metaregression_manuscript.pdf';
const MANUSCRIPT_TEX_URL =
  'https://github.com/marivascruz/height-bayesian-metaregression/blob/main/manuscript/height_bayesian_metaregression_manuscript.tex';
const BGMR_REPO_URL = 'https://github.com/marivascruz/gaussian-metaregression';

export const MethodologyPdfSection: React.FC<Props> = ({ summary }) => {
  const cal = summary.calibration;
  return (
    <section id="methodology" className="scroll-mt-24 space-y-6">
      <div className="flex flex-col md:flex-row md:items-end justify-between gap-4">
        <div>
          <div className="inline-flex items-center gap-2 px-3 py-1 rounded-full bg-purple-500/10 border border-purple-400/30 text-purple-300 text-xs font-semibold mb-3">
            <BookOpen className="w-3.5 h-3.5" />
            RESEARCH ARTICLE MANUSCRIPT • NATURE GENETICS STYLE (11 PAGES, 6 VECTOR FIGURES)
          </div>
          <h2 className="text-2xl md:text-3xl font-bold text-white tracking-tight">
            Nature Genetics-Style Manuscript, Exact Mathematics &amp; Calibration
          </h2>
        </div>
        <div className="flex flex-wrap items-center gap-2">
          <a
            href={MANUSCRIPT_PDF}
            target="_blank"
            rel="noopener noreferrer"
            className="inline-flex items-center gap-1.5 px-3.5 py-2 rounded-xl bg-slate-900 hover:bg-slate-800 border border-slate-700 text-xs font-semibold text-slate-200 transition"
          >
            <ExternalLink className="w-3.5 h-3.5" /> Open Fullscreen PDF
          </a>
          <a
            href={MANUSCRIPT_PDF}
            download="height_bayesian_metaregression_manuscript.pdf"
            className="inline-flex items-center gap-1.5 px-4 py-2 rounded-xl bg-sky-500 hover:bg-sky-400 text-slate-950 text-xs font-bold transition"
          >
            <Download className="w-3.5 h-3.5" /> Download Manuscript PDF (11 pp.)
          </a>
        </div>
      </div>

      {/* Nature Genetics-Style Manuscript Title & Abstract Card */}
      <article className="rounded-2xl border border-slate-800 bg-gradient-to-br from-slate-950 via-[#0b1324] to-slate-950 p-6 shadow-xl space-y-4">
        <div className="flex flex-wrap items-center justify-between gap-3 border-b border-slate-800/90 pb-4">
          <div className="space-y-1.5">
            <div className="text-[11px] font-bold tracking-widest uppercase text-sky-400">
              Article &nbsp;|&nbsp; Statistical Genetics &amp; Human Stature Genomics
            </div>
            <h3 className="text-lg sm:text-xl font-extrabold text-white tracking-tight leading-snug">
              Exact Bayesian Gaussian Meta-Regression of 826,066 Exomes Uncovers 43 New Standing Height Genes
            </h3>
            <p className="text-xs text-slate-400">
              <strong className="text-slate-200">Manuel A. Rivas</strong> · Department of Biomedical Data Science, Stanford University, Stanford, CA
            </p>
          </div>
          <div className="flex flex-wrap items-center gap-2 text-[11px] font-semibold">
            <a
              href={MANUSCRIPT_TEX_URL}
              target="_blank"
              rel="noopener noreferrer"
              className="inline-flex items-center gap-1.5 px-3 py-1.5 rounded-lg bg-purple-500/10 hover:bg-purple-500/20 border border-purple-400/30 text-purple-200 transition"
            >
              <FileText className="w-3.5 h-3.5" /> LaTeX Source (.tex)
            </a>
            <a
              href={BGMR_REPO_URL}
              target="_blank"
              rel="noopener noreferrer"
              className="inline-flex items-center gap-1.5 px-3 py-1.5 rounded-lg bg-emerald-500/10 hover:bg-emerald-500/20 border border-emerald-400/30 text-emerald-200 transition"
            >
              <Code2 className="w-3.5 h-3.5" /> bgmr Package &amp; Claude Skills
            </a>
          </div>
        </div>

        <div className="rounded-xl bg-slate-900/75 border border-slate-800/90 p-4 sm:p-5 space-y-2">
          <div className="text-xs font-bold uppercase tracking-wider text-sky-300">Abstract</div>
          <p className="text-xs sm:text-[13px] text-slate-200 leading-relaxed">
            Large-scale exome sequencing of adult standing height in over 1.4 million individuals (Kosmicki, Ganel et al.,{' '}
            <em>Nature</em> 2026; public discovery release <span className="font-mono text-white">N = 826,066</span> exomes)
            identified 207 headline genes using discrete allele-frequency and five-algorithm consensus missense masks. However,
            hard binary cutoffs discard continuous protein-structure pathogenicity gradients, pay steep multiple-testing penalties
            across 70+ masks, and dilute causal missense or truncating signals inside heterogeneous transcripts. Here we apply an{' '}
            <strong className="text-white">exact closed-form Bayesian Gaussian meta-regression</strong> across 11.9 million
            linkage-disequilibrium-pruned rare coding variants (<code className="text-sky-300">AAF ≤ 10⁻³</code>) in 19,009 genes,
            jointly modeling baseline burden alongside protein-truncating, continuous AlphaMissense, and evolutionary constraint
            slopes. The model achieves tight null calibration across giant-gene negative controls (median{' '}
            <code className="text-emerald-300">log₁₀ BF_joint = −1.01</code>), identifies{' '}
            <strong className="text-white">228 bidirectional standing height genes</strong> (166 height-decreasing, 62
            height-increasing at <code className="text-sky-300">log₁₀ BF_joint ≥ 2.0</code>), and uncovers{' '}
            <strong className="text-sky-300">43 new height genes</strong> missed by Kosmicki’s exome-wide{' '}
            <code className="text-slate-200">GENE_P_NonSyn</code> test—including{' '}
            <strong className="text-rose-300">23 missed by all 70+ published masks</strong> and{' '}
            <strong className="text-emerald-300">12 primary discoveries</strong> (
            <code className="text-emerald-300">log₁₀ BF_joint ≥ 3.0</code>). Biologically, these rescues organize into six skeletal
            and endocrine axes—spanning tall-stature growth brakes (<em>SMAD3</em>, <em>SOCS2</em>, <em>GDF11</em>,{' '}
            <em>CDKN1B</em>), linker-histone chromatin compaction (<em>H1-10</em>, <em>HP1BP3</em>, <em>TLK2</em>),
            aggrecan–collagen matrix assembly (<em>CHSY1</em>, <em>COLGALT1</em>, <em>RFLNA</em>), and Wnt/proteostasis signaling (
            <em>CSNK2A2</em>, <em>USP14</em>, <em>KLHL36</em>). Finally, multi-scale effect-size benchmarking against{' '}
            <em className="text-amber-300 font-semibold">ACAN</em> (<code className="text-amber-200">1.0 SD ≈ 8.0 cm</code>)
            explains why <em>ACAN</em>’s −16.6 cm singleton truncation effect drops fivefold in pooled pLoF masks owing to a benign
            alternative-exon splice acceptor, shows that newly rescued missense genes (<em>HP1BP3</em>, <em>H1-10</em>,{' '}
            <em>TLK2</em>) reach 4.8–6.0× <em>ACAN</em>’s missense shift while tall-increasing <em>GDF11</em> reaches +7.5 cm across
            singletons, and pinpoints six single rare variants surpassing <em>ACAN</em> (led by <em>FGFR3</em> p.G380R at −29.8 cm).
          </p>
        </div>

        <div className="flex flex-wrap items-center gap-2 text-[11px] font-mono text-slate-400">
          <span className="px-2.5 py-1 rounded-lg bg-slate-900 border border-slate-800 text-slate-300">11 Pages</span>
          <span className="px-2.5 py-1 rounded-lg bg-slate-900 border border-slate-800 text-slate-300">6 Vector Figures</span>
          <span className="px-2.5 py-1 rounded-lg bg-slate-900 border border-slate-800 text-slate-300">3 Publication Tables</span>
          <span className="px-2.5 py-1 rounded-lg bg-slate-900 border border-slate-800 text-slate-300">24 References</span>
          <span className="px-2.5 py-1 rounded-lg bg-slate-900 border border-slate-800 text-slate-300">AI-Agent / Neon Workflow Disclosure</span>
        </div>
      </article>

      {/* Embedded Nature Genetics-Style Manuscript PDF Viewer */}
      <div className="rounded-2xl border border-slate-800 bg-slate-950 overflow-hidden shadow-2xl">
        <div className="px-4 py-2.5 bg-slate-900 border-b border-slate-800 flex flex-wrap items-center justify-between gap-2 text-xs text-slate-300">
          <span className="font-semibold text-white">
            Embedded Research Article Manuscript PDF — height_bayesian_metaregression_manuscript.pdf (11 Pages, 6 Vector Figures, 3 Tables)
          </span>
          <div className="flex items-center gap-4">
            <a
              href={MANUSCRIPT_TEX_URL}
              target="_blank"
              rel="noopener noreferrer"
              className="text-purple-300 hover:text-purple-200 font-semibold"
            >
              View LaTeX Source (.tex)
            </a>
            <a
              href={MANUSCRIPT_PDF}
              download="height_bayesian_metaregression_manuscript.pdf"
              className="text-sky-400 hover:text-sky-300 font-semibold"
            >
              Direct Download
            </a>
          </div>
        </div>
        <object
          data={`${MANUSCRIPT_PDF}#view=FitH`}
          type="application/pdf"
          className="w-full h-[820px] bg-slate-900"
        >
          <div className="p-8 text-center text-sm text-slate-300 space-y-3">
            <p>Inline PDF preview is unavailable in this browser.</p>
            <a
              href={MANUSCRIPT_PDF}
              target="_blank"
              rel="noopener noreferrer"
              className="inline-flex items-center gap-2 px-4 py-2 rounded-xl bg-sky-500 text-slate-950 font-bold"
            >
              <Download className="w-4 h-4" /> Open / Download Manuscript PDF (11 pp.)
            </a>
          </div>
        </object>
      </div>

      {/* Exact Conjugate Gaussian Equations + Calibration Strip */}
      <div className="grid grid-cols-1 lg:grid-cols-12 gap-6">
        <div className="lg:col-span-7 rounded-2xl border border-slate-800 bg-slate-950/80 p-5 space-y-4">
          <h3 className="text-sm font-bold text-sky-300 uppercase tracking-wider">
            Exact Closed-Form Bayesian Gaussian Meta-Regression (Zero Laplace Error)
          </h3>
          <p className="text-xs text-slate-300 leading-relaxed">
            For rank-based inverse-normal transformed standing height across <strong className="text-white">N = 826,066</strong> discovery exomes (conditioned on 3,034 common variants via <code className="text-sky-300">regenie</code>), every independent LD-pruned (<code className="text-sky-300">|r| ≤ 0.05</code>) protein-altering rare coding variant carries an unbiased Gaussian effect size and exact precision weight:
          </p>
          <div className="rounded-xl bg-slate-900/90 border border-slate-800 p-3.5 overflow-x-auto">
            <MathTex
              tex="\hat{\beta}_i - \mu_{\mathrm{meta}} \sim \mathcal{N}\!\left(\alpha_g + \tilde{x}_{i,\mathrm{con}}\beta_{\mathrm{con}} + \tilde{x}_{i,\mathrm{AM}}\beta_{\mathrm{AM}} + \tilde{x}_{i,\mathrm{LoF}}\beta_{\mathrm{LoF}},\; w_i^{-1}\right), \quad w_i = \frac{1}{\lambda_{\mathrm{meta}}\lambda_g\mathrm{SE}_i^2}"
              display
            />
          </div>
          <p className="text-xs text-slate-300 leading-relaxed">
            Precision-weighted within-gene centering (<MathTex tex="\mathbf{1}^\top \mathbf{W}_g \tilde{X}_g = \mathbf{0}" />) guarantees exact orthogonality between the gene-level baseline intercept <MathTex tex="\alpha_g" /> and the functional slopes <MathTex tex="\boldsymbol{\beta}_g" />, yielding an exact closed-form conjugate Gaussian marginal likelihood across all 7 covariate subsets (<MathTex tex="M_1 \dots M_7" />) and prior scales <MathTex tex="\mathcal{S} = \{0.25, 0.50, 1.00\}\,\mathrm{SD}" />:
          </p>
          <div className="rounded-xl bg-emerald-950/25 border border-emerald-500/30 p-3.5 overflow-x-auto">
            <MathTex
              tex="\log p(\mathbf{b}_g \mid M, \boldsymbol{\sigma}) - C_g = \frac{1}{2}\,\mathbf{r}^\top \mathbf{J}^{-1}\mathbf{r} - \frac{1}{2}\log\det\!\left(\mathbf{I}_d + \mathbf{D}_\sigma \mathbf{H}_{\mathrm{lik}} \mathbf{D}_\sigma\right)"
              display
            />
          </div>
          <div className="grid grid-cols-2 sm:grid-cols-4 gap-2.5 pt-1 text-[11px] font-mono">
            <div className="rounded-xl bg-slate-900 border border-slate-800 p-2.5">
              <div className="text-slate-400 font-sans">Cohort λ_meta</div>
              <div className="text-sky-300 font-bold text-sm">{cal.lam_meta.toFixed(4)}</div>
            </div>
            <div className="rounded-xl bg-slate-900 border border-slate-800 p-2.5">
              <div className="text-slate-400 font-sans">Bulk μ_meta</div>
              <div className="text-sky-300 font-bold text-sm">{cal.mu_meta.toFixed(5)}</div>
            </div>
            <div className="rounded-xl bg-slate-900 border border-slate-800 p-2.5">
              <div className="text-slate-400 font-sans">Null EB τ₀</div>
              <div className="text-emerald-300 font-bold text-sm">{cal.tau0_used.toFixed(3)} SD</div>
            </div>
            <div className="rounded-xl bg-slate-900 border border-slate-800 p-2.5">
              <div className="text-slate-400 font-sans">IGLL5 Audit</div>
              <div className="text-purple-300 font-bold text-sm">{summary.igll5_audit.bf_joint.toFixed(2)}</div>
            </div>
          </div>
        </div>

        {/* Giant-Gene & CHIP Negative-Control Audit Table */}
        <div className="lg:col-span-5 rounded-2xl border border-slate-800 bg-slate-950/80 p-5 flex flex-col justify-between">
          <div>
            <div className="flex items-center justify-between mb-3">
              <h3 className="text-sm font-bold text-emerald-300 uppercase tracking-wider flex items-center gap-1.5">
                <ShieldCheck className="w-4 h-4" /> Giant-Gene &amp; CHIP Audit
              </h3>
              <span className="px-2 py-0.5 rounded bg-emerald-500/15 border border-emerald-500/30 text-[10px] font-bold text-emerald-300">
                0 / 14 False Positives
              </span>
            </div>
            <div className="overflow-x-auto max-h-[340px] overflow-y-auto">
              <table className="w-full text-left text-xs">
                <thead className="sticky top-0 bg-slate-900 text-[10px] uppercase text-slate-400 border-b border-slate-800">
                  <tr>
                    <th className="py-2 px-2">Gene</th>
                    <th className="py-2 px-2">Control Class</th>
                    <th className="py-2 px-2 text-right">Variants (LoF)</th>
                    <th className="py-2 px-2 text-right">log₁₀ BF</th>
                  </tr>
                </thead>
                <tbody className="divide-y divide-slate-800/60 font-mono">
                  {summary.giant_and_chip_audit.map((g) => (
                    <tr key={g.gene} className="hover:bg-slate-900/60">
                      <td className="py-1.5 px-2 font-bold text-white">{g.gene}</td>
                      <td className="py-1.5 px-2 font-sans text-[11px] text-slate-400">{g.category}</td>
                      <td className="py-1.5 px-2 text-right text-slate-300">
                        {g.n_variants.toLocaleString()} ({g.n_plof})
                      </td>
                      <td className="py-1.5 px-2 text-right font-bold text-emerald-400">
                        {g.bf_joint.toFixed(2)}
                      </td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          </div>
          <p className="text-[11px] text-slate-500 mt-3 pt-2.5 border-t border-slate-800/80">
            Every null giant coding gene (up to 17,823 rare coding variants in <code className="text-slate-300">MUC16</code>) and all three canonical adult-blood CHIP negative controls (<code className="text-slate-300">DNMT3A</code>, <code className="text-slate-300">ASXL1</code>, <code className="text-slate-300">PPM1D</code>; also null in Kosmicki et al.) collapse strictly below zero.
          </p>
        </div>
      </div>
    </section>
  );
};
