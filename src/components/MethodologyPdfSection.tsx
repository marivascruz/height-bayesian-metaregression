import React from 'react';
import { FileText, Download, ShieldCheck, ExternalLink } from 'lucide-react';
import { MathTex } from './MathTex';
import type { HeightSummary } from '../types';

interface Props {
  summary: HeightSummary;
}

export const MethodologyPdfSection: React.FC<Props> = ({ summary }) => {
  const cal = summary.calibration;
  return (
    <section id="methodology" className="scroll-mt-24 space-y-6">
      <div className="flex flex-col md:flex-row md:items-end justify-between gap-4">
        <div>
          <div className="inline-flex items-center gap-2 px-3 py-1 rounded-full bg-sky-500/10 border border-sky-500/30 text-sky-300 text-xs font-semibold mb-3">
            <FileText className="w-3.5 h-3.5" />
            EXACT CONJUGATE GAUSSIAN MATHEMATICS &amp; TECHNICAL REPORT PDF
          </div>
          <h2 className="text-2xl md:text-3xl font-bold text-white tracking-tight">
            Statistical Methodology, Negative-Control Calibration &amp; Full Report
          </h2>
        </div>
        <div className="flex items-center gap-2">
          <a
            href="./docs/height_bayesian_gaussian_technical_report.pdf"
            target="_blank"
            rel="noopener noreferrer"
            className="inline-flex items-center gap-1.5 px-3.5 py-2 rounded-xl bg-slate-900 hover:bg-slate-800 border border-slate-700 text-xs font-semibold text-slate-200 transition"
          >
            <ExternalLink className="w-3.5 h-3.5" /> Open Fullscreen PDF
          </a>
          <a
            href="./docs/height_bayesian_gaussian_technical_report.pdf"
            download
            className="inline-flex items-center gap-1.5 px-4 py-2 rounded-xl bg-sky-500 hover:bg-sky-400 text-slate-950 text-xs font-bold transition"
          >
            <Download className="w-3.5 h-3.5" /> Download 8-Page Report PDF
          </a>
        </div>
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
            Every null giant coding gene (up to 17,823 rare coding variants in <code className="text-slate-300">MUC16</code>) and all three canonical adult-blood CHIP genes (<code className="text-slate-300">DNMT3A</code>, <code className="text-slate-300">ASXL1</code>, <code className="text-slate-300">PPM1D</code>) collapse strictly below zero.
          </p>
        </div>
      </div>

      {/* Embedded Technical Report PDF Viewer */}
      <div className="rounded-2xl border border-slate-800 bg-slate-950 overflow-hidden shadow-2xl">
        <div className="px-4 py-2.5 bg-slate-900 border-b border-slate-800 flex items-center justify-between text-xs text-slate-300">
          <span className="font-semibold">
            Embedded Technical Report PDF — Exact Bayesian Gaussian Meta-Regression of 826,066 Standing-Height Exomes (8 Pages, 5 Vector Figures)
          </span>
          <a
            href="./docs/height_bayesian_gaussian_technical_report.pdf"
            download
            className="text-sky-400 hover:text-sky-300 font-semibold"
          >
            Direct Download
          </a>
        </div>
        <object
          data="./docs/height_bayesian_gaussian_technical_report.pdf"
          type="application/pdf"
          className="w-full h-[760px] bg-slate-900"
        >
          <div className="p-8 text-center text-sm text-slate-300 space-y-3">
            <p>Inline PDF preview is unavailable in this browser.</p>
            <a
              href="./docs/height_bayesian_gaussian_technical_report.pdf"
              className="inline-flex items-center gap-2 px-4 py-2 rounded-xl bg-sky-500 text-slate-950 font-bold"
            >
              <Download className="w-4 h-4" /> Download Technical Report PDF
            </a>
          </div>
        </object>
      </div>
    </section>
  );
};
