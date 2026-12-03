import React, { useState } from 'react';
import {
  BarChart3,
  Download,
  ExternalLink,
  Maximize2,
  X,
  Scale,
  ArrowUpRight,
  ArrowDownRight,
} from 'lucide-react';

interface EffectSizeRankingsSectionProps {
  onSelectGene: (gene: string) => void;
}

export const EffectSizeRankingsSection: React.FC<EffectSizeRankingsSectionProps> = ({
  onSelectGene,
}) => {
  const [lightboxOpen, setLightboxOpen] = useState(false);

  return (
    <section id="rankings" className="scroll-mt-24 space-y-6">
      <div className="flex flex-col md:flex-row md:items-end justify-between gap-4">
        <div>
          <div className="inline-flex items-center gap-2 px-3 py-1 rounded-full bg-amber-500/10 border border-amber-500/35 text-amber-300 text-xs font-semibold mb-3">
            <BarChart3 className="w-3.5 h-3.5" />
            EFFECT-SIZE BENCHMARKING VS. ACAN (1 SD ≈ 8.0 CM)
          </div>
          <h2 className="text-2xl md:text-3xl font-bold text-white tracking-tight">
            Effect-Size Rankings Across Genes &amp; Single Rare Coding Variants vs.{' '}
            <span className="text-amber-300 font-mono">ACAN</span>
          </h2>
          <p className="text-slate-400 text-sm mt-1 max-w-3xl">
            Direct comparison of standing height effect magnitudes across gene-level protein-truncating
            burdens (singleton <code className="text-slate-300">MAC = 1</code> and pooled{' '}
            <code className="text-slate-300">AAF ≤ 0.001</code>), high-pathogenicity AlphaMissense
            substitutions (<code className="text-slate-300">AM ≥ 0.85</code>), and individual rare
            coding alleles (<code className="text-slate-300">MAC ≥ 5</code>,{' '}
            <code className="text-slate-300">P &lt; 5×10⁻⁸</code>) benchmarked against{' '}
            <strong className="text-amber-200">ACAN</strong>.
          </p>
        </div>

        <div className="flex flex-wrap items-center gap-2 shrink-0">
          <button
            type="button"
            onClick={() => setLightboxOpen(true)}
            className="inline-flex items-center gap-1.5 px-3 py-2 rounded-xl bg-slate-900 hover:bg-slate-800 border border-slate-700 text-xs font-semibold text-slate-200 transition"
          >
            <Maximize2 className="w-3.5 h-3.5 text-sky-400" />
            Zoom Fullscreen
          </button>
          <a
            href="./docs/height_effect_size_rankings_vs_acan.png"
            download="height_effect_size_rankings_vs_acan.png"
            className="inline-flex items-center gap-1.5 px-3 py-2 rounded-xl bg-slate-900 hover:bg-slate-800 border border-slate-700 text-xs font-semibold text-slate-200 transition"
          >
            <Download className="w-3.5 h-3.5 text-emerald-400" />
            PNG
          </a>
          <a
            href="./docs/height_effect_size_rankings_vs_acan.pdf"
            target="_blank"
            rel="noopener noreferrer"
            className="inline-flex items-center gap-1.5 px-3 py-2 rounded-xl bg-amber-500/15 hover:bg-amber-500/25 border border-amber-500/40 text-xs font-semibold text-amber-200 transition"
          >
            <ExternalLink className="w-3.5 h-3.5" />
            Vector PDF
          </a>
        </div>
      </div>

      {/* ACAN Benchmark Decomposition Cards */}
      <div className="grid grid-cols-1 sm:grid-cols-2 lg:grid-cols-4 gap-3.5">
        <div className="rounded-2xl border border-amber-500/35 bg-gradient-to-br from-amber-950/35 via-slate-950/85 to-slate-950 p-4">
          <div className="flex items-center justify-between">
            <span className="text-[11px] font-bold uppercase tracking-wider text-amber-300">
              ACAN Singleton pLoF
            </span>
            <Scale className="w-4 h-4 text-amber-400" />
          </div>
          <div className="text-2xl font-extrabold font-mono text-white mt-1.5">
            −2.07 SD <span className="text-sm font-semibold text-amber-300">(−16.6 cm)</span>
          </div>
          <p className="text-[11px] text-slate-400 mt-1 leading-relaxed">
            42 singleton (<code className="text-slate-300">MAC=1</code>) truncations; ranks{' '}
            <strong className="text-slate-200">#2 exome-wide</strong> behind{' '}
            <code className="text-slate-200">IHH</code> (−2.18 SD / −17.4 cm).
          </p>
        </div>

        <div className="rounded-2xl border border-slate-800 bg-slate-950/80 p-4">
          <div className="text-[11px] font-bold uppercase tracking-wider text-sky-300">
            ACAN Pooled pLoF Dilution
          </div>
          <div className="text-2xl font-extrabold font-mono text-white mt-1.5">
            −0.41 SD <span className="text-sm font-semibold text-sky-300">(−3.3 cm)</span>
          </div>
          <p className="text-[11px] text-slate-400 mt-1 leading-relaxed">
            Benign alt-exon splice acceptor <code className="text-slate-300">chr15:88860325:G:A</code>{' '}
            (<code className="text-slate-300">MAC=154</code>, +0.12 SD) dilutes pooled AAF ≤ 0.001
            pLoF weight by 5×.
          </p>
        </div>

        <div className="rounded-2xl border border-slate-800 bg-slate-950/80 p-4">
          <div className="text-[11px] font-bold uppercase tracking-wider text-cyan-300">
            New Missense vs. ACAN
          </div>
          <div className="text-2xl font-extrabold font-mono text-white mt-1.5">
            4.8–6.0× <span className="text-sm font-semibold text-cyan-300">Stronger</span>
          </div>
          <p className="text-[11px] text-slate-400 mt-1 leading-relaxed">
            <code className="text-slate-300">ACAN</code> AM ≥ 0.85 averages −0.09 SD (−0.7 cm), while
            new rescues <code className="text-sky-300">HP1BP3</code> (−0.55),{' '}
            <code className="text-sky-300">H1-10</code> (−0.47), and{' '}
            <code className="text-sky-300">TLK2</code> (−0.44) lead the exome.
          </p>
        </div>

        <div className="rounded-2xl border border-slate-800 bg-slate-950/80 p-4">
          <div className="text-[11px] font-bold uppercase tracking-wider text-rose-300">
            Single Variants &gt; ACAN
          </div>
          <div className="text-2xl font-extrabold font-mono text-white mt-1.5">
            6 Alleles <span className="text-sm font-semibold text-rose-300">up to −29.8 cm</span>
          </div>
          <p className="text-[11px] text-slate-400 mt-1 leading-relaxed">
            <code className="text-slate-200">FGFR3</code> p.G380R (−3.73 SD) &amp; p.N540K (−3.21),{' '}
            <code className="text-slate-200">GH1</code> p.R209H,{' '}
            <code className="text-slate-200">TRPS1</code> stop,{' '}
            <code className="text-slate-200">IHH</code> p.H145R, and{' '}
            <code className="text-slate-200">SMAD4</code> p.R496C exceed ACAN.
          </p>
        </div>
      </div>

      {/* Main High-Res 3-Panel Publication Figure */}
      <div className="rounded-3xl border border-slate-800/90 bg-slate-950/85 p-3 sm:p-5 shadow-2xl space-y-3">
        <div
          role="button"
          tabIndex={0}
          onClick={() => setLightboxOpen(true)}
          onKeyDown={(e) => {
            if (e.key === 'Enter' || e.key === ' ') setLightboxOpen(true);
          }}
          className="group relative rounded-2xl overflow-hidden bg-white p-2 sm:p-3 cursor-zoom-in ring-1 ring-slate-700/60 hover:ring-amber-400/70 transition"
          title="Click to inspect full-resolution figure"
        >
          <img
            src="./docs/height_effect_size_rankings_vs_acan.png"
            alt="Three-panel standing height effect-size rankings across gene-level pLoF, high-pathogenicity AlphaMissense (AM >= 0.85), and top 20 single rare coding variants compared against ACAN"
            className="w-full h-auto block rounded-xl"
            loading="lazy"
          />
          <div className="absolute top-4 right-4 opacity-0 group-hover:opacity-100 transition bg-slate-950/85 text-white text-xs font-semibold px-3 py-1.5 rounded-lg inline-flex items-center gap-1.5 shadow-lg">
            <Maximize2 className="w-3.5 h-3.5 text-amber-300" />
            Click to enlarge
          </div>
        </div>
        <p className="text-[11px] text-slate-400 leading-relaxed px-1">
          <strong className="text-slate-200">Figure — Effect-Size Rankings vs. ACAN:</strong>{' '}
          (A) Gene-level pLoF effect sizes showing inverse-variance-weighted pooled{' '}
          <code className="text-slate-300">AAF ≤ 0.001</code> bars (±95% CI) overlaid with singleton{' '}
          <code className="text-slate-300">MAC = 1</code> pLoF means (diamonds) relative to{' '}
          <code className="text-amber-300">ACAN</code>’s −2.07 SD (−16.6 cm) singleton reference.{' '}
          (B) Gene-level high-pathogenicity missense (<code className="text-slate-300">AM ≥ 0.85</code>)
          rankings highlighting newly rescued chromatin and signaling genes (<code className="text-sky-300">HP1BP3</code>,{' '}
          <code className="text-sky-300">PTP4A2</code>, <code className="text-sky-300">H1-10</code>,{' '}
          <code className="text-sky-300">TLK2</code>) that achieve 4.8–6.0× the{' '}
          <code className="text-amber-300">ACAN</code> missense benchmark (−0.09 SD).{' '}
          (C) Top 20 individual exome-wide significant rare coding alleles (<code className="text-slate-300">MAC ≥ 5</code>,{' '}
          <code className="text-slate-300">P &lt; 5×10⁻⁸</code>), showing six Mendelian dysplasia/hormone alleles
          surpassing <code className="text-amber-300">ACAN</code> alongside large tall-increasing alleles in{' '}
          <code className="text-emerald-300">ELP2</code> (+15.1 cm) and{' '}
          <code className="text-emerald-300">LCORL</code> (+13.6 cm).
        </p>
      </div>

      {/* Three Compact Click-to-Inspect Takeaways */}
      <div className="grid grid-cols-1 lg:grid-cols-3 gap-4">
        <div className="rounded-2xl border border-slate-800 bg-slate-950/75 p-4 space-y-2.5">
          <div className="text-xs font-bold text-white flex items-center gap-1.5">
            <ArrowUpRight className="w-4 h-4 text-emerald-400" />
            Panel A: New pLoF Genes vs. ACAN
          </div>
          <p className="text-xs text-slate-300 leading-relaxed">
            New tall-stature gene <strong className="text-emerald-300">GDF11</strong> (+0.86 SD pooled;
            +0.94 SD / +7.5 cm across 14 singletons) reaches <strong>45% of ACAN’s singleton magnitude</strong>{' '}
            in the tall direction. Eight new pLoF genes—including <strong className="text-sky-300">PSMD13</strong>{' '}
            (−6.8 cm), <strong className="text-emerald-300">SOCS2</strong> (+6.4 cm),{' '}
            <strong className="text-emerald-300">CDKN1B</strong> (+5.5 cm), and{' '}
            <strong className="text-sky-300">CHSY1</strong> (−4.9 cm)—are 1.3–2.1× larger than ACAN’s pooled pLoF average.
          </p>
          <div className="flex flex-wrap gap-1.5 pt-1">
            {['ACAN', 'IHH', 'GDF11', 'PSMD13', 'SOCS2', 'CDKN1B', 'CHSY1', 'RFLNA'].map((g) => (
              <button
                key={g}
                type="button"
                onClick={() => onSelectGene(g)}
                className="px-2 py-0.5 rounded-md bg-slate-900 hover:bg-sky-500/20 border border-slate-700 hover:border-sky-400 text-[11px] font-mono font-semibold text-slate-200 transition"
              >
                {g}
              </button>
            ))}
          </div>
        </div>

        <div className="rounded-2xl border border-slate-800 bg-slate-950/75 p-4 space-y-2.5">
          <div className="text-xs font-bold text-white flex items-center gap-1.5">
            <ArrowDownRight className="w-4 h-4 text-sky-400" />
            Panel B: Continuous AM ≥ 0.85 Rescues
          </div>
          <p className="text-xs text-slate-300 leading-relaxed">
            Because <strong className="text-amber-300">ACAN</strong> is truncation-dominated, its
            high-AlphaMissense mean is modest (−0.09 SD). Continuous Bayesian regression elevates{' '}
            <strong className="text-sky-300">HP1BP3</strong> (#3 exome-wide, −4.4 cm),{' '}
            <strong className="text-indigo-300">NPPC</strong> (#5, −3.9 cm),{' '}
            <strong className="text-sky-300">PTP4A2</strong> (−3.8 cm),{' '}
            <strong className="text-sky-300">H1-10</strong> (−3.8 cm), and{' '}
            <strong className="text-sky-300">TLK2</strong> (−3.5 cm)—all exceeding{' '}
            <code className="text-slate-300">NPR2</code>, <code className="text-slate-300">IHH</code>,
            and <code className="text-slate-300">FGFR3</code>.
          </p>
          <div className="flex flex-wrap gap-1.5 pt-1">
            {['HP1BP3', 'NPPC', 'PTP4A2', 'H1-10', 'TLK2', 'SMAD3', 'USP14', 'CSNK2A2'].map((g) => (
              <button
                key={g}
                type="button"
                onClick={() => onSelectGene(g)}
                className="px-2 py-0.5 rounded-md bg-slate-900 hover:bg-sky-500/20 border border-slate-700 hover:border-sky-400 text-[11px] font-mono font-semibold text-slate-200 transition"
              >
                {g}
              </button>
            ))}
          </div>
        </div>

        <div className="rounded-2xl border border-slate-800 bg-slate-950/75 p-4 space-y-2.5">
          <div className="text-xs font-bold text-white flex items-center gap-1.5">
            <Scale className="w-4 h-4 text-rose-400" />
            Panel C: Mendelian Single-Variant Extremes
          </div>
          <p className="text-xs text-slate-300 leading-relaxed">
            Six individual rare alleles (<code className="text-slate-300">MAC ≥ 5</code>) exceed ACAN’s
            −16.6 cm singleton benchmark, led by achondroplasia <strong className="text-rose-300">FGFR3 p.G380R</strong>{' '}
            (−29.8 cm, 1.80× ACAN) and hypochondroplasia <strong className="text-rose-300">p.N540K</strong>{' '}
            (−25.7 cm). On the tall side, <strong className="text-emerald-300">ELP2 p.W209C</strong> (+15.1 cm)
            and <strong className="text-emerald-300">LCORL fs</strong> (+13.6 cm) reach 82–91% of ACAN’s magnitude.
          </p>
          <div className="flex flex-wrap gap-1.5 pt-1">
            {['FGFR3', 'GH1', 'TRPS1', 'IHH', 'SMAD4', 'PTPN11', 'LCORL', 'NPR2'].map((g) => (
              <button
                key={g}
                type="button"
                onClick={() => onSelectGene(g)}
                className="px-2 py-0.5 rounded-md bg-slate-900 hover:bg-sky-500/20 border border-slate-700 hover:border-sky-400 text-[11px] font-mono font-semibold text-slate-200 transition"
              >
                {g}
              </button>
            ))}
          </div>
        </div>
      </div>

      {/* Fullscreen Lightbox Modal */}
      {lightboxOpen && (
        <div
          className="fixed inset-0 z-50 bg-slate-950/92 backdrop-blur-md flex items-center justify-center p-3 sm:p-6"
          onClick={() => setLightboxOpen(false)}
        >
          <div
            className="relative max-w-[96vw] max-h-[94vh] bg-white rounded-2xl p-2 sm:p-4 shadow-2xl overflow-auto"
            onClick={(e) => e.stopPropagation()}
          >
            <button
              type="button"
              onClick={() => setLightboxOpen(false)}
              className="sticky top-2 float-right z-10 p-2 rounded-full bg-slate-900 text-white hover:bg-slate-700 shadow-lg transition"
              aria-label="Close fullscreen preview"
            >
              <X className="w-4 h-4" />
            </button>
            <img
              src="./docs/height_effect_size_rankings_vs_acan.png"
              alt="Standing height effect-size rankings vs ACAN fullscreen"
              className="w-full h-auto block rounded-lg"
            />
          </div>
        </div>
      )}
    </section>
  );
};
