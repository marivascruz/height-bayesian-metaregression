import React, { useEffect, useState } from 'react';
import {
  Sparkles,
  Dna,
  ArrowUpRight,
  ArrowDownRight,
  ShieldCheck,
  FileText,
  Film,
  Layers,
  ExternalLink,
  Cpu,
  BarChart3,
} from 'lucide-react';
import type {
  GeneGradient,
  HeightDiscovery,
  HeightSummary,
  PathwayBucket,
  VideoChaptersData,
} from './types';
import { Studio3B1B } from './components/Studio3B1B';
import { DriverExplorer } from './components/DriverExplorer';
import { PathwayExplorer } from './components/PathwayExplorer';
import { MethodologyPdfSection } from './components/MethodologyPdfSection';
import { EffectSizeRankingsSection } from './components/EffectSizeRankingsSection';

export function App() {
  const [summary, setSummary] = useState<HeightSummary | null>(null);
  const [discoveries, setDiscoveries] = useState<HeightDiscovery[]>([]);
  const [gradients, setGradients] = useState<Record<string, GeneGradient>>({});
  const [pathways, setPathways] = useState<Record<string, PathwayBucket>>({});
  const [chapters, setChapters] = useState<VideoChaptersData | null>(null);
  const [selectedGene, setSelectedGene] = useState<string | null>(null);
  const [error, setError] = useState<string | null>(null);

  useEffect(() => {
    Promise.all([
      fetch('./data/height_summary.json').then((r) => r.json()),
      fetch('./data/height_discoveries.json').then((r) => r.json()),
      fetch('./data/height_variant_gradients.json').then((r) => r.json()),
      fetch('./data/height_pathways.json').then((r) => r.json()),
      fetch('./data/video_chapters.json')
        .then((r) => (r.ok ? r.json() : null))
        .catch(() => null),
    ])
      .then(([s, d, g, p, c]) => {
        setSummary(s);
        setDiscoveries(d);
        setGradients(g);
        setPathways(p);
        setChapters(c);
      })
      .catch((e) => setError(String(e)));
  }, []);

  const jumpToGene = (gene: string) => {
    setSelectedGene(gene);
    const el = document.getElementById('explorer');
    if (el) el.scrollIntoView({ behavior: 'smooth', block: 'start' });
  };

  if (error) {
    return (
      <div className="min-h-screen flex items-center justify-center bg-[#060913] text-rose-300 p-8 font-mono text-sm">
        Failed to load standing height discovery data: {error}
      </div>
    );
  }

  if (!summary) {
    return (
      <div className="min-h-screen flex items-center justify-center bg-[#060913] text-sky-300 font-mono text-sm">
        Loading 826,066-exome Bayesian Gaussian Meta-Regression atlas...
      </div>
    );
  }

  const c = summary.counts;

  return (
    <div className="min-h-screen bg-[#060913] text-slate-100">
      {/* Top Sticky Navigation */}
      <header className="sticky top-0 z-40 backdrop-blur-xl bg-[#060913]/85 border-b border-slate-800/80">
        <div className="max-w-7xl mx-auto px-4 sm:px-6 h-14 flex items-center justify-between gap-4">
          <div className="flex items-center gap-2.5 min-w-0">
            <div className="w-8 h-8 rounded-lg bg-gradient-to-br from-sky-400 to-emerald-400 flex items-center justify-center text-slate-950 font-extrabold text-xs shrink-0">
              BG
            </div>
            <div className="truncate">
              <div className="text-xs sm:text-sm font-bold text-white truncate">
                Standing Height • Bayesian Gaussian Meta-Regression
              </div>
              <div className="text-[10px] text-slate-400 hidden sm:block">
                Kosmicki, Ganel et al. (Nature 2026) • N = 826,066 Exomes • Rivas Lab
              </div>
            </div>
          </div>

          <nav className="hidden md:flex items-center gap-5 text-xs font-semibold text-slate-300">
            <a href="#biology" className="hover:text-sky-300 transition">6 Biological Axes</a>
            <a href="#rankings" className="hover:text-amber-300 transition flex items-center gap-1">
              <BarChart3 className="w-3.5 h-3.5 text-amber-400" /> Rankings vs. ACAN
            </a>
            <a href="#studio" className="hover:text-sky-300 transition flex items-center gap-1">
              <Film className="w-3.5 h-3.5 text-sky-400" /> 3B1B Studio
            </a>
            <a href="#explorer" className="hover:text-sky-300 transition flex items-center gap-1">
              <Layers className="w-3.5 h-3.5 text-emerald-400" /> 4-Axis Explorer
            </a>
            <a href="#pathways" className="hover:text-sky-300 transition flex items-center gap-1">
              <Dna className="w-3.5 h-3.5 text-purple-400" /> Pathways
            </a>
            <a href="#methodology" className="hover:text-sky-300 transition flex items-center gap-1">
              <FileText className="w-3.5 h-3.5 text-amber-400" /> Manuscript
            </a>
          </nav>

          <a
            href="https://marivascruz.github.io/"
            className="text-[11px] font-semibold px-3 py-1.5 rounded-lg bg-slate-900 hover:bg-slate-800 border border-slate-700 text-slate-300 hover:text-white transition shrink-0 inline-flex items-center gap-1"
          >
            Rivas Lab Hub <ExternalLink className="w-3 h-3" />
          </a>
        </div>
      </header>

      <main className="max-w-7xl mx-auto px-4 sm:px-6 py-10 space-y-16">
        {/* HERO SECTION */}
        <section className="relative rounded-3xl border border-sky-500/25 bg-gradient-to-br from-[#0c1428] via-[#090f1f] to-[#071514] p-6 sm:p-10 overflow-hidden shadow-2xl">
          <div className="absolute -top-24 -right-24 w-96 h-96 bg-sky-500/10 rounded-full blur-3xl pointer-events-none" />
          <div className="absolute -bottom-24 -left-24 w-96 h-96 bg-emerald-500/10 rounded-full blur-3xl pointer-events-none" />

          <div className="relative space-y-6">
            <div className="flex flex-wrap items-center gap-2">
              <span className="inline-flex items-center gap-1.5 px-3 py-1 rounded-full bg-sky-500/15 border border-sky-400/35 text-sky-300 text-xs font-bold">
                <Cpu className="w-3.5 h-3.5" /> AUTONOMOUS AI-AGENT GENOMIC DISCOVERY • NEON MODEL
              </span>
              <span className="inline-flex items-center gap-1.5 px-3 py-1 rounded-full bg-emerald-500/15 border border-emerald-400/35 text-emerald-300 text-xs font-semibold">
                <ShieldCheck className="w-3.5 h-3.5" /> 0 Giant-Gene &amp; 0 CHIP False Positives
              </span>
            </div>

            <div className="max-w-4xl space-y-3">
              <h1 className="text-3xl sm:text-5xl font-extrabold tracking-tight text-white leading-[1.12]">
                Exact Bayesian Gaussian Meta-Regression Uncovers{' '}
                <span className="text-transparent bg-clip-text bg-gradient-to-r from-sky-300 via-cyan-200 to-emerald-300">
                  43 New Standing Height Genes
                </span>{' '}
                Beyond Kosmicki et al. (<span className="italic">Nature</span> 2026)
              </h1>
              <p className="text-slate-300 text-sm sm:text-base leading-relaxed">
                Applying exact closed-form conjugate Bayesian Gaussian meta-regression across{' '}
                <strong className="text-white">11,917,677 LD-pruned rare protein-altering coding variants</strong>{' '}
                (<code className="text-sky-300">AAF ≤ 0.001</code>, <code className="text-sky-300">|r| ≤ 0.05</code>) in{' '}
                <strong className="text-white">826,066 exomes</strong> (already conditioned on 3,034 common height variants) resolves{' '}
                <strong className="text-white">228 bidirectional standing height genes</strong> (
                <span className="text-rose-300 font-semibold">166 Short −</span> /{' '}
                <span className="text-emerald-300 font-semibold">62 Tall +</span> at log₁₀ BF_joint ≥ 2.0) and rescues{' '}
                <strong className="text-sky-300">43 new genes missed by Kosmicki’s exome-wide GENE_P_NonSyn</strong>—including{' '}
                <strong className="text-rose-300">23 missed by every single one of Kosmicki’s 70+ discrete masks</strong> and{' '}
                <strong className="text-emerald-300">12 primary discoveries</strong> (log₁₀ BF_joint ≥ 3.0).
              </p>
              <div className="flex flex-wrap items-center gap-2.5 pt-2">
                <a
                  href="#methodology"
                  className="inline-flex items-center gap-1.5 px-3.5 py-2 rounded-xl bg-sky-500 hover:bg-sky-400 text-slate-950 text-xs font-bold transition shadow-lg shadow-sky-500/20"
                >
                  <FileText className="w-3.5 h-3.5" /> Read Nature Genetics-Style Manuscript (11 pp.)
                </a>
                <a
                  href="./docs/height_bayesian_metaregression_manuscript.pdf"
                  download="height_bayesian_metaregression_manuscript.pdf"
                  className="inline-flex items-center gap-1.5 px-3.5 py-2 rounded-xl bg-slate-900/90 hover:bg-slate-800 border border-slate-700 text-xs font-semibold text-slate-200 transition"
                >
                  Download PDF <ExternalLink className="w-3 h-3" />
                </a>
                <a
                  href="https://github.com/marivascruz/gaussian-metaregression"
                  target="_blank"
                  rel="noopener noreferrer"
                  className="inline-flex items-center gap-1.5 px-3.5 py-2 rounded-xl bg-emerald-500/10 hover:bg-emerald-500/20 border border-emerald-400/35 text-xs font-semibold text-emerald-200 transition"
                >
                  bgmr Package &amp; Claude Skills <ExternalLink className="w-3 h-3" />
                </a>
              </div>
            </div>

            {/* KPI Grid */}
            <div className="grid grid-cols-2 sm:grid-cols-3 lg:grid-cols-6 gap-3 pt-2">
              {[
                { val: '826,066', lbl: 'Discovery Exomes', sub: 'Kosmicki et al. 2026', col: 'text-white' },
                { val: `${c.total_ge_2}`, lbl: 'Height Genes (≥2.0)', sub: `${c.total_ge_3} at ≥3.0 • ${c.total_ge_4} at ≥4.0`, col: 'text-sky-300' },
                { val: `${c.new_genep_ge_2} New`, lbl: 'Missed by GENE_P', sub: `${c.new_genep_ge_3} primary (≥3.0)`, col: 'text-cyan-300' },
                { val: `${c.new_all_masks_ge_2}`, lbl: 'Missed by ALL Masks', sub: 'Failed all 70+ tests', col: 'text-rose-300' },
                { val: `${c.short_ge_2}S / ${c.tall_ge_2}T`, lbl: 'Bidirectional Polarity', sub: `${c.short_new_ge_2}S / ${c.tall_new_ge_2}T among new`, col: 'text-emerald-300' },
                { val: `${c.beyond_top207_ge_2}`, lbl: 'Beyond Top-207', sub: `${c.beyond_top207_ge_4} decisive (≥4.0)`, col: 'text-amber-300' },
              ].map((k) => (
                <div key={k.lbl} className="rounded-2xl bg-slate-950/75 border border-slate-800/90 p-3.5">
                  <div className={`text-xl sm:text-2xl font-extrabold font-mono ${k.col}`}>{k.val}</div>
                  <div className="text-xs font-semibold text-slate-200 mt-0.5">{k.lbl}</div>
                  <div className="text-[10px] text-slate-400 mt-0.5">{k.sub}</div>
                </div>
              ))}
            </div>

            {/* Quick Spotlight Gene Buttons */}
            <div className="flex flex-wrap items-center gap-2 pt-1">
              <span className="text-xs font-semibold text-slate-400 inline-flex items-center gap-1 mr-1">
                <Sparkles className="w-3.5 h-3.5 text-amber-400" /> Jump to Landmark New Discoveries:
              </span>
              {[
                { g: 'H1-10', tag: '+4.97 ▼' },
                { g: 'SMAD3', tag: '+4.26 ▲' },
                { g: 'CHSY1', tag: '+3.96 ▼' },
                { g: 'CSNK2A2', tag: '+3.84 ▼ P=0.014!' },
                { g: 'HP1BP3', tag: '+3.63 ▼' },
                { g: 'TLK2', tag: '+3.61 ▼' },
                { g: 'USP14', tag: '+3.22 ▼ P=0.010!' },
                { g: 'SOCS2', tag: '+2.06 ▲ +6.4cm' },
                { g: 'GDF11', tag: '+2.23 ▲ +6.9cm' },
                { g: 'TET2', tag: '+2.19 ▲ vs CHIP' },
                { g: 'NPPC', tag: '+4.27 ▼ CNP' },
              ].map((item) => (
                <button
                  key={item.g}
                  onClick={() => jumpToGene(item.g)}
                  className="px-2.5 py-1 rounded-lg bg-slate-900/90 hover:bg-sky-500/20 border border-slate-700 hover:border-sky-400 text-[11px] font-mono font-semibold text-slate-200 hover:text-sky-200 transition"
                >
                  <span className="text-white">{item.g}</span>{' '}
                  <span className={item.tag.includes('▲') ? 'text-emerald-300' : 'text-rose-300'}>{item.tag}</span>
                </button>
              ))}
            </div>
          </div>
        </section>

        {/* SIX PHYSIOLOGICAL AXES SECTION */}
        <section id="biology" className="scroll-mt-24 space-y-6">
          <div>
            <div className="inline-flex items-center gap-2 px-3 py-1 rounded-full bg-amber-500/10 border border-amber-500/30 text-amber-300 text-xs font-semibold mb-3">
              <Sparkles className="w-3.5 h-3.5" />
              PINPOINTED BIOLOGY OF THE NEW STANDING HEIGHT GENES
            </div>
            <h2 className="text-2xl md:text-3xl font-bold text-white tracking-tight">
              Six Coherent Skeletal, Endocrine &amp; Chromatin Axes Uncovered Beyond Kosmicki
            </h2>
            <p className="text-slate-400 text-sm mt-1 max-w-3xl">
              Every newly rescued gene maps onto concrete human growth physiology—spanning growth-hormone and TGF-β tall-stature brakes, linker-histone IGF-1 chromatin compaction, aggrecan/collagen biosynthesis, and clean somatic CHIP separation. Click any gene pill below to inspect its variant-level data.
            </p>
          </div>

          <div className="grid grid-cols-1 md:grid-cols-2 lg:grid-cols-3 gap-5">
            {summary.bio_modules.map((m) => (
              <div
                key={m.id}
                className="rounded-2xl border border-slate-800/90 bg-slate-950/75 p-5 flex flex-col justify-between space-y-4 hover:border-slate-700 transition shadow-lg"
              >
                <div className="space-y-2.5">
                  <div className="flex items-center gap-2">
                    <span className="w-2.5 h-2.5 rounded-full shrink-0" style={{ backgroundColor: m.color }} />
                    <h3 className="text-sm font-bold text-white leading-snug">{m.title}</h3>
                  </div>
                  <div className="text-[11px] font-semibold text-slate-400 flex items-center gap-1">
                    {m.direction_mix.includes('Tall') ? (
                      <ArrowUpRight className="w-3.5 h-3.5 text-emerald-400 shrink-0" />
                    ) : (
                      <ArrowDownRight className="w-3.5 h-3.5 text-rose-400 shrink-0" />
                    )}
                    {m.direction_mix}
                  </div>
                  <p className="text-xs text-slate-300 leading-relaxed">{m.summary}</p>
                </div>

                <div className="space-y-2 pt-2 border-t border-slate-800/80">
                  <div className="flex flex-wrap gap-1.5">
                    {m.new_genes.map((g) => (
                      <button
                        key={g}
                        onClick={() => jumpToGene(g)}
                        className="px-2 py-0.5 rounded-md bg-sky-500/15 hover:bg-sky-500/30 border border-sky-500/40 text-[11px] font-mono font-bold text-sky-200 transition"
                      >
                        ★ {g}
                      </button>
                    ))}
                    {m.beyond207_genes.map((g) => (
                      <button
                        key={g}
                        onClick={() => jumpToGene(g)}
                        className="px-2 py-0.5 rounded-md bg-amber-500/15 hover:bg-amber-500/30 border border-amber-500/35 text-[11px] font-mono font-semibold text-amber-200 transition"
                      >
                        {g}
                      </button>
                    ))}
                  </div>
                </div>
              </div>
            ))}
          </div>
        </section>

        {/* EFFECT-SIZE RANKINGS VS ACAN */}
        <EffectSizeRankingsSection onSelectGene={jumpToGene} />

        {/* 3BLUE1BROWN VIDEO & INTERACTIVE STUDIO */}
        <Studio3B1B gradients={gradients} chapters={chapters} />

        {/* INTERACTIVE 4-AXIS DRIVER EXPLORER */}
        <DriverExplorer
          discoveries={discoveries}
          gradients={gradients}
          externalSelectedGene={selectedGene}
        />

        {/* EXACT-UNIVERSE PATHWAY ENRICHMENT */}
        <PathwayExplorer pathways={pathways} onSelectGene={jumpToGene} />

        {/* TECHNICAL REPORT PDF & CALIBRATION */}
        <MethodologyPdfSection summary={summary} />
      </main>

      <footer className="border-t border-slate-800/80 py-8 mt-12 text-center text-xs text-slate-500">
        <div className="max-w-7xl mx-auto px-4 space-y-1.5">
          <p>
            <strong className="text-slate-300">Rivas Lab • Agentic Genomic Discovery</strong> — Exact Closed-Form Bayesian Gaussian Meta-Regression on Standing Height Exomes (Kosmicki, Ganel et al., <em>Nature</em> 2026; Figshare{' '}
            <a
              href="https://figshare.com/articles/dataset/Summary_statistics_for_Kosmicki_Ganel_et_al_Nature_2026/34056885"
              target="_blank"
              rel="noopener noreferrer"
              className="text-sky-400 hover:underline"
            >
              34056885
            </a>
            ).
          </p>
          <p className="text-[11px] text-slate-600">
            Zero UK Biobank LD files retained locally • Strictly germline protein-altering GENCODE v44 coding variants (AAF ≤ 0.001, |r| ≤ 0.05) • Explicit log₁₀ Bayes factor evidence throughout.
          </p>
        </div>
      </footer>
    </div>
  );
}

export default App;
