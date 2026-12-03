import React, { useMemo, useRef, useState } from 'react';
import { Play, Sliders, BarChart3, Film, Sparkles, CheckCircle2 } from 'lucide-react';
import { MathTex } from './MathTex';
import type { GeneGradient, VideoChaptersData } from '../types';

interface Props {
  gradients: Record<string, GeneGradient>;
  chapters: VideoChaptersData | null;
}

const SIM_PRESETS = [
  { name: 'H1-10 (New #1, Short)', alpha: -0.02, bAm: -0.14, bLof: -0.44, sigma: 0.5, note: 'Continuous AlphaMissense slope (−3.8 cm at AM ≥ 0.85); Kosmicki GENE_P = 4.8e-6' },
  { name: 'SMAD3 (New, Tall)', alpha: 0.02, bAm: 0.095, bLof: 0.52, sigma: 0.5, note: 'Loeys-Dietz TGF-β Marfanoid tall stature; Kosmicki GENE_P = 5.6e-6' },
  { name: 'CSNK2A2 (Invisible, Short)', alpha: 0.01, bAm: -0.105, bLof: -0.14, sigma: 0.5, note: 'Completely invisible in Kosmicki (GENE_P = 0.014); pure AM gradient' },
  { name: 'CHSY1 (New, pLoF Short)', alpha: 0.0, bAm: -0.02, bLof: -0.61, sigma: 0.5, note: 'Temtamy syndrome chondroitin sulfate synthase (−4.9 cm pLoFs)' },
  { name: 'TET2 (CHIP vs Germline)', alpha: 0.01, bAm: 0.045, bLof: 0.01, sigma: 0.5, note: '743 blood CHIP pLoFs = null; 291 germline AM ≥ 0.85 drive Tall (+)' },
  { name: 'Null Giant (MUC16)', alpha: 0.0, bAm: 0.0, bLof: 0.0, sigma: 0.5, note: 'Zero signal across 17,823 variants → negative log₁₀ BF (−1.68)' },
];

const FEATURED_GRADIENT_GENES = [
  'H1-10', 'SMAD3', 'CSNK2A2', 'HP1BP3', 'TLK2', 'CHSY1', 'KLHL36', 'USP14',
  'COLGALT1', 'USP51', 'ZYG11B', 'SOCS2', 'GDF11', 'CDKN1B', 'TET2', 'RFLNA',
  'GAB1', 'BCL9L', 'NPPC', 'SPIN4', 'DNMT3A', 'ASXL1',
];

export const Studio3B1B: React.FC<Props> = ({ gradients, chapters }) => {
  const [tab, setTab] = useState<'video' | 'sim' | 'gradients'>('video');
  const videoRef = useRef<HTMLVideoElement | null>(null);
  const [activeChapter, setActiveChapter] = useState<number>(1);

  // Interactive Exact Conjugate Gaussian Meta-Regression Simulator state
  const [alphaTrue, setAlphaTrue] = useState<number>(-0.02);
  const [betaAmTrue, setBetaAmTrue] = useState<number>(-0.14);
  const [betaLofTrue, setBetaLofTrue] = useState<number>(-0.44);
  const [priorScale, setPriorScale] = useState<number>(0.5);
  const [selectedGradGene, setSelectedGradGene] = useState<string>('H1-10');

  const jumpToChapter = (sec: number, id: number) => {
    setActiveChapter(id);
    if (videoRef.current) {
      videoRef.current.currentTime = sec;
      videoRef.current.play().catch(() => {});
    }
  };

  // Deterministic synthetic 60-variant gene evaluated with exact closed-form Equation (2)
  const simResult = useMemo(() => {
    const pts: { xAm: number; amRaw: number; isLof: boolean; y: number; w: number }[] = [];
    let seed = 1337;
    const rand = () => {
      seed = (seed * 16807) % 2147483647;
      return (seed - 1) / 2147483646;
    };
    const randn = () => {
      const u1 = Math.max(1e-6, rand());
      const u2 = rand();
      return Math.sqrt(-2 * Math.log(u1)) * Math.cos(2 * Math.PI * u2);
    };
    for (let i = 0; i < 65; i++) {
      const isLof = i >= 55;
      const amRaw = isLof ? 0.35 : Math.min(0.99, Math.max(0.02, (i / 54) * 0.96 + 0.02));
      const xAm = -Math.log(1 - amRaw);
      const mac = isLof ? 4 : 3 + (i % 7) * 3;
      const se = 0.88 / Math.sqrt(mac);
      const w = 1 / (se * se);
      const mu = alphaTrue + (isLof ? betaLofTrue : betaAmTrue * xAm);
      const y = mu + randn() * se * 0.65;
      pts.push({ xAm, amRaw, isLof, y, w });
    }
    const W0 = pts.reduce((a, p) => a + p.w, 0);
    const meanXam = pts.reduce((a, p) => a + p.w * p.xAm, 0) / W0;
    const meanXlof = pts.reduce((a, p) => a + p.w * (p.isLof ? 1 : 0), 0) / W0;

    // Exact conjugate 1D Gaussian log10 BF formula
    const tau0 = 0.01;
    const rInt = pts.reduce((a, p) => a + p.w * p.y, 0);
    const lml0 = 0.5 * (rInt * rInt) / (W0 + 1 / (tau0 * tau0)) - 0.5 * Math.log(1 + tau0 * tau0 * W0);
    const sInt2 = tau0 * tau0 + priorScale * priorScale;
    const lmlInt = 0.5 * (rInt * rInt) / (W0 + 1 / sInt2) - 0.5 * Math.log(1 + sInt2 * W0);
    const bfInt = (lmlInt - lml0) / Math.LN10;

    const singleAxisBf = (getX: (p: typeof pts[0]) => number) => {
      const h = pts.reduce((a, p) => a + p.w * getX(p) * getX(p), 0);
      const r = pts.reduce((a, p) => a + p.w * p.y * getX(p), 0);
      const s2 = priorScale * priorScale;
      const lml = 0.5 * (r * r) / (h + 1 / s2) - 0.5 * Math.log(1 + s2 * h);
      return lml / Math.LN10;
    };
    const bfAm = singleAxisBf((p) => p.xAm - meanXam);
    const bfLof = singleAxisBf((p) => (p.isLof ? 1 : 0) - meanXlof);
    const maxSlope = Math.max(bfAm, bfLof);
    const bfJoint = Math.log10((Math.pow(10, bfInt) + Math.pow(10, maxSlope) + Math.pow(10, bfInt + maxSlope)) / 3);

    return { pts, bfInt, bfAm, bfLof, bfJoint };
  }, [alphaTrue, betaAmTrue, betaLofTrue, priorScale]);

  const gradObj = gradients[selectedGradGene] || gradients['H1-10'];

  return (
    <section id="studio" className="scroll-mt-24 space-y-6">
      <div className="flex flex-col md:flex-row md:items-end justify-between gap-4">
        <div>
          <div className="inline-flex items-center gap-2 px-3 py-1 rounded-full bg-sky-500/10 border border-sky-500/30 text-sky-300 text-xs font-semibold mb-3">
            <Film className="w-3.5 h-3.5" />
            3BLUE1BROWN VISUAL STUDIO &amp; INTERACTIVE GAUSSIAN LAB
          </div>
          <h2 className="text-2xl md:text-3xl font-bold text-white tracking-tight">
            Watch the 1080p Narrated Explainer or Probe the Exact Math Live
          </h2>
        </div>

        <div className="flex flex-wrap items-center gap-1.5 bg-slate-900/90 p-1 rounded-xl border border-slate-800">
          <button
            onClick={() => setTab('video')}
            className={`px-3.5 py-2 rounded-lg text-xs font-semibold inline-flex items-center gap-1.5 transition ${
              tab === 'video' ? 'bg-sky-500 text-slate-950 shadow' : 'text-slate-400 hover:text-white'
            }`}
          >
            <Play className="w-3.5 h-3.5" /> 1080p 3B1B Video
          </button>
          <button
            onClick={() => setTab('sim')}
            className={`px-3.5 py-2 rounded-lg text-xs font-semibold inline-flex items-center gap-1.5 transition ${
              tab === 'sim' ? 'bg-amber-400 text-slate-950 shadow' : 'text-slate-400 hover:text-white'
            }`}
          >
            <Sliders className="w-3.5 h-3.5" /> Exact Gaussian Simulator
          </button>
          <button
            onClick={() => setTab('gradients')}
            className={`px-3.5 py-2 rounded-lg text-xs font-semibold inline-flex items-center gap-1.5 transition ${
              tab === 'gradients' ? 'bg-emerald-400 text-slate-950 shadow' : 'text-slate-400 hover:text-white'
            }`}
          >
            <BarChart3 className="w-3.5 h-3.5" /> Real Variant Gradients (81 Genes)
          </button>
        </div>
      </div>

      {/* TAB 1: 1080P 3BLUE1BROWN VIDEO THEATER */}
      {tab === 'video' && (
        <div className="grid grid-cols-1 lg:grid-cols-3 gap-6">
          <div className="lg:col-span-2 rounded-2xl border border-slate-800 bg-[#080c16] overflow-hidden shadow-2xl">
            <video
              ref={videoRef}
              controls
              playsInline
              preload="metadata"
              className="w-full aspect-video bg-black"
              src="./video/height_bayesian_gaussian_3b1b_explainer.mp4"
            />
            <div className="px-5 py-3.5 border-t border-slate-800/80 flex flex-wrap items-center justify-between gap-2 text-xs text-slate-400">
              <span>
                1920×1080 @ 24 fps H.264 + Neural Narration •{' '}
                <strong className="text-sky-300">{chapters?.total_mmss ?? '4:30'}</strong>
              </span>
              <a
                href="./video/height_bayesian_gaussian_3b1b_explainer.mp4"
                download
                className="text-sky-400 hover:text-sky-300 font-semibold underline underline-offset-2"
              >
                Download 1080p MP4
              </a>
            </div>
          </div>

          <div className="rounded-2xl border border-slate-800 bg-slate-950/80 p-4 flex flex-col justify-between">
            <div>
              <h3 className="text-xs font-bold uppercase tracking-wider text-sky-400 mb-3 flex items-center gap-1.5">
                <Sparkles className="w-3.5 h-3.5" /> Interactive Video Chapters (8 Parts)
              </h3>
              <div className="space-y-1.5">
                {(chapters?.chapters || []).map((ch) => (
                  <button
                    key={ch.id}
                    onClick={() => jumpToChapter(ch.start, ch.id)}
                    className={`w-full text-left px-3 py-2 rounded-xl border transition flex items-center justify-between gap-2 ${
                      activeChapter === ch.id
                        ? 'bg-sky-500/15 border-sky-500/50 text-white'
                        : 'bg-slate-900/60 border-slate-800/80 text-slate-300 hover:border-slate-700 hover:bg-slate-900'
                    }`}
                  >
                    <div className="min-w-0">
                      <div className="text-[11px] font-semibold truncate">
                        <span className="text-sky-400 font-mono mr-1.5">{ch.id}.</span>
                        {ch.short}
                      </div>
                    </div>
                    <span className="text-[10px] font-mono px-2 py-0.5 rounded bg-slate-950 border border-slate-800 text-sky-300 shrink-0">
                      {ch.timestamp}
                    </span>
                  </button>
                ))}
              </div>
            </div>
            <p className="text-[11px] text-slate-500 mt-4 leading-relaxed border-t border-slate-800/80 pt-3">
              Narrated cleanly using biological pathway descriptions (zero spoken alphanumeric gene symbols) with explicit <strong className="text-slate-300">log₁₀ Bayes factor</strong> notation and real 826,066-exome curves rendered on screen.
            </p>
          </div>
        </div>
      )}

      {/* TAB 2: INTERACTIVE EXACT CONJUGATE GAUSSIAN META-REGRESSION SIMULATOR */}
      {tab === 'sim' && (
        <div className="rounded-2xl border border-slate-800 bg-[#080c16] p-6 space-y-6 shadow-2xl">
          <div className="flex flex-wrap items-center gap-2">
            <span className="text-xs font-semibold text-slate-400 mr-1">Load Real Gene Archetype:</span>
            {SIM_PRESETS.map((p) => (
              <button
                key={p.name}
                onClick={() => {
                  setAlphaTrue(p.alpha);
                  setBetaAmTrue(p.bAm);
                  setBetaLofTrue(p.bLof);
                  setPriorScale(p.sigma);
                }}
                title={p.note}
                className="px-2.5 py-1 rounded-lg bg-slate-900 hover:bg-sky-500/20 border border-slate-700 hover:border-sky-400 text-[11px] font-semibold text-slate-200 transition"
              >
                {p.name}
              </button>
            ))}
          </div>

          <div className="grid grid-cols-1 lg:grid-cols-12 gap-6 items-start">
            {/* SVG 3Blue1Brown Plot */}
            <div className="lg:col-span-7 rounded-xl border border-slate-800 bg-[#0c1322] p-4">
              <div className="flex items-center justify-between mb-2 text-xs">
                <span className="font-semibold text-sky-300">Continuous AlphaMissense Dose-Response + pLoF Contrast</span>
                <span className="font-mono text-slate-400">1 SD ≈ 8.0 cm stature</span>
              </div>
              <svg viewBox="0 0 600 320" className="w-full h-auto">
                {/* Grid */}
                {[-0.8, -0.4, 0, 0.4, 0.8].map((yv) => {
                  const py = 160 - yv * 140;
                  return (
                    <g key={yv}>
                      <line x1={55} x2={575} y1={py} y2={py} stroke={yv === 0 ? '#64748b' : '#1e293b'} strokeWidth={yv === 0 ? 1.4 : 0.9} />
                      <text x={48} y={py + 4} textAnchor="end" fill="#94a3b8" fontSize="10" fontFamily="JetBrains Mono">
                        {yv >= 0 ? `+${yv.toFixed(1)}` : yv.toFixed(1)}
                      </text>
                    </g>
                  );
                })}
                {/* Divider before pLoF column */}
                <line x1={485} x2={485} y1={20} y2={290} stroke="#334155" strokeDasharray="4 4" />
                <text x={270} y={308} textAnchor="middle" fill="#cbd5e1" fontSize="11" fontWeight="bold">
                  Continuous AlphaMissense Pathogenicity (0 → 1)
                </text>
                <text x={530} y={308} textAnchor="middle" fill="#f87171" fontSize="11" fontWeight="bold">
                  pLoF
                </text>

                {/* Smooth curve */}
                <path
                  d={Array.from({ length: 50 }, (_, k) => {
                    const am = 0.02 + (k / 49) * 0.96;
                    const xAm = -Math.log(1 - am);
                    const y = Math.max(-1.0, Math.min(1.0, alphaTrue + betaAmTrue * xAm));
                    const px = 65 + am * 405;
                    const py = 160 - y * 140;
                    return `${k === 0 ? 'M' : 'L'} ${px.toFixed(1)} ${py.toFixed(1)}`;
                  }).join(' ')}
                  fill="none"
                  stroke="#38bdf8"
                  strokeWidth={3.2}
                />

                {/* pLoF mean bar */}
                <line
                  x1={502}
                  x2={558}
                  y1={160 - Math.max(-1.0, Math.min(1.0, alphaTrue + betaLofTrue)) * 140}
                  y2={160 - Math.max(-1.0, Math.min(1.0, alphaTrue + betaLofTrue)) * 140}
                  stroke="#fb7185"
                  strokeWidth={3.6}
                />

                {/* Variant scatter points */}
                {simResult.pts.map((p, i) => {
                  const px = p.isLof ? 506 + ((i - 55) / 9) * 48 : 65 + p.amRaw * 405;
                  const yc = Math.max(-1.0, Math.min(1.0, p.y));
                  const py = 160 - yc * 140;
                  const fill = p.isLof ? '#f43f5e' : p.amRaw >= 0.85 ? '#facc15' : p.amRaw >= 0.56 ? '#38bdf8' : '#64748b';
                  return <circle key={i} cx={px} cy={py} r={p.isLof ? 4.8 : 4.0} fill={fill} fillOpacity={0.85} stroke="#0f172a" strokeWidth={0.7} />;
                })}
              </svg>
              <div className="mt-2 pt-2 border-t border-slate-800/80 text-center">
                <MathTex
                  tex="\log p(\mathbf{b}_g \mid M, \boldsymbol{\sigma}) - C_g = \tfrac{1}{2}\mathbf{r}^\top \mathbf{J}^{-1}\mathbf{r} - \tfrac{1}{2}\log\det(\mathbf{I}_d + \mathbf{D}_\sigma \mathbf{H}_{\mathrm{lik}} \mathbf{D}_\sigma)"
                  display
                />
              </div>
            </div>

            {/* Sliders + Live log10(BF) Meters */}
            <div className="lg:col-span-5 space-y-4">
              <div className="rounded-xl border border-slate-800 bg-slate-900/70 p-4 space-y-3">
                <div>
                  <div className="flex justify-between text-xs mb-1">
                    <span className="text-amber-300 font-semibold">AlphaMissense Slope (β_AM, SD/unit)</span>
                    <span className="font-mono text-white">{betaAmTrue >= 0 ? `+${betaAmTrue.toFixed(3)}` : betaAmTrue.toFixed(3)}</span>
                  </div>
                  <input type="range" min={-0.25} max={0.25} step={0.005} value={betaAmTrue} onChange={(e) => setBetaAmTrue(parseFloat(e.target.value))} className="w-full accent-amber-400" />
                </div>
                <div>
                  <div className="flex justify-between text-xs mb-1">
                    <span className="text-rose-300 font-semibold">pLoF Effect Shift (β_LoF, SD)</span>
                    <span className="font-mono text-white">{betaLofTrue >= 0 ? `+${betaLofTrue.toFixed(2)}` : betaLofTrue.toFixed(2)} SD ({(betaLofTrue * 8).toFixed(1)} cm)</span>
                  </div>
                  <input type="range" min={-1.0} max={1.0} step={0.02} value={betaLofTrue} onChange={(e) => setBetaLofTrue(parseFloat(e.target.value))} className="w-full accent-rose-400" />
                </div>
                <div>
                  <div className="flex justify-between text-xs mb-1">
                    <span className="text-sky-300 font-semibold">Baseline Intercept (α, SD)</span>
                    <span className="font-mono text-white">{alphaTrue >= 0 ? `+${alphaTrue.toFixed(2)}` : alphaTrue.toFixed(2)} SD</span>
                  </div>
                  <input type="range" min={-0.3} max={0.3} step={0.01} value={alphaTrue} onChange={(e) => setAlphaTrue(parseFloat(e.target.value))} className="w-full accent-sky-400" />
                </div>
                <div>
                  <div className="flex justify-between text-xs mb-1">
                    <span className="text-purple-300 font-semibold">Gaussian Prior Scale (σ, SD)</span>
                    <span className="font-mono text-white">{priorScale.toFixed(2)} SD</span>
                  </div>
                  <input type="range" min={0.1} max={1.0} step={0.05} value={priorScale} onChange={(e) => setPriorScale(parseFloat(e.target.value))} className="w-full accent-purple-400" />
                </div>
              </div>

              {/* Exact Live log10(BF) Meters */}
              <div className="rounded-xl border border-sky-500/30 bg-sky-950/20 p-4 space-y-2.5">
                <div className="flex items-center justify-between">
                  <span className="text-xs font-bold text-white uppercase tracking-wider">Live Exact log₁₀ BF Readout</span>
                  <span className={`px-2 py-0.5 rounded font-mono text-xs font-bold ${simResult.bfJoint >= 2 ? 'bg-emerald-500/20 text-emerald-300' : 'bg-slate-800 text-slate-400'}`}>
                    log₁₀ BF_joint = {simResult.bfJoint >= 0 ? `+${simResult.bfJoint.toFixed(2)}` : simResult.bfJoint.toFixed(2)}
                  </span>
                </div>
                {[
                  { lbl: 'Baseline Intercept (α)', val: simResult.bfInt, col: 'bg-sky-400' },
                  { lbl: 'Slope of AlphaMissense (M2)', val: simResult.bfAm, col: 'bg-amber-400' },
                  { lbl: 'Slope of pLoF (M1)', val: simResult.bfLof, col: 'bg-rose-400' },
                ].map((m) => (
                  <div key={m.lbl} className="space-y-1">
                    <div className="flex justify-between text-[11px]">
                      <span className="text-slate-300">{m.lbl}</span>
                      <span className="font-mono font-semibold text-white">{m.val >= 0 ? `+${m.val.toFixed(2)}` : m.val.toFixed(2)}</span>
                    </div>
                    <div className="h-2 rounded-full bg-slate-900 overflow-hidden">
                      <div
                        className={`h-full ${m.col} transition-all duration-150`}
                        style={{ width: `${Math.max(3, Math.min(100, ((m.val + 2) / 10) * 100))}%` }}
                      />
                    </div>
                  </div>
                ))}
              </div>
            </div>
          </div>
        </div>
      )}

      {/* TAB 3: REAL 826,066-EXOME VARIANT DOSE-RESPONSE GRADIENT VIEWER */}
      {tab === 'gradients' && gradObj && (
        <div className="rounded-2xl border border-slate-800 bg-[#080c16] p-6 space-y-5 shadow-2xl">
          <div className="flex flex-wrap items-center gap-1.5">
            {FEATURED_GRADIENT_GENES.filter((g) => Boolean(gradients[g])).map((g) => (
              <button
                key={g}
                onClick={() => setSelectedGradGene(g)}
                className={`px-2.5 py-1 rounded-lg text-xs font-mono font-semibold border transition ${
                  selectedGradGene === g
                    ? 'bg-emerald-500/20 border-emerald-400 text-emerald-200'
                    : 'bg-slate-900 border-slate-800 text-slate-400 hover:text-white hover:border-slate-700'
                }`}
              >
                {g}
              </button>
            ))}
          </div>

          <div className="grid grid-cols-1 lg:grid-cols-12 gap-6 items-center">
            <div className="lg:col-span-8 rounded-xl border border-slate-800 bg-[#0c1322] p-4">
              <div className="flex flex-wrap items-center justify-between gap-2 mb-3">
                <div>
                  <h3 className="text-base font-bold text-white font-mono">
                    {gradObj.gene}{' '}
                    <span className="text-xs font-sans font-normal text-slate-400">
                      ({gradObj.n_variants.toLocaleString()} independent rare coding variants; {gradObj.n_plof} pLoFs)
                    </span>
                  </h3>
                </div>
                <div className="flex items-center gap-2 text-[11px] font-mono">
                  <span className="px-2 py-0.5 rounded bg-emerald-500/15 text-emerald-300 border border-emerald-500/30 inline-flex items-center gap-1">
                    <CheckCircle2 className="w-3 h-3" /> LOO-1 log₁₀ BF = {gradObj.bf_loo1_max_axis >= 0 ? `+${gradObj.bf_loo1_max_axis.toFixed(2)}` : gradObj.bf_loo1_max_axis.toFixed(2)}
                  </span>
                </div>
              </div>

              {/* Clean SVG Bar Chart with 95% CI Error Bars */}
              {(() => {
                const vals = gradObj.bins.map((b) => b.mean_sd ?? 0);
                const errs = gradObj.bins.map((b) => (b.se_sd ? 1.96 * b.se_sd : 0));
                const maxAbs = Math.max(0.28, ...vals.map((v, i) => Math.abs(v) + errs[i])) * 1.18;
                const yMap = (v: number) => 155 - (v / maxAbs) * 120;
                const y0 = yMap(0);
                const colors = ['#64748b', '#94a3b8', '#38bdf8', '#f59e0b', '#f43f5e'];
                return (
                  <svg viewBox="0 0 620 315" className="w-full h-auto">
                    {[-1, -0.5, 0, 0.5, 1].map((frac) => {
                      const v = frac * maxAbs;
                      const py = yMap(v);
                      return (
                        <g key={frac}>
                          <line x1={62} x2={595} y1={py} y2={py} stroke={frac === 0 ? '#94a3b8' : '#1e293b'} strokeWidth={frac === 0 ? 1.4 : 0.9} />
                          <text x={55} y={py + 4} textAnchor="end" fill="#94a3b8" fontSize="10" fontFamily="JetBrains Mono">
                            {v >= 0 ? `+${v.toFixed(2)}` : v.toFixed(2)}
                          </text>
                        </g>
                      );
                    })}
                    {gradObj.bins.map((b, i) => {
                      const cx = 115 + i * 105;
                      const v = b.mean_sd ?? 0;
                      const e = b.se_sd ? 1.96 * b.se_sd : 0;
                      const py = yMap(v);
                      const top = Math.min(py, y0);
                      const h = Math.max(2, Math.abs(py - y0));
                      const yHi = yMap(v + e);
                      const yLo = yMap(v - e);
                      return (
                        <g key={b.label}>
                          <rect x={cx - 32} y={top} width={64} height={h} rx={4} fill={colors[i]} fillOpacity={0.86} />
                          {b.se_sd && (
                            <g stroke="#e2e8f0" strokeWidth={1.6}>
                              <line x1={cx} x2={cx} y1={yHi} y2={yLo} />
                              <line x1={cx - 9} x2={cx + 9} y1={yHi} y2={yHi} />
                              <line x1={cx - 9} x2={cx + 9} y1={yLo} y2={yLo} />
                            </g>
                          )}
                          <text
                            x={cx}
                            y={v >= 0 ? Math.max(16, yHi - 8) : Math.min(286, yLo + 13)}
                            textAnchor="middle"
                            fill="#f8fafc"
                            fontSize="10"
                            fontFamily="JetBrains Mono"
                            fontWeight="bold"
                          >
                            {b.mean_sd !== null ? `${v >= 0 ? '+' : ''}${v.toFixed(2)} (n=${b.n})` : 'n=0'}
                          </text>
                          <text x={cx} y={306} textAnchor="middle" fill="#cbd5e1" fontSize="10.2" fontWeight="bold">
                            {['AM<0.34', '0.34–0.56', '0.56–0.85', 'AM≥0.85', 'pLoF'][i]}
                          </text>
                        </g>
                      );
                    })}
                  </svg>
                );
              })()}
            </div>

            <div className="lg:col-span-4 space-y-3">
              <div className="rounded-xl border border-slate-800 bg-slate-900/70 p-4 space-y-2 text-xs">
                <div className="font-bold text-sky-300 uppercase tracking-wider text-[11px]">Strata Breakdown (SD &amp; ≈ cm)</div>
                {gradObj.bins.map((b) => (
                  <div key={b.label} className="flex items-center justify-between py-1 border-b border-slate-800/70 last:border-0">
                    <span className="text-slate-300">{b.label}</span>
                    <span className="font-mono text-white">
                      {b.mean_sd !== null
                        ? `${b.mean_sd >= 0 ? '+' : ''}${b.mean_sd.toFixed(2)} SD (${b.mean_cm! >= 0 ? '+' : ''}${b.mean_cm!.toFixed(1)} cm) • n=${b.n}`
                        : '—'}
                    </span>
                  </div>
                ))}
              </div>
              <div className="rounded-xl border border-slate-800 bg-slate-900/50 p-3.5 text-[11px] text-slate-400 leading-relaxed">
                Leave-one-out verification drops the single strongest variant (max |Z| = <span className="font-mono text-white">{gradObj.top_variant_z}</span>, MAC = <span className="font-mono text-white">{gradObj.top_variant_mac}</span>) and confirms whether the multi-variant dose-response persists across independent rare alleles.
              </div>
            </div>
          </div>
        </div>
      )}
    </section>
  );
};
