import React, { useMemo, useState, useEffect } from 'react';
import { Search, Download, Sparkles, ArrowUpRight, ArrowDownRight, ShieldCheck, Layers } from 'lucide-react';
import type { GeneGradient, HeightDiscovery } from '../types';

interface Props {
  discoveries: HeightDiscovery[];
  gradients: Record<string, GeneGradient>;
  externalSelectedGene: string | null;
}

type ScopeFilter = 'all' | 'new_genep' | 'new_all_masks' | 'beyond_top207';

export const DriverExplorer: React.FC<Props> = ({ discoveries, gradients, externalSelectedGene }) => {
  const [scope, setScope] = useState<ScopeFilter>('new_genep');
  const [minBf, setMinBf] = useState<number>(2.0);
  const [dirFilter, setDirFilter] = useState<'all' | 'Short' | 'Tall'>('all');
  const [driverFilter, setDriverFilter] = useState<string>('all');
  const [query, setQuery] = useState<string>('');
  const [selectedGene, setSelectedGene] = useState<string>('H1-10');

  useEffect(() => {
    if (externalSelectedGene) {
      const hit = discoveries.find((d) => d.gene.toUpperCase() === externalSelectedGene.toUpperCase());
      if (hit) {
        setSelectedGene(hit.gene);
        // Ensure the gene is visible by broadening scope if needed
        if (scope === 'new_all_masks' && !hit.is_new_beyond_all_masks) setScope('all');
        else if (scope === 'new_genep' && !hit.is_new_beyond_genep) setScope('all');
        else if (scope === 'beyond_top207' && !hit.is_beyond_top207) setScope('all');
        if (hit.bf_joint < minBf) setMinBf(2.0);
      }
    }
  }, [externalSelectedGene, discoveries]);

  const filtered = useMemo(() => {
    const q = query.trim().toUpperCase();
    return discoveries.filter((d) => {
      if (d.bf_joint < minBf) return false;
      if (scope === 'new_genep' && !d.is_new_beyond_genep) return false;
      if (scope === 'new_all_masks' && !d.is_new_beyond_all_masks) return false;
      if (scope === 'beyond_top207' && !d.is_beyond_top207) return false;
      if (dirFilter === 'Short' && !d.direction.startsWith('Short')) return false;
      if (dirFilter === 'Tall' && !d.direction.startsWith('Tall')) return false;
      if (driverFilter !== 'all' && d.primary_driver !== driverFilter) return false;
      if (q && !d.gene.toUpperCase().includes(q) && !d.bio_note.toUpperCase().includes(q)) return false;
      return true;
    });
  }, [discoveries, scope, minBf, dirFilter, driverFilter, query]);

  const activeItem = useMemo(() => {
    return (
      discoveries.find((d) => d.gene === selectedGene) ||
      filtered[0] ||
      discoveries[0]
    );
  }, [discoveries, filtered, selectedGene]);

  const activeGrad = activeItem ? gradients[activeItem.gene] : undefined;

  return (
    <section id="explorer" className="scroll-mt-24 space-y-6">
      <div className="flex flex-col md:flex-row md:items-end justify-between gap-4">
        <div>
          <div className="inline-flex items-center gap-2 px-3 py-1 rounded-full bg-emerald-500/10 border border-emerald-500/30 text-emerald-300 text-xs font-semibold mb-3">
            <Layers className="w-3.5 h-3.5" />
            INTERACTIVE 4-AXIS LOG₁₀ BF EXPLORER • HEAD-TO-HEAD VS. KOSMICKI ET AL. (2026)
          </div>
          <h2 className="text-2xl md:text-3xl font-bold text-white tracking-tight">
            Pinpoint Every New Standing Height Gene &amp; Inspect Its Molecular Driver
          </h2>
          <p className="text-slate-400 text-sm mt-1 max-w-3xl">
            Default view isolates the <strong className="text-sky-300">43 new genes missed by Kosmicki’s exome-wide GENE_P_NonSyn (P ≥ 2.62×10⁻⁶)</strong>. Toggle scope below to inspect the 23 genes missed by <em>all 70+ Kosmicki masks</em>, the 98 genes beyond Kosmicki’s top 207 published hits, or all 228 standing-height discoveries.
          </p>
        </div>

        <a
          href="./data/height_discoveries_af001_r005.tsv"
          download
          className="inline-flex items-center gap-2 px-4 py-2 rounded-xl bg-slate-900 hover:bg-slate-800 border border-slate-700 text-xs font-semibold text-sky-300 transition self-start"
        >
          <Download className="w-3.5 h-3.5" /> Download Full 228-Gene TSV
        </a>
      </div>

      {/* Primary Scope Filter Bar */}
      <div className="rounded-2xl border border-slate-800 bg-slate-950/80 p-4 space-y-3.5">
        <div className="flex flex-wrap items-center gap-2">
          <button
            onClick={() => setScope('new_genep')}
            className={`px-3.5 py-2 rounded-xl text-xs font-bold border transition ${
              scope === 'new_genep'
                ? 'bg-sky-500/20 border-sky-400 text-sky-200 shadow-sm shadow-sky-500/20'
                : 'bg-slate-900 border-slate-800 text-slate-400 hover:text-white'
            }`}
          >
            ★ Restrict to New Hits Beyond Kosmicki GENE_P (43)
          </button>
          <button
            onClick={() => setScope('new_all_masks')}
            className={`px-3.5 py-2 rounded-xl text-xs font-bold border transition ${
              scope === 'new_all_masks'
                ? 'bg-rose-500/20 border-rose-400 text-rose-200'
                : 'bg-slate-900 border-slate-800 text-slate-400 hover:text-white'
            }`}
          >
            ★★ Missed by ALL 70+ Kosmicki Masks (23)
          </button>
          <button
            onClick={() => setScope('beyond_top207')}
            className={`px-3.5 py-2 rounded-xl text-xs font-bold border transition ${
              scope === 'beyond_top207'
                ? 'bg-amber-500/20 border-amber-400 text-amber-200'
                : 'bg-slate-900 border-slate-800 text-slate-400 hover:text-white'
            }`}
          >
            Beyond Kosmicki Top-207 Published (98)
          </button>
          <button
            onClick={() => setScope('all')}
            className={`px-3.5 py-2 rounded-xl text-xs font-bold border transition ${
              scope === 'all'
                ? 'bg-slate-200 border-white text-slate-950'
                : 'bg-slate-900 border-slate-800 text-slate-400 hover:text-white'
            }`}
          >
            All Exome-Wide Discoveries (228)
          </button>
        </div>

        <div className="flex flex-wrap items-center gap-3 pt-1">
          {/* Search */}
          <div className="relative flex-1 min-w-[200px]">
            <Search className="w-4 h-4 text-slate-500 absolute left-3 top-1/2 -translate-y-1/2" />
            <input
              type="text"
              value={query}
              onChange={(e) => setQuery(e.target.value)}
              placeholder="Search gene symbol or biology (e.g. SMAD3, CSNK2A2, dwarfism, IGF, Wnt)..."
              className="w-full pl-9 pr-3 py-2 rounded-xl bg-slate-900 border border-slate-800 focus:border-sky-500 focus:outline-none text-xs text-white placeholder-slate-500"
            />
          </div>

          {/* Threshold */}
          <div className="flex items-center gap-1 bg-slate-900 p-1 rounded-xl border border-slate-800 text-xs">
            {[2.0, 3.0, 4.0].map((thr) => (
              <button
                key={thr}
                onClick={() => setMinBf(thr)}
                className={`px-2.5 py-1 rounded-lg font-mono font-semibold transition ${
                  minBf === thr ? 'bg-sky-500 text-slate-950' : 'text-slate-400 hover:text-white'
                }`}
              >
                ≥{thr.toFixed(0)}
              </button>
            ))}
          </div>

          {/* Stature Polarity */}
          <div className="flex items-center gap-1 bg-slate-900 p-1 rounded-xl border border-slate-800 text-xs">
            {(['all', 'Short', 'Tall'] as const).map((d) => (
              <button
                key={d}
                onClick={() => setDirFilter(d)}
                className={`px-2.5 py-1 rounded-lg font-semibold transition ${
                  dirFilter === d
                    ? d === 'Tall'
                      ? 'bg-emerald-500 text-slate-950'
                      : d === 'Short'
                      ? 'bg-rose-500 text-white'
                      : 'bg-slate-700 text-white'
                    : 'text-slate-400 hover:text-white'
                }`}
              >
                {d === 'all' ? 'Short & Tall' : d === 'Short' ? '▼ Short (−)' : '▲ Tall (+)'}
              </button>
            ))}
          </div>

          {/* Primary Driver */}
          <select
            value={driverFilter}
            onChange={(e) => setDriverFilter(e.target.value)}
            className="px-3 py-2 rounded-xl bg-slate-900 border border-slate-800 text-xs text-slate-200 focus:border-sky-500 focus:outline-none"
          >
            <option value="all">All 4 Drivers</option>
            <option value="Slope of AlphaMissense">AlphaMissense Slope (M2)</option>
            <option value="Slope of pLoF">pLoF Slope (M1)</option>
            <option value="Baseline Intercept">Baseline Intercept (α)</option>
            <option value="Slope of Constraint">Constraint Slope (M3)</option>
          </select>
        </div>

        {/* Live Status Bar */}
        <div className="flex flex-wrap items-center justify-between text-xs text-slate-400 border-t border-slate-800/80 pt-2.5">
          <span>
            Showing <strong className="text-white font-mono">{filtered.length}</strong> of{' '}
            <strong className="text-slate-300 font-mono">{discoveries.length}</strong> standing height genes (log₁₀ BF_joint ≥ {minBf.toFixed(1)})
          </span>
          <span className="text-[11px] text-slate-500">Click any row to inspect 4-axis atomic log₁₀ BF &amp; real variant dose-response</span>
        </div>
      </div>

      {/* Main Split: Table (left 7 cols) + Live Gene Inspector (right 5 cols) */}
      <div className="grid grid-cols-1 lg:grid-cols-12 gap-6 items-start">
        <div className="lg:col-span-7 rounded-2xl border border-slate-800 bg-slate-950/70 overflow-hidden shadow-xl">
          <div className="max-h-[680px] overflow-y-auto overflow-x-auto">
            <table className="w-full text-left text-xs">
              <thead className="sticky top-0 bg-slate-900 text-slate-400 uppercase tracking-wider text-[10px] border-b border-slate-800 z-10">
                <tr>
                  <th className="py-2.5 px-3">Gene</th>
                  <th className="py-2.5 px-2 text-right">log₁₀ BF</th>
                  <th className="py-2.5 px-2">Polarity</th>
                  <th className="py-2.5 px-2">Primary Driver</th>
                  <th className="py-2.5 px-2 text-right">Kosmicki GENE_P</th>
                  <th className="py-2.5 px-3">Status vs. Kosmicki</th>
                </tr>
              </thead>
              <tbody className="divide-y divide-slate-800/60">
                {filtered.map((d) => {
                  const isSel = activeItem?.gene === d.gene;
                  const isTall = d.direction.startsWith('Tall');
                  return (
                    <tr
                      key={d.gene_id}
                      onClick={() => setSelectedGene(d.gene)}
                      className={`cursor-pointer transition ${
                        isSel ? 'bg-sky-500/15' : 'hover:bg-slate-900/70'
                      }`}
                    >
                      <td className="py-2.5 px-3 whitespace-nowrap">
                        <div className="font-mono font-bold text-white flex items-center gap-1.5">
                          {d.gene}
                          <span className="text-[10px] font-normal text-slate-500">{d.chr}</span>
                        </div>
                      </td>
                      <td className="py-2.5 px-2 text-right font-mono font-bold text-sky-300 whitespace-nowrap">
                        +{d.bf_joint.toFixed(2)}
                      </td>
                      <td className="py-2.5 px-2 whitespace-nowrap">
                        <span
                          className={`inline-flex items-center gap-0.5 px-2 py-0.5 rounded-full text-[10px] font-bold ${
                            isTall
                              ? 'bg-emerald-500/15 text-emerald-300 border border-emerald-500/30'
                              : 'bg-rose-500/15 text-rose-300 border border-rose-500/30'
                          }`}
                        >
                          {isTall ? <ArrowUpRight className="w-3 h-3" /> : <ArrowDownRight className="w-3 h-3" />}
                          {d.direction}
                        </span>
                      </td>
                      <td className="py-2.5 px-2 text-[11px] text-slate-300 whitespace-nowrap">
                        {d.primary_driver.replace('Slope of ', '')}
                      </td>
                      <td className="py-2.5 px-2 text-right font-mono text-[11px] whitespace-nowrap">
                        <span className={d.is_new_beyond_genep ? 'text-amber-300 font-semibold' : 'text-slate-400'}>
                          {d.kosmicki_gene_p}
                        </span>
                      </td>
                      <td className="py-2.5 px-3 whitespace-nowrap">
                        <span
                          className={`inline-block px-2 py-0.5 rounded text-[10px] font-semibold border ${
                            d.is_new_beyond_all_masks
                              ? 'bg-rose-500/15 text-rose-200 border-rose-500/40'
                              : d.is_new_beyond_genep
                              ? 'bg-sky-500/15 text-sky-200 border-sky-500/40'
                              : d.is_beyond_top207
                              ? 'bg-amber-500/15 text-amber-200 border-amber-500/40'
                              : 'bg-slate-800/80 text-slate-400 border-slate-700'
                          }`}
                        >
                          {d.novelty_tier}
                        </span>
                      </td>
                    </tr>
                  );
                })}
                {filtered.length === 0 && (
                  <tr>
                    <td colSpan={6} className="py-10 text-center text-slate-500">
                      No genes match the current filters. Try lowering the log₁₀ BF cutoff or clearing the search box.
                    </td>
                  </tr>
                )}
              </tbody>
            </table>
          </div>
        </div>

        {/* Sticky Live Gene Inspector Panel */}
        {activeItem && (
          <div className="lg:col-span-5 rounded-2xl border border-sky-500/30 bg-[#0b1222] p-5 space-y-4 shadow-2xl lg:sticky lg:top-20">
            <div className="flex items-start justify-between gap-3 border-b border-slate-800 pb-3.5">
              <div>
                <div className="flex items-center gap-2">
                  <h3 className="text-2xl font-extrabold font-mono text-white">{activeItem.gene}</h3>
                  <span className="text-xs font-mono text-slate-400">{activeItem.chr}</span>
                  <span
                    className={`px-2 py-0.5 rounded-full text-[11px] font-bold ${
                      activeItem.direction.startsWith('Tall')
                        ? 'bg-emerald-500/20 text-emerald-300 border border-emerald-500/40'
                        : 'bg-rose-500/20 text-rose-300 border border-rose-500/40'
                    }`}
                  >
                    {activeItem.direction}
                  </span>
                </div>
                <div className="text-[11px] text-sky-300 font-semibold mt-1">{activeItem.novelty_tier}</div>
              </div>
              <div className="text-right">
                <div className="text-[10px] uppercase tracking-wider text-slate-400">Omnibus log₁₀ BF</div>
                <div className="text-2xl font-extrabold font-mono text-sky-400">+{activeItem.bf_joint.toFixed(2)}</div>
              </div>
            </div>

            {/* Biological Annotation Note */}
            {activeItem.bio_note && (
              <div className="rounded-xl bg-sky-950/30 border border-sky-500/25 p-3.5 text-xs text-slate-200 leading-relaxed">
                <div className="text-[10px] font-bold uppercase tracking-wider text-sky-400 mb-1 flex items-center gap-1">
                  <Sparkles className="w-3 h-3" /> Biological &amp; Clinical Relevance
                </div>
                {activeItem.bio_note}
              </div>
            )}

            {/* 4-Axis Atomic log10 BF Meters */}
            <div className="space-y-2">
              <div className="text-[11px] font-bold uppercase tracking-wider text-slate-400">
                4-Axis Atomic log₁₀ BF Decomposition
              </div>
              {[
                { lbl: 'Baseline Intercept (α)', val: activeItem.bf_intercept, col: 'bg-sky-400', est: `α̂ = ${activeItem.alpha_map >= 0 ? '+' : ''}${activeItem.alpha_map.toFixed(3)} SD` },
                { lbl: 'Slope of pLoF (M1)', val: activeItem.bf_lof, col: 'bg-rose-400', est: `β̂_LoF = ${activeItem.beta_lof_map >= 0 ? '+' : ''}${activeItem.beta_lof_map.toFixed(2)} SD` },
                { lbl: 'Slope of AlphaMissense (M2)', val: activeItem.bf_am, col: 'bg-amber-400', est: `β̂_AM = ${activeItem.beta_am_map >= 0 ? '+' : ''}${activeItem.beta_am_map.toFixed(3)} SD` },
                { lbl: 'Slope of HMM Constraint (M3)', val: activeItem.bf_con, col: 'bg-purple-400', est: `β̂_con = ${activeItem.beta_con_map >= 0 ? '+' : ''}${activeItem.beta_con_map.toFixed(3)} SD` },
              ].map((ax) => (
                <div key={ax.lbl} className="space-y-1">
                  <div className="flex items-center justify-between text-[11px]">
                    <span className="text-slate-300 font-medium">{ax.lbl}</span>
                    <span className="font-mono text-slate-200">
                      <span className="text-slate-400 mr-2">{ax.est}</span>
                      <strong className={ax.val >= 2 ? 'text-white' : 'text-slate-400'}>
                        {ax.val >= 0 ? `+${ax.val.toFixed(2)}` : ax.val.toFixed(2)}
                      </strong>
                    </span>
                  </div>
                  <div className="h-1.5 rounded-full bg-slate-900 overflow-hidden">
                    <div
                      className={`h-full ${ax.col}`}
                      style={{ width: `${Math.max(2, Math.min(100, ((ax.val + 2) / Math.max(8, activeItem.bf_joint + 2)) * 100))}%` }}
                    />
                  </div>
                </div>
              ))}
            </div>

            {/* Kosmicki Comparison & Sensitivity Chips */}
            <div className="grid grid-cols-2 gap-2.5 text-[11px]">
              <div className="rounded-xl bg-slate-900/80 border border-slate-800 p-2.5">
                <div className="text-slate-400">Kosmicki GENE_P_NonSyn</div>
                <div className="font-mono font-bold text-amber-300 mt-0.5">
                  {activeItem.kosmicki_gene_p}{' '}
                  {activeItem.kosmicki_gene_p_rank && <span className="text-slate-500 font-normal">(#{activeItem.kosmicki_gene_p_rank})</span>}
                </div>
              </div>
              <div className="rounded-xl bg-slate-900/80 border border-slate-800 p-2.5">
                <div className="text-slate-400">Kosmicki Min P (All 70+ Masks)</div>
                <div className="font-mono font-bold text-slate-200 mt-0.5">
                  {activeItem.kosmicki_min_all_p}
                </div>
              </div>
              <div className="rounded-xl bg-slate-900/80 border border-slate-800 p-2.5">
                <div className="text-slate-400">Ultra-Rare (AAF ≤ 10⁻⁴)</div>
                <div className="font-mono font-bold text-sky-300 mt-0.5">
                  {activeItem.bf_joint_af0001 !== null ? `+${activeItem.bf_joint_af0001.toFixed(2)}` : 'NA'}
                </div>
              </div>
              <div className="rounded-xl bg-slate-900/80 border border-slate-800 p-2.5">
                <div className="text-slate-400">Leave-One-Out (LOO-1)</div>
                <div className="font-mono font-bold text-emerald-300 mt-0.5 flex items-center gap-1">
                  <ShieldCheck className="w-3.5 h-3.5" />
                  {activeItem.bf_loo1 !== null ? `${activeItem.bf_loo1 >= 0 ? '+' : ''}${activeItem.bf_loo1.toFixed(2)}` : `${activeItem.n_variants} vars`}
                </div>
              </div>
            </div>

            {/* Embedded Compact Variant Dose-Response Chart if audited */}
            {activeGrad && (
              <div className="rounded-xl border border-slate-800 bg-slate-950/90 p-3">
                <div className="text-[10px] font-bold uppercase tracking-wider text-slate-400 mb-2">
                  Real Variant-Level Height Shift Across AlphaMissense Strata &amp; pLoF (SD; 1 SD ≈ 8 cm)
                </div>
                {(() => {
                  const vals = activeGrad.bins.map((b) => b.mean_sd ?? 0);
                  const errs = activeGrad.bins.map((b) => (b.se_sd ? 1.96 * b.se_sd : 0));
                  const maxA = Math.max(0.25, ...vals.map((v, i) => Math.abs(v) + errs[i])) * 1.15;
                  const yM = (v: number) => 78 - (v / maxA) * 58;
                  const y0 = yM(0);
                  const cols = ['#64748b', '#94a3b8', '#38bdf8', '#f59e0b', '#f43f5e'];
                  return (
                    <svg viewBox="0 0 400 165" className="w-full h-auto">
                      <line x1={32} x2={388} y1={y0} y2={y0} stroke="#64748b" strokeWidth={1.1} />
                      {activeGrad.bins.map((b, i) => {
                        const cx = 64 + i * 72;
                        const v = b.mean_sd ?? 0;
                        const e = b.se_sd ? 1.96 * b.se_sd : 0;
                        const py = yM(v);
                        return (
                          <g key={b.label}>
                            <rect x={cx - 20} y={Math.min(py, y0)} width={40} height={Math.max(2, Math.abs(py - y0))} rx={3} fill={cols[i]} fillOpacity={0.88} />
                            {b.se_sd && <line x1={cx} x2={cx} y1={yM(v + e)} y2={yM(v - e)} stroke="#e2e8f0" strokeWidth={1.3} />}
                            <text x={cx} y={v >= 0 ? Math.max(11, yM(v + e) - 4) : Math.min(148, yM(v - e) + 10)} textAnchor="middle" fill="#e2e8f0" fontSize="8.5" fontFamily="JetBrains Mono">
                              {b.mean_sd !== null ? `${v >= 0 ? '+' : ''}${v.toFixed(2)}` : '—'}
                            </text>
                            <text x={cx} y={160} textAnchor="middle" fill="#94a3b8" fontSize="8.5" fontWeight="bold">
                              {['<0.34', '.34-.56', '.56-.85', '≥0.85', 'pLoF'][i]}
                            </text>
                          </g>
                        );
                      })}
                    </svg>
                  );
                })()}
              </div>
            )}
          </div>
        )}
      </div>
    </section>
  );
};
