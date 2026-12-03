import React, { useState } from 'react';
import { Dna, Sparkles, Filter } from 'lucide-react';
import type { PathwayBucket } from '../types';

interface Props {
  pathways: Record<string, PathwayBucket>;
  onSelectGene?: (gene: string) => void;
}

const BUCKET_OPTIONS: { key: string; label: string; desc: string }[] = [
  { key: 'bf_ge_2', label: 'All 228 Genes (≥2.0)', desc: 'Complete exome-wide standing height discovery set' },
  { key: 'bf_ge_3', label: 'Strong 171 (≥3.0)', desc: 'High-confidence standing height genes' },
  { key: 'bf_ge_4', label: 'Decisive 134 (≥4.0)', desc: 'Ultra-stringent standing height genes' },
  { key: 'short_ge_2', label: 'Short (−) [166]', desc: 'Height-decreasing / growth-restriction genes' },
  { key: 'tall_ge_2', label: 'Tall (+) [62]', desc: 'Height-increasing / overgrowth brake genes' },
  { key: 'new_beyond_genep_ge_2', label: '★ 43 New Beyond GENE_P', desc: 'Strictly restricted to 43 new genes missed by Kosmicki GENE_P' },
  { key: 'new_beyond_top207_ge_2', label: '98 Beyond Top-207', desc: 'All genes elevated beyond Kosmicki’s 207 published hits' },
];

const DB_BADGE: Record<string, string> = {
  'GO BP': 'bg-sky-500/15 text-sky-300 border-sky-500/30',
  'GO CC': 'bg-indigo-500/15 text-indigo-300 border-indigo-500/30',
  'GO MF': 'bg-cyan-500/15 text-cyan-300 border-cyan-500/30',
  Reactome: 'bg-purple-500/15 text-purple-300 border-purple-500/30',
  KEGG: 'bg-emerald-500/15 text-emerald-300 border-emerald-500/30',
  WikiPathways: 'bg-rose-500/15 text-rose-300 border-rose-500/30',
  HPO: 'bg-amber-500/15 text-amber-300 border-amber-500/30',
  DisGeNET: 'bg-red-500/15 text-red-300 border-red-500/30',
};

export const PathwayExplorer: React.FC<Props> = ({ pathways, onSelectGene }) => {
  const [bucketKey, setBucketKey] = useState<string>('bf_ge_2');
  const [category, setCategory] = useState<'mechanistic' | 'clinical'>('mechanistic');

  const active = pathways[bucketKey] || pathways['bf_ge_2'];
  const rows = active ? active[category] : [];

  return (
    <section id="pathways" className="scroll-mt-24 space-y-6">
      <div className="flex flex-col md:flex-row md:items-end justify-between gap-4">
        <div>
          <div className="inline-flex items-center gap-2 px-3 py-1 rounded-full bg-purple-500/10 border border-purple-500/30 text-purple-300 text-xs font-semibold mb-3">
            <Dna className="w-3.5 h-3.5" />
            EXACT-UNIVERSE & VARIANT-COUNT-MATCHED PATHWAY BIOLOGY (M = 19,009)
          </div>
          <h2 className="text-2xl md:text-3xl font-bold text-white tracking-tight">
            Growth-Plate, Endocrine & Clinical Skeletal Enrichment
          </h2>
          <p className="text-slate-400 text-sm mt-1 max-w-3xl">
            Hypergeometric tests evaluated strictly over our tested 19,009-gene coding universe alongside 10-decile variant-count-matched fold enrichment (<code className="text-sky-300">FE_vc</code>) to rule out gene-length bias.
          </p>
        </div>

        <div className="flex items-center gap-2 bg-slate-900/90 p-1 rounded-xl border border-slate-800 self-start">
          <button
            onClick={() => setCategory('mechanistic')}
            className={`px-3.5 py-1.5 rounded-lg text-xs font-semibold transition ${
              category === 'mechanistic'
                ? 'bg-sky-500 text-slate-950 shadow'
                : 'text-slate-400 hover:text-white'
            }`}
          >
            Mechanistic (GO / Reactome / KEGG / WP)
          </button>
          <button
            onClick={() => setCategory('clinical')}
            className={`px-3.5 py-1.5 rounded-lg text-xs font-semibold transition ${
              category === 'clinical'
                ? 'bg-amber-500 text-slate-950 shadow'
                : 'text-slate-400 hover:text-white'
            }`}
          >
            Clinical Phenotypes (HPO / DisGeNET)
          </button>
        </div>
      </div>

      {/* Gene-set tier buttons */}
      <div className="flex flex-wrap items-center gap-2">
        <span className="text-xs text-slate-400 inline-flex items-center gap-1 mr-1">
          <Filter className="w-3.5 h-3.5" /> Gene Set:
        </span>
        {BUCKET_OPTIONS.map((opt) => {
          const b = pathways[opt.key];
          const isAct = bucketKey === opt.key;
          return (
            <button
              key={opt.key}
              onClick={() => setBucketKey(opt.key)}
              title={opt.desc}
              className={`px-3 py-1.5 rounded-lg text-xs font-semibold border transition ${
                isAct
                  ? 'bg-sky-500/20 border-sky-400 text-sky-200 shadow-sm shadow-sky-500/20'
                  : 'bg-slate-900/70 border-slate-800 text-slate-400 hover:border-slate-700 hover:text-slate-200'
              }`}
            >
              {opt.label}
              {b && (
                <span className="ml-1.5 text-[10px] font-mono opacity-80">
                  ({b.n_terms_fdr05} FDR&lt;0.05)
                </span>
              )}
            </button>
          );
        })}
      </div>

      {/* Results table */}
      <div className="rounded-2xl border border-slate-800/90 bg-slate-950/70 overflow-hidden shadow-xl">
        <div className="px-4 py-3 bg-slate-900/70 border-b border-slate-800 flex flex-wrap items-center justify-between gap-2 text-xs">
          <div className="text-slate-300 font-medium">
            Showing top <span className="text-white font-semibold">{Math.min(rows.length, 20)}</span> {category} terms for{' '}
            <span className="text-sky-300 font-semibold">
              {BUCKET_OPTIONS.find((x) => x.key === bucketKey)?.label}
            </span>{' '}
            (n = {active?.n_genes ?? 0} genes; {active?.n_terms_fdr05 ?? 0} terms at BH FDR q &lt; 0.05)
          </div>
          <div className="text-slate-400 inline-flex items-center gap-1.5">
            <Sparkles className="w-3.5 h-3.5 text-amber-400" />
            Click any gene pill to inspect its 4-axis log₁₀ BF &amp; dose-response curve
          </div>
        </div>

        <div className="overflow-x-auto">
          <table className="w-full text-left text-xs">
            <thead className="bg-slate-900/50 text-slate-400 uppercase tracking-wider text-[10px] border-b border-slate-800">
              <tr>
                <th className="py-2.5 px-3">Library</th>
                <th className="py-2.5 px-3">Pathway / Clinical Term</th>
                <th className="py-2.5 px-3 text-right">Overlap</th>
                <th className="py-2.5 px-3 text-right">Raw FE</th>
                <th className="py-2.5 px-3 text-right">FE_vc</th>
                <th className="py-2.5 px-3 text-right">BH FDR q</th>
                <th className="py-2.5 px-3">Overlapping Genes (log₁₀ BF_joint)</th>
              </tr>
            </thead>
            <tbody className="divide-y divide-slate-800/70">
              {rows.slice(0, 20).map((r, idx) => (
                <tr key={`${r.db}-${r.term}-${idx}`} className="hover:bg-slate-900/60 transition">
                  <td className="py-2.5 px-3 whitespace-nowrap">
                    <span
                      className={`inline-block px-2 py-0.5 rounded border text-[10px] font-semibold ${
                        DB_BADGE[r.db] || 'bg-slate-800 text-slate-300 border-slate-700'
                      }`}
                    >
                      {r.db}
                    </span>
                  </td>
                  <td className="py-2.5 px-3 text-slate-100 font-medium max-w-xs">{r.term}</td>
                  <td className="py-2.5 px-3 text-right font-mono text-slate-300 whitespace-nowrap">
                    {r.k}/{r.K}
                  </td>
                  <td className="py-2.5 px-3 text-right font-mono font-semibold text-sky-300 whitespace-nowrap">
                    {r.fe.toFixed(1)}×
                  </td>
                  <td className="py-2.5 px-3 text-right font-mono font-semibold text-emerald-300 whitespace-nowrap">
                    {r.fe_vc.toFixed(1)}×
                  </td>
                  <td className="py-2.5 px-3 text-right font-mono whitespace-nowrap">
                    <span className={r.q < 0.05 ? 'text-amber-300 font-bold' : 'text-slate-400'}>
                      {r.q < 1e-3 ? r.q.toExponential(2) : r.q.toFixed(4)}
                    </span>
                  </td>
                  <td className="py-2.5 px-3">
                    <div className="flex flex-wrap gap-1">
                      {r.genes.slice(0, 8).map((gStr) => {
                        const gName = gStr.split('(')[0];
                        return (
                          <button
                            key={gStr}
                            onClick={() => onSelectGene?.(gName)}
                            className="px-1.5 py-0.5 rounded bg-slate-800/90 hover:bg-sky-500/25 border border-slate-700/80 hover:border-sky-400/60 text-[10px] font-mono text-slate-200 hover:text-sky-200 transition"
                          >
                            {gStr}
                          </button>
                        );
                      })}
                    </div>
                  </td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
      </div>
    </section>
  );
};
