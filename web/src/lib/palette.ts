// The plot palette, shared with core (crates/alignwave-core/src/plots/style.rs;
// tests/web_palette.rs keeps palette.json in sync), plus the residue colour
// schemes of the alignment view.
import palette from './palette.json';

export const OKABE_ITO: string[] = palette.categorical;
export const VIRIDIS: string[] = palette.sequential;
export const MISSING: string = palette.missing;
export const OVERLAY: string = palette.overlay;
export const INK: string = palette.ink;

function rgb(hex: string): [number, number, number] {
  return [1, 3, 5].map((k) => parseInt(hex.slice(k, k + 2), 16)) as [number, number, number];
}

const STOPS = VIRIDIS.map(rgb);

/** Viridis at `t` in [0, 1] (core's `viridis`: linear between the ten stops). */
export function viridis(t: number): [number, number, number] {
  if (Number.isNaN(t)) return rgb(MISSING);
  const x = Math.min(1, Math.max(0, t)) * (STOPS.length - 1);
  const k = Math.min(Math.floor(x), STOPS.length - 2);
  const f = x - k;
  const a = STOPS[k];
  const b = STOPS[k + 1];
  return [0, 1, 2].map((c) => Math.round(a[c] + (b[c] - a[c]) * f)) as [number, number, number];
}

export function css([r, g, b]: [number, number, number]): string {
  return `rgb(${r} ${g} ${b})`;
}

/** Residue scheme: CSS class suffix per residue. Colours live in theme.css
 * (light and dark variants). Nucleotides: A, C, G, T/U each their own
 * Okabe–Ito hue. Proteins: Clustal-like groups. */
const NUC: Record<string, string> = { A: 'a', C: 'c', G: 'g', T: 't', U: 't' };
const PROT: Record<string, string> = {};
for (const c of 'AILMFWV') PROT[c] = 'hyd';
for (const c of 'KR') PROT[c] = 'pos';
for (const c of 'DE') PROT[c] = 'neg';
for (const c of 'NQST') PROT[c] = 'pol';
PROT.C = 'cys';
PROT.G = 'gly';
PROT.P = 'pro';
for (const c of 'HY') PROT[c] = 'aro';

export type Scheme = 'nucleotide' | 'protein';

export function residueClass(c: string, scheme: Scheme): string {
  const u = c.toUpperCase();
  if (u === '-' || u === '.') return 'gap';
  const k = scheme === 'nucleotide' ? NUC[u] : PROT[u];
  return k ?? 'other';
}

export const LEGEND: Record<Scheme, [string, string][]> = {
  nucleotide: [
    ['a', 'A'],
    ['c', 'C'],
    ['g', 'G'],
    ['t', 'T / U'],
  ],
  protein: [
    ['hyd', 'hydrophobic AILMFWV'],
    ['pos', 'positive KR'],
    ['neg', 'negative DE'],
    ['pol', 'polar NQST'],
    ['aro', 'aromatic HY'],
    ['cys', 'C'],
    ['gly', 'G'],
    ['pro', 'P'],
  ],
};
