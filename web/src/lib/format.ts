const U64_MAX = (1n << 64n) - 1n;

/** A seed field's value as a u64, or null if it is not one. */
export function parseSeed(s: string): bigint | null {
  const t = s.trim();
  if (!/^\d+$/.test(t)) return null;
  const v = BigInt(t);
  return v <= U64_MAX ? v : null;
}

export function formatBytes(n: number): string {
  if (!Number.isFinite(n)) return '–';
  const units = ['B', 'KB', 'MB', 'GB', 'TB'];
  let k = 0;
  let x = n;
  while (x >= 1000 && k < units.length - 1) {
    x /= 1000;
    k++;
  }
  return `${x >= 100 || k === 0 ? x.toFixed(0) : x.toFixed(1)} ${units[k]}`;
}

export function formatScore(x: number): string {
  return Number.isInteger(x) ? String(x) : x.toFixed(2).replace(/0$/, '');
}

export function formatCount(n: number): string {
  return n.toLocaleString('en-US');
}

export function formatMs(ms: number): string {
  if (ms < 1000) return `${Math.round(ms)} ms`;
  if (ms < 60_000) return `${(ms / 1000).toFixed(1)} s`;
  return `${Math.floor(ms / 60_000)} min ${Math.round((ms % 60_000) / 1000)} s`;
}

/** `YYYY-MM-DDTHH:MM:SSZ`, as the CLI writes `created_utc`. */
export function utcStamp(d = new Date()): string {
  return d.toISOString().replace(/\.\d{3}Z$/, 'Z');
}

/** `YYYYMMDDTHHMMSSZ`, as the CLI's default bundle name. */
export function compactStamp(d = new Date()): string {
  return utcStamp(d).replace(/[-:]/g, '');
}
