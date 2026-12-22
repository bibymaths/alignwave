// Downloads and the page's own HTML, for exports. Downloads are blob URLs
// handed to an <a download>: nothing leaves the machine.

/** The page as it was served, captured at startup before the app mounts,
 * so an exported bundle's viewer.html is this app. */
let snapshot: Uint8Array | null = null;

export function captureViewer() {
  const html = '<!DOCTYPE html>\n' + document.documentElement.outerHTML;
  snapshot = new TextEncoder().encode(html);
}

export function viewerBytes(): Uint8Array {
  return snapshot ?? new TextEncoder().encode('<!DOCTYPE html>\n' + document.documentElement.outerHTML);
}

const MIME: Record<string, string> = {
  awb: 'application/zip',
  svg: 'image/svg+xml',
  pdf: 'application/pdf',
  png: 'image/png',
  fasta: 'text/plain',
  aln: 'text/plain',
  sto: 'text/plain',
  nwk: 'text/plain',
  tsv: 'text/tab-separated-values',
  json: 'application/json',
};

/** Tile bytes up to which the bundle is built automatically after a run;
 * above it the export bar offers "Build bundle" (building copies every tile
 * into the module and keeps the zip until download; see prepareBundle in
 * the orchestrator). */
export const AUTO_BUNDLE_MAX_BYTES = 64 * 1024 * 1024;

/** The automatic-bundle limit: AUTO_BUNDLE_MAX_BYTES, or the page's
 * `?auto-bundle-max=<bytes>` (tests). */
export function autoBundleMax(): number {
  const v = new URLSearchParams(location.search).get('auto-bundle-max');
  const n = v === null ? NaN : Number(v);
  return Number.isFinite(n) && n >= 0 ? n : AUTO_BUNDLE_MAX_BYTES;
}

export function download(name: string, data: Uint8Array | string | Blob) {
  const ext = name.split('.').pop() ?? '';
  const blob = data instanceof Blob ? data : new Blob([data as BlobPart], { type: MIME[ext] ?? 'application/octet-stream' });
  const url = URL.createObjectURL(blob);
  const a = document.createElement('a');
  a.href = url;
  a.download = name;
  a.style.display = 'none';
  document.body.appendChild(a);
  a.click();
  a.remove();
  setTimeout(() => URL.revokeObjectURL(url), 10_000);
}

export function svgUrl(bytes: Uint8Array): string {
  return URL.createObjectURL(new Blob([bytes as BlobPart], { type: 'image/svg+xml' }));
}

/** Shell-quotes an argument for the CLI-equivalent command line. */
export function shq(s: string): string {
  return /^[A-Za-z0-9_./=,:+-]+$/.test(s) ? s : `'${s.replace(/'/g, `'\\''`)}'`;
}
