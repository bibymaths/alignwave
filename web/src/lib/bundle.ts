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

export function download(name: string, data: Uint8Array | string) {
  const ext = name.split('.').pop() ?? '';
  const blob = new Blob([data as BlobPart], { type: MIME[ext] ?? 'application/octet-stream' });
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
