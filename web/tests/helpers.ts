// Node-side helpers of the e2e tests: the CLI, the native reference, zips
// and deterministic test sequences.
import { execFileSync, spawn } from 'node:child_process';
import { mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { inflateRawSync } from 'node:zlib';
import { expect, type Page } from '@playwright/test';

export const ROOT = fileURLToPath(new URL('../..', import.meta.url));
export const DATA = join(ROOT, 'tests/data');
export const DIST = join(ROOT, 'web/dist/index.html');
export const BIN = process.env.ALIGNWAVE_BIN ?? join(ROOT, 'target/release/alignwave');

export function tmp(name: string): string {
  const d = join(tmpdir(), `alignwave-e2e-${process.pid}`, name);
  mkdirSync(d, { recursive: true });
  return d;
}

export function cli(args: string[], cwd?: string): string {
  return execFileSync(BIN, args, { cwd, encoding: 'utf8', stdio: ['ignore', 'pipe', 'pipe'] });
}

/** The score `alignwave align` prints in its summary line. */
export function cliScore(out: string): number {
  const m = /\bscore (-?[\d.]+)/.exec(out);
  if (!m) throw new Error(`no score in CLI output: ${out}`);
  return Number(m[1]);
}

/** `alignwave view BUNDLE` opens the bundle with core's `Bundle::open`
 * before it listens; resolves once it says so (and stops it). */
export function cliOpensBundle(path: string): Promise<string> {
  return new Promise((resolve, reject) => {
    const p = spawn(BIN, ['view', path, '--no-open', '--port', '0'], { stdio: ['ignore', 'ignore', 'pipe'] });
    let err = '';
    const t = setTimeout(() => {
      p.kill();
      reject(new Error(`alignwave view did not start: ${err}`));
    }, 15_000);
    p.stderr.on('data', (d) => {
      err += d;
      if (err.includes('listening on')) {
        clearTimeout(t);
        p.kill();
        resolve(err);
      }
    });
    p.on('exit', (code) => {
      clearTimeout(t);
      if (!err.includes('listening on')) reject(new Error(`alignwave view exited ${code}: ${err}`));
    });
  });
}

/** Entries of a zip (stored or deflated), by name. */
export function unzip(bytes: Buffer): Map<string, Buffer> {
  const out = new Map<string, Buffer>();
  let eocd = bytes.length - 22;
  while (eocd >= 0 && bytes.readUInt32LE(eocd) !== 0x06054b50) eocd--;
  if (eocd < 0) throw new Error('not a zip');
  const n = bytes.readUInt16LE(eocd + 10);
  let p = bytes.readUInt32LE(eocd + 16);
  for (let k = 0; k < n; k++) {
    const method = bytes.readUInt16LE(p + 10);
    const csize = bytes.readUInt32LE(p + 20);
    const nlen = bytes.readUInt16LE(p + 28);
    const xlen = bytes.readUInt16LE(p + 30);
    const clen = bytes.readUInt16LE(p + 32);
    const local = bytes.readUInt32LE(p + 42);
    const name = bytes.toString('utf8', p + 46, p + 46 + nlen);
    const lnlen = bytes.readUInt16LE(local + 26);
    const lxlen = bytes.readUInt16LE(local + 28);
    const start = local + 30 + lnlen + lxlen;
    const data = bytes.subarray(start, start + csize);
    out.set(name, method === 0 ? Buffer.from(data) : inflateRawSync(data));
    p += 46 + nlen + xlen + clen;
  }
  return out;
}

/** Deterministic pseudo-random DNA (an LCG), and a mutated copy of it. */
export function synthDna(len: number, seed: number): string {
  let s = BigInt(seed);
  const next = () => {
    s = (s * 6364136223846793005n + 1442695040888963407n) & 0xffffffffffffffffn;
    return Number(s >> 33n);
  };
  let out = '';
  for (let k = 0; k < len; k++) out += 'ACGT'[next() % 4];
  return out;
}

export function mutate(seq: string, seed: number, rate = 0.08): string {
  let s = BigInt(seed);
  const next = () => {
    s = (s * 6364136223846793005n + 1442695040888963407n) & 0xffffffffffffffffn;
    return Number(s >> 33n);
  };
  let out = '';
  for (const c of seq) {
    const r = next() % 1000;
    if (r < rate * 400) continue; // deletion
    if (r < rate * 800) out += 'ACGT'[next() % 4]; // substitution
    else out += c;
    if (r >= 990) out += 'ACGT'[next() % 4]; // insertion
  }
  return out.slice(0, seq.length);
}

export function writeFasta(dir: string, name: string, id: string, seq: string): string {
  const p = join(dir, name);
  writeFileSync(p, `>${id}\n${seq.replace(/(.{60})/g, '$1\n').replace(/\n$/, '')}\n`);
  return p;
}

/** First `n` residues of each of tests/data/dna1-4.fasta, same file names. */
export function dnaPrefixes(n: number): string[] {
  const d = tmp(`dna-${n}`);
  return [1, 2, 3, 4].map((k) => {
    const text = readFileSync(join(DATA, `dna${k}.fasta`), 'utf8').split('\n');
    const seq = text.slice(1).join('').replace(/\s/g, '').slice(0, n);
    const p = join(d, `dna${k}.fasta`);
    writeFileSync(p, `${text[0]}\n${seq.replace(/(.{60})/g, '$1\n').replace(/\n$/, '')}\n`);
    return p;
  });
}

export async function ready(page: Page) {
  await expect(page.getByTestId('status-workers')).toContainText('Kernel', { timeout: 60_000 });
}

export async function runAndWait(page: Page, timeout = 120_000) {
  await page.getByTestId('run-button').click();
  await expect(page.getByTestId('run-status')).toHaveAttribute('data-state', /done|error/, { timeout });
  const st = await page.getByTestId('run-status').getAttribute('data-state');
  if (st === 'error') throw new Error(`run failed: ${await page.getByTestId('run-error').textContent()}`);
}

export async function scalarKernel(page: Page) {
  await page.getByTestId('advanced').locator('summary').click();
  await page.getByTestId('opt-kernel').selectOption('scalar');
}

/** Clicks "Download bundle" and saves the file to `path`. */
export async function saveBundle(page: Page, path: string): Promise<Map<string, Buffer>> {
  await expect(page.getByTestId('download-bundle')).toBeEnabled({ timeout: 60_000 });
  const dl = page.waitForEvent('download');
  await page.getByTestId('download-bundle').click();
  await (await dl).saveAs(path);
  return unzip(readFileSync(path));
}

/** The `alignment/` entries of a bundle, names sorted. */
export function alignmentEntries(m: Map<string, Buffer>): string[] {
  return [...m.keys()].filter((k) => k.startsWith('alignment/')).sort();
}

/** A bundle file with the recorded kernel masked (`"kernel": "..."`). */
export function maskKernel(b: Buffer): string {
  return b.toString('utf8').replace(/"kernel": "[^"]*"/g, '"kernel": "*"');
}
