// The browser app end to end, served by `alignwave serve --no-open`
// (playwright.config.ts) or opened from file://.
import { execFileSync } from 'node:child_process';
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { pathToFileURL } from 'node:url';
import { expect, test } from '@playwright/test';
import {
  DATA,
  DIST,
  ROOT,
  cli,
  cliOpensBundle,
  cliScore,
  dnaPrefixes,
  mutate,
  ready,
  runAndWait,
  scalarKernel,
  synthDna,
  tmp,
  unzip,
  writeFasta,
} from './helpers';

const prot1 = join(DATA, 'prot1.fasta');
const prot2 = join(DATA, 'prot2.fasta');

test('pairwise prot1 × prot2: CLI score, playback steps, bundle equal to the CLI', async ({ page }, info) => {
  const dir = tmp(`pair-${info.project.name}`);
  await page.goto('/');
  await ready(page);
  await page.getByTestId('file-input').setInputFiles([prot1, prot2]);
  await expect(page.getByTestId('sequence-list')).toContainText('INS_HUMAN');
  await expect(page.getByTestId('task-pairwise')).toHaveAttribute('aria-checked', 'true');
  await expect(page.getByTestId('opt-mode')).toHaveValue('global');
  await scalarKernel(page);
  await runAndWait(page);

  const cliOut = cli(['align', 'global', prot1, prot2, '--kernel', 'scalar', '-q', '--bundle', join(dir, 'cli.awb')]);
  const shown = Number(await page.getByTestId('stat-score').textContent());
  expect(shown).toBe(cliScore(cliOut));
  await expect(page.getByTestId('alignment-view')).toBeVisible();

  // Playback: one step forward moves the highlighted cell.
  await page.getByTestId('tab-playback').click();
  await page.getByTestId('playback-first').click();
  const readout = page.getByTestId('playback-readout');
  const before = await readout.getAttribute('data-cell');
  const stepBefore = Number(await readout.getAttribute('data-step'));
  await page.getByTestId('playback-next').click();
  await expect(readout).toHaveAttribute('data-step', String(stepBefore + 1));
  await page.getByTestId('playback-next').click();
  const after = await readout.getAttribute('data-cell');
  expect(after).not.toBe(before);
  // Traceback phase: the cell follows the path back from the end.
  await page.getByTestId('playback-scrub').press('End');
  await expect(readout).toHaveAttribute('data-phase', 'traceback');
  const end = await readout.getAttribute('data-cell');
  await page.getByTestId('playback-prev').click();
  await expect(readout).not.toHaveAttribute('data-cell', end!);

  // Export: opens with the CLI, alignment/ byte-identical to the CLI's.
  await expect(page.getByTestId('download-bundle')).toBeEnabled({ timeout: 60_000 });
  const dl = page.waitForEvent('download');
  await page.getByTestId('download-bundle').click();
  const web = join(dir, 'web.awb');
  await (await dl).saveAs(web);
  expect(await cliOpensBundle(web)).toContain('listening on');
  const a = unzip(readFileSync(web));
  const b = unzip(readFileSync(join(dir, 'cli.awb')));
  const names = (m: Map<string, Buffer>) => [...m.keys()].filter((k) => k.startsWith('alignment/')).sort();
  expect(names(a)).toEqual(names(b));
  expect(names(a).length).toBeGreaterThan(0);
  for (const k of names(a)) expect(a.get(k)!.equals(b.get(k)!), k).toBe(true);
  expect(a.get('viewer.html')!.toString('utf8')).toContain('alignwave');
});

test('MSA of 4 DNA files: tree view and CLUSTAL', async ({ page }) => {
  const files = dnaPrefixes(300);
  await page.goto('/');
  await ready(page);
  await page.getByTestId('file-input').setInputFiles(files);
  await expect(page.getByTestId('task-msa')).toHaveAttribute('aria-checked', 'true');
  await runAndWait(page, 170_000);
  await expect(page.getByTestId('stat-nseq')).toHaveText('4');
  await page.getByTestId('tab-tree').click();
  const tree = page.getByTestId('tree-view');
  await expect(tree).toBeVisible();
  await expect(tree.locator('svg text').filter({ hasText: 'NG_007114.1' })).toHaveCount(1);
  // identity in percent: the diagonal reads 100
  await page.getByTestId('tab-identity').click();
  await expect(page.getByTestId('identity-heatmap').locator('text.val').first()).toHaveText(/^100(\.0)?$/);
  await page.getByTestId('tab-text').click();
  const text = page.getByTestId('text-content');
  await expect(text).toHaveAttribute('data-file', 'alignment/msa.aln');
  await expect(text).toContainText(/^CLUSTAL/);
  await page.getByTestId('tab-playback').click();
  await expect(page.getByTestId('playback-step-select').locator('option')).toHaveCount(3);
});

test('file:// shows the limited-mode banner and still aligns prot1/prot2', async ({ page }) => {
  await page.goto(pathToFileURL(DIST).href);
  await expect(page.getByTestId('limited-banner')).toContainText('Limited mode: open with alignwave serve for large runs.');
  await ready(page);
  await expect(page.getByTestId('status-workers')).toContainText('1 worker');
  await page.getByTestId('file-input').setInputFiles([prot1, prot2]);
  await runAndWait(page);
  const out = cli(['align', 'global', prot1, prot2, '-q', '--no-playback']);
  expect(Number(await page.getByTestId('stat-score').textContent())).toBe(cliScore(out));
});

test('20 kb × 20 kb: an interior tile at cell level equals native recompute', async ({ page, browserName }, info) => {
  test.skip(browserName !== 'chromium', 'the large run is checked on Chromium only');
  test.setTimeout(420_000);
  const dir = tmp(`big-${info.project.name}`);
  const a = synthDna(20_000, 7);
  const b = mutate(a, 11);
  const fa = writeFasta(dir, 'big_a.fasta', 'big_a', a);
  const fb = writeFasta(dir, 'big_b.fasta', 'big_b', b);
  const [ti, tj] = [40, 41];
  const native = JSON.parse(
    execFileSync(
      'cargo',
      ['run', '--quiet', '--release', '-p', 'alignwave-core', '--example', 'tile_cells', '--', fa, fb, 'global', '256', String(ti), String(tj)],
      { cwd: ROOT, encoding: 'utf8', maxBuffer: 1 << 28, stdio: ['ignore', 'pipe', 'inherit'] },
    ),
  ) as { score: number; r0: number; c0: number; r1: number; c1: number; h: number[] };

  await page.goto('/');
  await ready(page);
  await expect(page.getByTestId('limited-banner')).toHaveCount(0);
  await page.getByTestId('file-input').setInputFiles([fa, fb]);
  await runAndWait(page, 360_000);
  expect(Number(await page.getByTestId('stat-score').textContent())).toBe(native.score);

  await page.getByTestId('tab-playback').click();
  await page.getByTestId('playback-goto').fill(`tile ${ti}, ${tj}`);
  await page.getByTestId('playback-goto').press('Enter');
  const canvas = page.getByTestId('playback-canvas');
  await expect(canvas).toHaveAttribute('data-loaded-tiles', new RegExp(`\\b${ti}_${tj}\\b`), { timeout: 60_000 });
  const got = await page.evaluate(([x, y]) => (window as any).__awPlayback.tile(x, y), [ti, tj]);
  expect([got.r0, got.r1, got.c0, got.c1]).toEqual([native.r0, native.r1, native.c0, native.c1]);
  expect(got.h.length).toBe(native.h.length);
  expect(got.h).toEqual(native.h);

  // The value shown for a cell under the pointer is native's.
  await page.getByTestId('playback-goto').fill(`${native.r0 + 5}, ${native.c0 + 7}`);
  await page.getByTestId('playback-goto').press('Enter');
  const box = (await canvas.boundingBox())!;
  const scale = Number(await canvas.getAttribute('data-scale'));
  // centerOn puts the cell's centre in the middle of the matrix area (34 px axes).
  await page.mouse.move(box.x + 34 + (box.width - 34) / 2, box.y + 34 + (box.height - 34) / 2);
  const w = native.c1 - native.c0;
  const v = native.h[5 * w + 7] / 4;
  await expect(page.getByTestId('playback-hover')).toContainText(`cell (${native.r0 + 5}, ${native.c0 + 7})`);
  await expect(page.getByTestId('playback-hover')).toContainText(`H = ${v}`);
  expect(scale).toBeGreaterThanOrEqual(30);
});

test('importing a CLI-written .awb shows its alignment', async ({ page }, info) => {
  const dir = tmp(`import-${info.project.name}`);
  const awb = join(dir, 'cli.awb');
  const out = cli(['align', 'global', prot1, prot2, '-q', '--bundle', awb]);
  await page.goto('/');
  await ready(page);
  await page.getByTestId('file-input').setInputFiles(awb);
  await expect(page.getByTestId('summary')).toContainText('imported');
  await expect(page.getByTestId('stat-score')).toHaveText(String(cliScore(out)));
  await expect(page.getByTestId('alignment-view')).toBeVisible();
  await page.getByTestId('tab-text').click();
  const fasta = unzip(readFileSync(awb));
  const name = [...fasta.keys()].find((k) => /^alignment\/.*\.fasta$/.test(k))!;
  await page.getByTestId('text-content').locator('xpath=..').locator('select').selectOption({ label: name });
  await expect(page.getByTestId('text-content')).toHaveText(fasta.get(name)!.toString('utf8').trimEnd());
  // Its stored tiles give playback too.
  await page.getByTestId('tab-playback').click();
  await expect(page.getByTestId('playback-readout')).toHaveAttribute('data-phase', 'traceback');
});

test('cancel mid-run returns to the idle state with no workers left', async ({ page }) => {
  const dir = tmp('cancel');
  const a = synthDna(9000, 3);
  const fa = writeFasta(dir, 'c_a.fasta', 'c_a', a);
  const fb = writeFasta(dir, 'c_b.fasta', 'c_b', mutate(a, 5));
  await page.goto('/');
  await ready(page);
  await page.getByTestId('file-input').setInputFiles([fa, fb]);
  await page.getByTestId('advanced').locator('summary').click();
  await page.getByTestId('opt-tile').fill('48');
  await page.getByTestId('run-button').click();
  await expect(page.getByTestId('run-status')).toHaveAttribute('data-state', 'running');
  await expect(page.getByTestId('progress')).toContainText(/\d+\/\d+/);
  await page.getByTestId('cancel-button').click();
  await expect(page.getByTestId('run-status')).toHaveAttribute('data-state', 'cancelled', { timeout: 20_000 });
  await expect(page.getByTestId('run-button')).toBeEnabled();
  await expect(page.getByTestId('status-workers')).toHaveAttribute('data-workers', '0');
  await expect(page.getByTestId('empty-state')).toContainText('cancelled');
  // The app is usable again.
  await page.getByTestId('file-input').setInputFiles([prot1, prot2]);
  await runAndWait(page);
  await expect(page.getByTestId('stat-score')).toBeVisible();
});

test('malformed FASTA shows the error and warnings from parse_inputs', async ({ page }) => {
  const dir = tmp('bad');
  const bad = join(dir, 'bad.fasta');
  const warn = join(dir, 'warn.fasta');
  execFileSync('sh', ['-c', `printf 'this is not fasta\\nACGT\\n' > "${bad}"; printf '>w1\\nacgtacgtac\\n>w1\\nACGTACGTAA\\n' > "${warn}"`]);
  await page.goto('/');
  await ready(page);
  await page.getByTestId('file-input').setInputFiles([bad]);
  await expect(page.getByTestId('parse-error')).toContainText("cannot read 'bad.fasta'");
  await expect(page.getByTestId('parse-error')).toContainText("sequence data before the first '>' header");
  await expect(page.getByTestId('run-button')).toBeDisabled();
  await page.getByTestId('file-input').setInputFiles([warn]);
  await expect(page.getByTestId('parse-error')).toHaveCount(0);
  const w = page.getByTestId('input-warnings');
  await expect(w).toContainText('lowercase residues converted to uppercase');
  await expect(w).toContainText("duplicate id 'w1'");
});
