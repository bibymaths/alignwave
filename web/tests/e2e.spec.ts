// The browser app end to end, served by `alignwave serve --no-open`
// (playwright.config.ts) or opened from file://.
import { execFileSync } from 'node:child_process';
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { pathToFileURL } from 'node:url';
import { expect, test } from './fixtures';
import {
  alignmentEntries,
  maskKernel,
  saveBundle,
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

  // Default kernels (the browser's simd128, the CLI's best): the same
  // alignment files but for the kernel each records.
  await runAndWait(page);
  cli(['align', 'global', prot1, prot2, '-q', '--bundle', join(dir, 'cli-auto.awb')]);
  const webAuto = await saveBundle(page, join(dir, 'web-auto.awb'));
  const cliAuto = unzip(readFileSync(join(dir, 'cli-auto.awb')));
  expect(alignmentEntries(webAuto)).toEqual(alignmentEntries(cliAuto));
  for (const k of alignmentEntries(webAuto)) expect(maskKernel(webAuto.get(k)!), k).toBe(maskKernel(cliAuto.get(k)!));
  const kernel = await page.evaluate(() => (window as any).__aw.info.kernel);
  expect(JSON.parse(webAuto.get('manifest.json')!.toString('utf8')).kernel).toBe(kernel);

  // Scalar on both sides: byte-identical.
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
  const web = join(dir, 'web.awb');
  const a = await saveBundle(page, web);
  expect(await cliOpensBundle(web)).toContain('listening on');
  const b = unzip(readFileSync(join(dir, 'cli.awb')));
  expect(alignmentEntries(a)).toEqual(alignmentEntries(b));
  expect(alignmentEntries(a).length).toBeGreaterThan(0);
  for (const k of alignmentEntries(a)) expect(a.get(k)!.equals(b.get(k)!), k).toBe(true);
  expect(a.get('viewer.html')!.toString('utf8')).toContain('alignwave');
  expect(JSON.parse(a.get('manifest.json')!.toString('utf8')).kernel).toBe('scalar');
  // A second download builds the bundle again (the first copy was handed off).
  const again = await saveBundle(page, join(dir, 'web-again.awb'));
  expect(alignmentEntries(again)).toEqual(alignmentEntries(a));
});

test('MSA of 4 DNA files: tree view and CLUSTAL', async ({ page }, info) => {
  const dir = tmp(`msa-${info.project.name}`);
  const files = dnaPrefixes(300);
  await page.goto('/');
  await ready(page);
  await page.getByTestId('file-input').setInputFiles(files);
  await expect(page.getByTestId('task-msa')).toHaveAttribute('aria-checked', 'true');
  // the largest u64 seed: carried exactly (no JS number rounding)
  const SEED = '18446744073709551615';
  await page.getByTestId('advanced').locator('summary').click();
  await page.getByTestId('opt-seed').fill('18446744073709551616');
  await expect(page.getByTestId('run-button')).toBeDisabled();
  await page.getByTestId('opt-seed').fill('');
  await page.getByTestId('opt-seed').blur();
  await expect(page.getByTestId('opt-seed')).toHaveValue('42');
  await page.getByTestId('opt-seed').fill(SEED);
  await runAndWait(page, 170_000);
  await expect(page.getByTestId('cli-command')).toContainText(`--seed ${SEED}`);
  const bundle = await saveBundle(page, join(dir, 'msa.awb'));
  const manifest = bundle.get('manifest.json')!.toString('utf8');
  expect(manifest).toMatch(new RegExp(`\\b${SEED}\\b`));
  expect(JSON.parse(manifest).kernel).toBe(await page.evaluate(() => (window as any).__aw.info.kernel));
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
  // 20 kb x 20 kb in 32-cell tiles: far longer than the test takes to cancel
  const a = synthDna(20_000, 3);
  const fa = writeFasta(dir, 'c_a.fasta', 'c_a', a);
  const fb = writeFasta(dir, 'c_b.fasta', 'c_b', mutate(a, 5));
  await page.goto('/');
  await ready(page);
  await page.getByTestId('file-input').setInputFiles([fa, fb]);
  await page.getByTestId('advanced').locator('summary').click();
  await page.getByTestId('opt-tile').fill('32');
  await page.getByTestId('run-button').click();
  await expect(page.getByTestId('run-status')).toHaveAttribute('data-state', 'running');
  await expect(page.getByTestId('progress')).toContainText(/\d+\/\d+/);
  const restarts = await page.evaluate(() => (window as any).__aw.orch.restarts);
  await page.getByTestId('cancel-button').click();
  await expect(page.getByTestId('run-status')).toHaveAttribute('data-state', 'cancelled', { timeout: 20_000 });
  await expect(page.getByTestId('run-button')).toBeEnabled();
  await expect(page.getByTestId('status-workers')).toHaveAttribute('data-workers', '0');
  await expect(page.getByTestId('empty-state')).toContainText('cancelled');
  // the soft path: the orchestrator stopped between wavefronts, not replaced
  expect(await page.evaluate(() => (window as any).__aw.orch.restarts)).toBe(restarts);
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
  // ... and they reach the exported bundle's manifest
  await runAndWait(page);
  const m = JSON.parse((await saveBundle(page, join(dir, 'warn.awb'))).get('manifest.json')!.toString('utf8'));
  const msgs = (m.warnings as { code: string; message: string }[]).map((x) => x.message).join('\n');
  expect(msgs).toContain('lowercase residues converted to uppercase');
  expect(msgs).toContain("duplicate id 'w1'");
});

test('cancel during a whole-job call ends the orchestrator and leaves no workers', async ({ page }) => {
  // The MSA's gap-penalty search is one call into the module: the
  // orchestrator cannot answer `cancel` until it returns, so the page ends
  // it (and its pool) and starts a new one.
  const files = dnaPrefixes(1500);
  await page.goto('/');
  await ready(page);
  await page.getByTestId('file-input').setInputFiles(files);
  await expect(page.getByTestId('task-msa')).toHaveAttribute('aria-checked', 'true');
  const restarts = await page.evaluate(() => (window as any).__aw.orch.restarts);
  await page.getByTestId('run-button').click();
  await expect(page.getByTestId('run-status')).toHaveAttribute('data-state', 'running');
  await page.waitForTimeout(1500);
  await page.getByTestId('cancel-button').click();
  await expect(page.getByTestId('run-status')).toHaveAttribute('data-state', 'cancelled', { timeout: 20_000 });
  expect(await page.evaluate(() => (window as any).__aw.orch.restarts)).toBe(restarts + 1);
  await expect(page.getByTestId('status-workers')).toHaveAttribute('data-workers', '0');
  await expect(page.getByTestId('run-button')).toBeEnabled();
  // The new orchestrator works.
  await page.getByTestId('file-input').setInputFiles([prot1, prot2]);
  await runAndWait(page);
  await expect(page.getByTestId('stat-score')).toHaveText(String(cliScore(cli(['align', 'global', prot1, prot2, '-q', '--no-playback']))));
});

// Served, the tiles run in a pool of workers when OPFS is usable (memory
// storage, as WebKit may have, uses the in-process pool); from file:// they
// always run in the orchestrator's in-process pool. Both must recover.
for (const where of ['served', 'file://'] as const) {
  test(`a trap in a tile worker or the orchestrator is recovered without a reload (${where})`, async ({ page }) => {
    await page.goto(where === 'served' ? '/' : pathToFileURL(DIST).href);
    await ready(page);
    const trap = (w: string) =>
      page.evaluate(async (x) => {
        try {
          await (window as any).__aw.orch.call('debug_trap', { where: x });
          return 'no error';
        } catch (e) {
          return (e as Error).message;
        }
      }, w);
    // a result on screen first: the trap takes it away (its worker state is gone)
    await page.getByTestId('file-input').setInputFiles([prot1, prot2]);
    await runAndWait(page);
    await expect(page.getByTestId('stat-score')).toBeVisible();
    // a tile call: the call fails, the workers holding it are replaced
    expect(await trap('pool')).toContain('the alignment engine stopped');
    await expect(page.getByTestId('worker-restarted')).toBeVisible();
    await expect(page.getByTestId('stat-score')).toHaveCount(0);
    await expect(page.getByTestId('download-bundle')).toHaveCount(0);
    await expect(page.getByTestId('tab-playback')).toHaveCount(0);
    await page.getByTestId('worker-restarted').getByRole('button').click(); // dismiss
    // the orchestrator itself: the page replaces it and says so
    const restarts = await page.evaluate(() => (window as any).__aw.orch.restarts);
    expect(await trap('self')).toContain('the alignment engine stopped');
    await expect(page.getByTestId('worker-restarted')).toContainText('The workers were restarted');
    await expect.poll(() => page.evaluate(() => (window as any).__aw.orch.restarts)).toBe(restarts + 1);
    // and the app still aligns
    await runAndWait(page);
    await expect(page.getByTestId('stat-score')).toHaveText(String(cliScore(cli(['align', 'global', prot1, prot2, '-q', '--no-playback']))));
  });
}

test('above the automatic limit the bundle is built on request', async ({ page }, info) => {
  const dir = tmp(`ondemand-${info.project.name}`);
  await page.goto('/?auto-bundle-max=1');
  await ready(page);
  await page.getByTestId('file-input').setInputFiles([prot1, prot2]);
  await runAndWait(page);
  await expect(page.getByTestId('bundle-deferred')).toContainText('Bundle not built');
  await expect(page.getByTestId('download-bundle')).toBeDisabled();
  await expect(page.getByTestId('tab-plots')).toHaveCount(0);
  await page.getByTestId('build-bundle').click();
  const b = await saveBundle(page, join(dir, 'built.awb'));
  expect(alignmentEntries(b).length).toBeGreaterThan(0);
  await expect(page.getByTestId('bundle-deferred')).toHaveCount(0);
  await expect(page.getByTestId('tab-plots')).toHaveCount(1);
});

test('playback: recompute requests stop once the view settles, at every zoom', async ({ page }) => {
  // 600 x 600 in 16-cell tiles: 38 x 38 tiles. The cache is cut to 16 384
  // cell units (28 of these tiles at 256 cells + 320 per block) so that
  // zooming out passes its limit, as a
  // large matrix does with the default cache.
  const dir = tmp('lru');
  const a = synthDna(600, 21);
  const fa = writeFasta(dir, 'l_a.fasta', 'l_a', a);
  const fb = writeFasta(dir, 'l_b.fasta', 'l_b', mutate(a, 22));
  await page.goto('/?playback-cells=16384');
  await ready(page);
  await page.getByTestId('file-input').setInputFiles([fa, fb]);
  await page.getByTestId('advanced').locator('summary').click();
  await page.getByTestId('opt-tile').fill('16');
  await runAndWait(page);
  await page.getByTestId('tab-playback').click();
  // cell level in the middle of the matrix, then zoom out step by step
  await page.getByTestId('playback-goto').fill('300, 300');
  await page.getByTestId('playback-goto').press('Enter');
  await page.getByTestId('playback-canvas').hover(); // keys go to the page, not the go-to field
  await page.getByTestId('playback-goto').blur();
  const state = () => page.evaluate(() => (window as any).__awPlayback.state());
  const requests = async () => (await state()).recomputeRequests as number;
  const loadedCells = async () => Number((await page.getByTestId('playback-canvas').getAttribute('data-loaded-cells')) ?? '0');
  const hint = page.getByTestId('playback-too-many');
  // the go-to's zoom: 34 px per cell (and it stays, whenever the canvas
  // gets its first size: WebKit can size it after the go-to)
  await expect.poll(async () => (await state()).scale).toBe(34);
  let over = false;
  for (let k = 0; k <= 5; k++) {
    if (k) {
      await page.keyboard.press('x'); // zoom out by 1.5
      // the zoom has landed: each step is exactly one key press
      await expect.poll(async () => (await state()).scale, `zoom step ${k}`).toBeCloseTo(34 / 1.5 ** k, 6);
    }
    // settle: no new requests over 1 s
    let prev = -1;
    await expect
      .poll(async () => {
        const r = await requests();
        const same = r === prev;
        prev = r;
        return same;
      }, { intervals: [1000], timeout: 30_000 })
      .toBe(true);
    const r0 = await requests();
    await page.waitForTimeout(1500);
    expect(await requests(), `zoom step ${k}: requests keep coming`).toBe(r0);
    const st = await state();
    expect(st.maxVisibleCost).toBe(8192);
    expect(await loadedCells()).toBeLessThanOrEqual(16384);
    // the budget counts each block's fixed cost too
    expect(st.loadedCost).toBe(st.loadedCells + st.loadedBlocks * st.blockCost);
    expect(st.loadedCost).toBeLessThanOrEqual(16384);
    // the hint follows the component's own state: shown exactly when it
    // is past the limit, which is when it is not at cell level (and the
    // limit is in cell units: the visible blocks' cost is over it then)
    over = st.tooMany;
    if (over) {
      await expect(hint, `zoom step ${k}`).toBeVisible();
      expect(st.cellMode).toBe(false);
      expect(st.visibleCost).toBeGreaterThan(st.maxVisibleCost);
    } else {
      await expect(hint, `zoom step ${k}`).toHaveCount(0);
    }
  }
  // five zoom-outs from 34 px per cell end at about 4.5 px, past the limit
  expect((await state()).scale).toBeCloseTo(34 / 1.5 ** 5, 6);
  expect(over).toBe(true);
});

test('playback: a resize keeps the zoom and the centred cell', async ({ page }) => {
  // WebKit can give the canvas its first size after a go-to: a resize must
  // neither fit the view again nor move its centre.
  const dir = tmp('resize');
  const a = synthDna(300, 41);
  const fa = writeFasta(dir, 'r_a.fasta', 'r_a', a);
  const fb = writeFasta(dir, 'r_b.fasta', 'r_b', mutate(a, 42));
  await page.goto('/');
  await ready(page);
  await page.getByTestId('file-input').setInputFiles([fa, fb]);
  await runAndWait(page);
  await page.getByTestId('tab-playback').click();
  await page.getByTestId('playback-goto').fill('150, 150');
  await page.getByTestId('playback-goto').press('Enter');
  await page.getByTestId('playback-goto').blur();
  const state = () => page.evaluate(() => (window as any).__awPlayback.state());
  await expect.poll(async () => (await state()).scale).toBe(34);
  const w0 = (await state()).width;
  await page.setViewportSize({ width: 1000, height: 800 });
  await expect.poll(async () => (await state()).width).not.toBe(w0);
  expect((await state()).scale).toBe(34);
  // the plot area's centre is still on cell (150, 150)
  const box = (await page.getByTestId('playback-canvas').boundingBox())!;
  await page.mouse.move(box.x + 34 + (box.width - 34) / 2, box.y + 34 + (box.height - 34) / 2);
  await expect(page.getByTestId('playback-hover')).toContainText('cell (150, 150)');
});

test('a tile-worker trap during .awb import is shown, and a later error keeps the imported result', async ({ page }, info) => {
  const dir = tmp(`import-trap-${info.project.name}`);
  const awb = join(dir, 'cli.awb');
  const score = String(cliScore(cli(['align', 'global', prot1, prot2, '-q', '--bundle', awb])));
  await page.goto('/');
  await ready(page);
  const storage = await page.evaluate(() => (window as any).__aw.info.storage as string);
  // the next import's playback setup traps a tile worker
  await page.evaluate(() => (window as any).__aw.orch.call('debug_trap', { where: 'import' }));
  await page.getByTestId('file-input').setInputFiles(awb);
  // never swallowed: the page says the engine stopped and the workers were restarted
  await expect(page.getByTestId('worker-restarted')).toContainText('The workers were restarted');
  await expect(page.getByTestId('worker-restarted')).toContainText('the alignment engine stopped');
  if (storage === 'memory') {
    // the in-process pool trapped in the orchestrator's own instance: it
    // was replaced, so nothing of the import is left, and the page says so
    await expect(page.getByTestId('drop-error')).toContainText('Cannot open cli.awb');
    return;
  }
  // the pool was replaced on the spot; the bundle opened without the playback the trap took
  await expect(page.getByTestId('summary')).toContainText('imported');
  await expect(page.getByTestId('stat-score')).toHaveText(score);
  await expect(page.getByTestId('tab-playback')).toHaveCount(0);
  // a later error that is not a crash (a failed playback recompute) leaves it on screen
  const msg = await page.evaluate(async () => {
    try {
      await (window as any).__aw.orch.call('recompute', { run_id: 'no-such-run', ti: 0, tj: 0 });
      return 'no error';
    } catch (e) {
      return (e as Error).message;
    }
  });
  expect(msg).toContain('has no stored tiles');
  await page.waitForTimeout(500); // a `reset` notice, if one came, has arrived
  await expect(page.getByTestId('stat-score')).toHaveText(score);
  await expect(page.getByTestId('summary')).toContainText('imported');
  await expect(page.getByTestId('download-bundle')).toBeEnabled();
  // and the new pool works
  await page.getByTestId('file-input').setInputFiles([prot1, prot2]);
  await runAndWait(page);
  await expect(page.getByTestId('stat-score')).toHaveText(score);
  await page.getByTestId('tab-playback').click();
  await expect(page.getByTestId('playback-readout')).toHaveAttribute('data-phase', 'traceback');
});

test('a failed automatic bundle build offers Build bundle again', async ({ page }, info) => {
  const dir = tmp(`bundle-retry-${info.project.name}`);
  await page.goto('/');
  await ready(page);
  await page.getByTestId('file-input').setInputFiles([prot1, prot2]);
  // the next build fails once
  await page.evaluate(() => (window as any).__aw.orch.call('debug_fail_bundle'));
  await runAndWait(page);
  await expect(page.getByTestId('export-bar')).toContainText('debug_fail_bundle');
  await expect(page.getByTestId('download-bundle')).toBeDisabled();
  await page.getByTestId('build-bundle').click();
  const b = await saveBundle(page, join(dir, 'retried.awb'));
  expect(alignmentEntries(b).length).toBeGreaterThan(0);
  await expect(page.getByTestId('build-bundle')).toHaveCount(0);
  await expect(page.getByTestId('export-bar')).not.toContainText('debug_fail_bundle');
});

// Small tiles: the cell-value cap counts cells, so at cell level values
// appear however many tiles are in view (tiny tiles are fetched in blocks).
for (const tile of [1, 4]) {
  test(`playback at tile size ${tile}: cell values appear when zoomed in, and requests settle`, async ({ page }, info) => {
    const dir = tmp(`small-tile-${tile}-${info.project.name}`);
    const a = synthDna(90, 31);
    const fa = writeFasta(dir, 's_a.fasta', 's_a', a);
    const fb = writeFasta(dir, 's_b.fasta', 's_b', mutate(a, 32));
    await page.goto('/');
    await ready(page);
    await page.getByTestId('file-input').setInputFiles([fa, fb]);
    await page.getByTestId('advanced').locator('summary').click();
    await page.getByTestId('opt-tile').fill(String(tile));
    await runAndWait(page);
    await page.getByTestId('tab-playback').click();
    await page.getByTestId('playback-goto').fill('45, 45');
    await page.getByTestId('playback-goto').press('Enter');
    const canvas = page.getByTestId('playback-canvas');
    await canvas.hover();
    await page.getByTestId('playback-goto').blur();
    const state = () => page.evaluate(() => (window as any).__awPlayback.state());
    const requests = async () => (await state()).recomputeRequests as number;
    // zoom in to the cap (80 px per cell), checking values at each step
    await expect.poll(async () => (await state()).scale).toBe(34);
    for (let k = 0; k < 6; k++) {
      // hover the centre of cell (45, 45) as the component draws it
      const at = await page.evaluate(() => (window as any).__awPlayback.cellCenter(45, 45));
      await page.mouse.move(at.x, at.y);
      const hover = page.getByTestId('playback-hover');
      await expect(hover).toContainText('cell (45, 45)');
      await expect(hover).toContainText(/H = -?\d/);
      const t = Math.floor(44 / tile);
      const cells = await page.evaluate(([x, y]) => (window as any).__awPlayback.tile(x, y), [t, t]);
      expect(cells, `tile ${t},${t} loaded`).not.toBeNull();
      const v = cells.h[(45 - cells.r0) * (cells.c1 - cells.c0) + (45 - cells.c0)] / 4;
      await expect(hover).toContainText(`H = ${v}`);
      await expect(page.getByTestId('playback-too-many')).toHaveCount(0);
      expect((await state()).cellMode).toBe(true);
      const before = (await state()).scale;
      if (before >= 80) break;
      await page.keyboard.press('z');
      await expect.poll(async () => (await state()).scale, `zoom step ${k}`).toBeCloseTo(Math.min(80, before * 1.5), 6);
    }
    expect((await state()).scale).toBe(80);
    // settled: no new requests over 1.5 s
    let prev = -1;
    await expect
      .poll(async () => {
        const r = await requests();
        const same = r === prev;
        prev = r;
        return same;
      }, { intervals: [1000], timeout: 30_000 })
      .toBe(true);
    const r0 = await requests();
    await page.waitForTimeout(1500);
    expect(await requests()).toBe(r0);
  });
}

for (const where of ['served', 'file://'] as const) {
  test(`the about panel's Environment line matches the bundle manifest (${where})`, async ({ page }, info) => {
    const dir = tmp(`env-${where === 'served' ? 'served' : 'file'}-${info.project.name}`);
    await page.goto(where === 'served' ? '/' : pathToFileURL(DIST).href);
    await ready(page);
    await page.getByTestId('about-button').click();
    const line = page.getByTestId('about-environment');
    await expect(line).toContainText('Environment:');
    const text = ((await line.textContent()) ?? '').replace(/\s+/g, ' ').trim();
    await page.keyboard.press('Escape');
    await expect(page.getByTestId('about')).toHaveCount(0);
    await page.getByTestId('file-input').setInputFiles([prot1, prot2]);
    await runAndWait(page);
    const m = JSON.parse((await saveBundle(page, join(dir, 'env.awb'))).get('manifest.json')!.toString('utf8'));
    const env = m.environment as { cross_origin_isolated: boolean; opfs: boolean; workers: number; simd: boolean };
    expect(Object.keys(env).sort()).toEqual(['cross_origin_isolated', 'opfs', 'simd', 'workers']);
    const yn = (b: boolean) => (b ? 'yes' : 'no');
    expect(text).toBe(
      `Environment: cross-origin isolated ${yn(env.cross_origin_isolated)} · OPFS ${yn(env.opfs)} · ${env.workers} ${env.workers === 1 ? 'worker' : 'workers'} · SIMD ${yn(env.simd)}`,
    );
    // and both say what the page has
    expect(env.cross_origin_isolated).toBe(await page.evaluate(() => crossOriginIsolated));
    expect(env.simd).toBe(m.kernel === 'simd128');
    const storage = await page.evaluate(() => (window as any).__aw.info.storage);
    expect(env.opfs).toBe(storage === 'opfs');
    if (where === 'file://') expect([env.opfs, env.workers]).toEqual([false, 1]);
  });
}
