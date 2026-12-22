// The release page artifact on its own: open it from file:// (limited
// mode), align prot1/prot2, and compare the score with the release CLI's.
// Every request must stay on the page itself, blob: or data: (CLAUDE.md:
// the browser makes no network requests).
import { execFileSync } from 'node:child_process';
import { existsSync, mkdtempSync, readFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { expect, test } from '@playwright/test';

const ROOT = fileURLToPath(new URL('../..', import.meta.url));
const HTML = process.env.ALIGNWAVE_RELEASE_HTML ? resolve(process.env.ALIGNWAVE_RELEASE_HTML) : '';
const BIN = process.env.ALIGNWAVE_BIN ?? join(ROOT, 'target/release/alignwave');
const prot1 = join(ROOT, 'tests/data/prot1.fasta');
const prot2 = join(ROOT, 'tests/data/prot2.fasta');

test('the release page opens from file:// and aligns prot1/prot2 like the CLI', async ({ page, context }) => {
  expect(HTML, 'set ALIGNWAVE_RELEASE_HTML to the alignwave-web-<version>.html file').not.toBe('');
  expect(existsSync(HTML), HTML).toBe(true);
  const html = readFileSync(HTML, 'utf8');
  expect(html).not.toContain('web build missing');

  const self = pathToFileURL(HTML).href;
  const offending: string[] = [];
  context.on('request', (req) => {
    const url = req.url();
    if (url === self || url.startsWith('blob:') || url.startsWith('data:')) return;
    offending.push(`${req.method()} ${url}`);
  });

  await page.goto(self);
  await expect(page.getByTestId('limited-banner')).toBeVisible();
  await expect(page.getByTestId('status-workers')).toContainText('Kernel', { timeout: 60_000 });
  await page.getByTestId('file-input').setInputFiles([prot1, prot2]);
  await page.getByTestId('run-button').click();
  await expect(page.getByTestId('run-status')).toHaveAttribute('data-state', /done|error/, { timeout: 120_000 });
  const state = await page.getByTestId('run-status').getAttribute('data-state');
  if (state !== 'done') throw new Error(`run failed: ${await page.getByTestId('run-error').textContent({ timeout: 5_000 })}`);

  const out = execFileSync(BIN, ['align', 'global', prot1, prot2, '-q', '--no-playback', '--bundle', join(mkdtempSync(join(tmpdir(), 'alignwave-release-')), 'cli.awb')], {
    encoding: 'utf8',
  });
  const m = /\bscore (-?[\d.]+)/.exec(out);
  expect(m, `no score in CLI output: ${out}`).not.toBeNull();
  expect(Number(await page.getByTestId('stat-score').textContent())).toBe(Number(m![1]));
  expect(offending, 'requests that leave the page').toEqual([]);
});
