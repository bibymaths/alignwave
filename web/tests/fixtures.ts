// The test fixture every spec uses: Playwright's `test` with a network
// guard. The app must make no network requests (CLAUDE.md): every request
// of the page and its workers must be same-origin (the served page and
// bundle.awb), `blob:` or `data:` (or the page's own file for file://).
// Anything else fails the test.
import { dirname } from 'node:path';
import { pathToFileURL } from 'node:url';
import { test as base, expect } from '@playwright/test';
import { DIST } from './helpers';

const distDir = pathToFileURL(dirname(DIST)).href + '/';

export const test = base.extend<{ networkGuard: void }>({
  networkGuard: [
    async ({ context, baseURL }, use) => {
      const origin = new URL(baseURL ?? 'http://127.0.0.1').origin;
      const offending: string[] = [];
      context.on('request', (req) => {
        const url = req.url();
        if (url.startsWith('blob:') || url.startsWith('data:') || url.startsWith(distDir)) return;
        try {
          if (new URL(url).origin === origin) return;
        } catch {
          /* unparsable: an offence */
        }
        offending.push(`${req.method()} ${url}`);
      });
      await use();
      expect(offending, 'requests that leave the page').toEqual([]);
    },
    { auto: true },
  ],
});

export { expect };
