// End-to-end tests of the built app (dist/index.html) as `alignwave serve`
// serves it. Build first: scripts/build-wasm.sh, `npm run build`, then the
// CLI with ALIGNWAVE_WEB_DIST=web/dist (see web/README.md). The CLI binary
// is ALIGNWAVE_BIN, default target/release/alignwave.
import { fileURLToPath } from 'node:url';
import { defineConfig, devices } from '@playwright/test';

export const PORT = Number(process.env.ALIGNWAVE_TEST_PORT ?? 18790);
const root = fileURLToPath(new URL('..', import.meta.url));
const bin = process.env.ALIGNWAVE_BIN ?? `${root}target/release/alignwave`;

// WebKit runs where its system libraries are installed (`npx playwright
// install --with-deps webkit`, as CI does): opt in with ALIGNWAVE_E2E_WEBKIT=1.
const withWebkit = process.env.ALIGNWAVE_E2E_WEBKIT === '1';

const projects = [
  { name: 'chromium', use: { ...devices['Desktop Chrome'] } },
  { name: 'firefox', use: { ...devices['Desktop Firefox'] } },
];
if (withWebkit) projects.push({ name: 'webkit', use: { ...devices['Desktop Safari'] } });

export default defineConfig({
  testDir: './tests',
  timeout: 180_000,
  expect: { timeout: 20_000 },
  fullyParallel: false,
  workers: 1,
  // One retry in CI; a test that passes only on its retry is reported as
  // flaky, not hidden: `list` names it under "flaky" in the summary and
  // `github` annotates it in the run's log.
  retries: process.env.CI ? 1 : 0,
  reporter: process.env.CI ? [['list'], ['github'], ['html', { open: 'never' }]] : [['list']],
  use: {
    baseURL: `http://127.0.0.1:${PORT}`,
    viewport: { width: 1440, height: 960 },
    acceptDownloads: true,
    trace: 'retain-on-failure',
  },
  projects,
  webServer: {
    // ALIGNWAVE_E2E_PREVIEW=1: `vite preview` (same headers) instead of the
    // CLI, while working on the app; the real runs use `alignwave serve`.
    command: process.env.ALIGNWAVE_E2E_PREVIEW
      ? `npx vite preview --port ${PORT} --strictPort --host 127.0.0.1`
      : `"${bin}" serve --no-open --port ${PORT}`,
    url: `http://127.0.0.1:${PORT}/`,
    reuseExistingServer: false,
    stderr: 'pipe',
    timeout: 30_000,
  },
});
