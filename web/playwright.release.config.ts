// The release smoke test (.github/workflows/release.yml, job `html-smoke`):
// the downloaded alignwave-web-<version>.html artifact, opened from
// file:// as a user would open it, aligns prot1/prot2 with the release CLI's
// score. No web server: ALIGNWAVE_RELEASE_HTML is the page,
// ALIGNWAVE_BIN the CLI (default target/release/alignwave).
import { defineConfig, devices } from '@playwright/test';

export default defineConfig({
  testDir: './tests-release',
  timeout: 180_000,
  expect: { timeout: 30_000 },
  workers: 1,
  retries: 0,
  reporter: process.env.CI ? [['list'], ['github']] : [['list']],
  use: { viewport: { width: 1440, height: 960 }, trace: 'retain-on-failure' },
  projects: [
    { name: 'chromium', use: { ...devices['Desktop Chrome'] } },
    { name: 'firefox', use: { ...devices['Desktop Firefox'] } },
  ],
});
