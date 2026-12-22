// The built page makes no network requests (CLAUDE.md, spec §9): no remote
// src/href, no remote fetch() or import(), and the service-worker shim is
// loaded by a relative URL. Static checks of web/dist; run once.
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { expect, test } from '@playwright/test';
import { DIST, ROOT } from './helpers';

test.beforeEach(({}, info) => {
  test.skip(info.project.name !== 'chromium', 'static check, run once');
});

const html = () => readFileSync(DIST, 'utf8');

test('dist is one self-contained page', () => {
  const h = html();
  expect(h.length).toBeGreaterThan(100_000);
  // no external scripts, styles or module preloads
  expect(/<script[^>]+src=["'](?!data:)/i.test(h), 'external <script src>').toBe(false);
  expect(/<link[^>]+rel=["']?(stylesheet|modulepreload)/i.test(h), 'external <link>').toBe(false);
});

test('no remote URLs in src= or href=', () => {
  const h = html();
  const hits = [...h.matchAll(/\b(?:src|href)\s*=\s*["'`]?\s*(https?:)?\/\//gi)].map((m) => h.slice(m.index!, m.index! + 80));
  expect(hits).toEqual([]);
});

test('no remote fetch() or import()', () => {
  const h = html();
  const remote = /\b(fetch|import)\s*\(\s*(["'`])\s*(https?:)?\/\//g;
  expect([...h.matchAll(remote)].map((m) => h.slice(m.index!, m.index! + 80))).toEqual([]);
  // every fetch of a literal URL is relative
  for (const m of h.matchAll(/\bfetch\s*\(\s*(["'`])([^"'`]*)\1/g)) expect(m[2], m[0]).not.toMatch(/^(https?:)?\/\//);
  // no remote importScripts / new Worker(url) / sendBeacon / WebSocket
  expect(/importScripts\s*\(\s*["'`]https?:/.test(h), 'remote importScripts').toBe(false);
  expect(/new\s+(?:Shared)?Worker\s*\(\s*["'`]https?:/.test(h), 'remote worker').toBe(false);
  expect(/sendBeacon\s*\(/.test(h), 'sendBeacon').toBe(false);
  expect(/new\s+WebSocket\s*\(/.test(h), 'WebSocket').toBe(false);
});

test('service-worker shim: vendored with licence, loaded by a relative URL', () => {
  const h = html();
  expect(/(["'`])\.\/coi-serviceworker\.js\1/.test(h), 'relative shim URL').toBe(true);
  expect(/(["'`])(https?:)?\/\/[^"'`]*coi-serviceworker/.test(h), 'no absolute shim URL').toBe(false);
  const sw = readFileSync(join(ROOT, 'web/dist/coi-serviceworker.js'), 'utf8');
  expect(sw).toContain('MIT License');
  expect(sw).toContain('https://github.com/gzuidhof/coi-serviceworker');
  // its own registration uses the script's own (relative) src
  expect(sw).toContain('n.serviceWorker.register(window.document.currentScript.src)');
});
