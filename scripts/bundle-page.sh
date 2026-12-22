#!/usr/bin/env bash
# Copy the built web app page and the commit hash into the alignwave-buildinfo
# package (crates/alignwave-buildinfo/bundled/, gitignored), so the crates.io
# crate and the Python sdist carry them (release.yml: crates, sdist,
# publish-crates).
#
# Usage: scripts/bundle-page.sh PATH/TO/index.html
#
# Fails when the page is the "web build missing" stub or small enough to be
# one, or when the working tree differs from the commit in anything but
# ignored files (the packaging steps pass --allow-dirty for these two
# untracked files only).
set -euo pipefail

page="${1:?usage: scripts/bundle-page.sh PATH/TO/index.html}"
root="$(cd "$(dirname "$0")/.." && pwd)"
dest="$root/crates/alignwave-buildinfo/bundled"

if [ -n "$(git -C "$root" status --porcelain)" ]; then
  echo "the working tree differs from the commit:" >&2
  git -C "$root" status --porcelain >&2
  exit 1
fi
if grep -q "web build missing" "$page"; then
  echo "$page is the stub page, not the web app" >&2
  exit 1
fi
size=$(wc -c <"$page")
if [ "$size" -lt 100000 ]; then
  echo "$page is $size bytes: too small for the web app" >&2
  exit 1
fi

mkdir -p "$dest"
cp "$page" "$dest/index.html"
git -C "$root" rev-parse HEAD >"$dest/git-hash"
ls -l "$dest"
echo "git-hash: $(cat "$dest/git-hash")"
