# alignwave-buildinfo

Build-script helper shared by the [alignwave](https://github.com/bibymaths/alignwave)
CLI and Python crates. It embeds the git hash and the built web app page into
the binary. Releases ship the page and the hash inside this crate, so builds
from crates.io get the real browser app. It is not meant for use outside
alignwave.

Licence: MIT.
