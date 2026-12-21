//! `dpbin`: the versioned binary tile format of the on-disk checkpoint
//! store (`.awdp`). Layout, byte by byte (all integers little-endian):
//!
//! ```text
//! 0   4   magic b"AWDP"
//! 4   2   u16 major (= 1)
//! 6   2   u16 minor (= 0)
//! 8   4   u32 header length H
//! 12  H   JSON header (UTF-8)
//! 12+H .. i32 arrays, in this fixed order:
//!         bottom_h bottom_e bottom_f right_h right_e right_f best lod
//! ```
//!
//! The JSON header is
//! `{"mode","gaps":{"open","extend"},"tile":{"ti","tj","r0","r1","c0","c1"},
//! "layers":{<name>: <length>, ...},"score_scale":4}`; `mode` is one of
//! `global`, `local`, `semiglobal`, `lcs`; gaps are in quarter units;
//! `layers` lists the array lengths in the on-disk order. `best` is
//! `[score, i, j]` (length 3); `i` and `j` must fit an `i32`.
//!
//! Versioning: a reader accepts major 1 only ([`AwError::Unsupported`]
//! otherwise). Within major 1 a minor bump may only add header keys and
//! append arrays after `lod`; a 1.0 reader ignores unknown header keys and
//! accepts trailing bytes in files with minor > 0.
//!
//! Errors: bad magic, truncation, a malformed header, lengths that disagree
//! with the tile coordinates or the file size, and trailing bytes (minor 0)
//! are [`AwError::Store`], the same error every checkpoint store failure
//! uses. Reading never panics and never allocates more than the file holds
//! (every length is validated against the bytes actually present).

use std::io::{Read, Write};

use crate::dp::types::LOD_MAX;
use crate::dp::{Boundary, Mode, TileCoords, TileResult};
use crate::scoring::{GapModel, SCALE};
use crate::{AwError, Result};

pub const MAGIC: &[u8; 4] = b"AWDP";
/// The only major version this crate reads and writes.
pub const DPBIN_MAJOR: u16 = 1;
/// The minor version written.
pub const DPBIN_MINOR: u16 = 0;
const MAX_HEADER: usize = 1 << 16;
const LAYERS: [&str; 8] = [
    "bottom_h", "bottom_e", "bottom_f", "right_h", "right_e", "right_f", "best", "lod",
];

/// What a tile file records about the run besides the tile itself.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct TileMeta {
    pub mode: Mode,
    /// Gap penalties in quarter units.
    pub gaps: GapModel,
}

/// Lower-case name of a mode as written in headers and manifests.
pub fn mode_name(m: Mode) -> &'static str {
    match m {
        Mode::Global => "global",
        Mode::Local => "local",
        Mode::SemiGlobal => "semiglobal",
        Mode::Lcs => "lcs",
    }
}

fn mode_from(s: &str) -> Option<Mode> {
    Some(match s {
        "global" => Mode::Global,
        "local" => Mode::Local,
        "semiglobal" => Mode::SemiGlobal,
        "lcs" => Mode::Lcs,
        _ => return None,
    })
}

fn bad(msg: impl Into<String>) -> AwError {
    AwError::Store(format!("dpbin: {}", msg.into()))
}

fn lod_len(t: &TileCoords) -> usize {
    t.height().min(LOD_MAX) * t.width().min(LOD_MAX)
}

/// Write tile `t` / `r` with `meta` in the header. Errors: `Store` if the
/// tile is inconsistent (boundary or lod lengths do not match `t`, or best
/// coordinates exceed `i32`), `Io` from the writer.
pub fn write_tile(
    w: &mut dyn Write,
    meta: &TileMeta,
    t: &TileCoords,
    r: &TileResult,
) -> Result<()> {
    check_coords(t)?;
    let lens = [
        r.bottom.h.len(),
        r.bottom.e.len(),
        r.bottom.f.len(),
        r.right.h.len(),
        r.right.e.len(),
        r.right.f.len(),
        3,
        r.lod.len(),
    ];
    let want = expected_lens(t);
    if lens != want {
        return Err(bad(format!(
            "tile {t:?} has layer lengths {lens:?}, expected {want:?}"
        )));
    }
    let to_i32 = |v: usize| {
        i32::try_from(v).map_err(|_| bad(format!("best coordinate {v} does not fit an i32")))
    };
    let best = [r.best.0, to_i32(r.best.1)?, to_i32(r.best.2)?];
    let layers: Vec<String> = LAYERS
        .iter()
        .zip(lens)
        .map(|(n, l)| format!("\"{n}\":{l}"))
        .collect();
    let header = format!(
        "{{\"mode\":\"{}\",\"gaps\":{{\"open\":{},\"extend\":{}}},\"tile\":{{\"ti\":{},\"tj\":{},\"r0\":{},\"r1\":{},\"c0\":{},\"c1\":{}}},\"layers\":{{{}}},\"score_scale\":{}}}",
        mode_name(meta.mode),
        meta.gaps.open,
        meta.gaps.extend,
        t.ti,
        t.tj,
        t.r0,
        t.r1,
        t.c0,
        t.c1,
        layers.join(","),
        SCALE
    );
    let total = 12 + header.len() + 4 * lens.iter().sum::<usize>();
    let mut out = Vec::with_capacity(total);
    out.extend_from_slice(MAGIC);
    out.extend_from_slice(&DPBIN_MAJOR.to_le_bytes());
    out.extend_from_slice(&DPBIN_MINOR.to_le_bytes());
    out.extend_from_slice(&(header.len() as u32).to_le_bytes());
    out.extend_from_slice(header.as_bytes());
    let mut put = |a: &[i32]| {
        a.iter()
            .for_each(|x| out.extend_from_slice(&x.to_le_bytes()))
    };
    put(&r.bottom.h);
    put(&r.bottom.e);
    put(&r.bottom.f);
    put(&r.right.h);
    put(&r.right.e);
    put(&r.right.f);
    put(&best);
    put(&r.lod);
    w.write_all(&out)?;
    Ok(())
}

/// Largest tile side a dpbin file may hold.
const MAX_SIDE: usize = 1 << 24;

/// Largest possible dpbin file: the fixed 12 bytes, the largest header and
/// every array at its largest (`3 (w + 1) + 3 h + 3 + LOD_MAX^2` `i32`s
/// with `h = w = 2^24`). Readers of untrusted containers (the bundle) use
/// it as the size limit of a tile entry.
pub const MAX_TILE_BYTES: u64 =
    (12 + MAX_HEADER + 4 * (3 * (MAX_SIDE + 1) + 3 * MAX_SIDE + 3 + LOD_MAX * LOD_MAX)) as u64;

/// A tile has at least one cell and each side is at most `MAX_SIDE`, which
/// keeps every length computation far from overflow on 32-bit targets.
fn check_coords(t: &TileCoords) -> Result<()> {
    if t.r1 <= t.r0 || t.c1 <= t.c0 || t.r1 - t.r0 > MAX_SIDE || t.c1 - t.c0 > MAX_SIDE {
        return Err(bad(format!("bad tile coordinates {t:?}")));
    }
    Ok(())
}

fn expected_lens(t: &TileCoords) -> [usize; 8] {
    let (h, w) = (t.height(), t.width());
    [w + 1, w + 1, w + 1, h, h, h, 3, lod_len(t)]
}

/// Read a tile written by [`write_tile`].
pub fn read_tile(r: &mut dyn Read) -> Result<(TileCoords, TileResult)> {
    read_tile_with_meta(r).map(|(_, t, r)| (t, r))
}

/// [`read_tile`] plus the header's mode and gaps.
pub fn read_tile_with_meta(r: &mut dyn Read) -> Result<(TileMeta, TileCoords, TileResult)> {
    let mut fixed = [0u8; 12];
    read_exact(r, &mut fixed)?;
    if &fixed[..4] != MAGIC {
        return Err(bad("bad magic (not a dpbin tile)"));
    }
    let major = u16::from_le_bytes([fixed[4], fixed[5]]);
    let minor = u16::from_le_bytes([fixed[6], fixed[7]]);
    if major != DPBIN_MAJOR {
        return Err(AwError::Unsupported(format!(
            "dpbin major version {major} (this build reads {DPBIN_MAJOR})"
        )));
    }
    let hlen = u32::from_le_bytes([fixed[8], fixed[9], fixed[10], fixed[11]]) as usize;
    if hlen > MAX_HEADER {
        return Err(bad(format!("header length {hlen} exceeds {MAX_HEADER}")));
    }
    let mut hbytes = vec![0u8; hlen];
    read_exact(r, &mut hbytes)?;
    let (meta, t, lens) = parse_header(&hbytes)?;

    // Validate against the tile before reading any array.
    let want = expected_lens(&t);
    if lens != want {
        return Err(bad(format!(
            "layer lengths {lens:?} do not match tile {t:?} (expected {want:?})"
        )));
    }
    let nbytes = 4 * want.iter().sum::<usize>();
    let mut data = Vec::new();
    // Read one byte more than needed to detect trailing data.
    r.take(nbytes as u64 + 1)
        .read_to_end(&mut data)
        .map_err(|e| bad(format!("read error: {e}")))?;
    if data.len() < nbytes {
        return Err(bad("truncated file"));
    }
    if data.len() > nbytes && minor == 0 {
        return Err(bad("trailing bytes after the last array"));
    }
    let mut vals = data[..nbytes]
        .as_chunks::<4>()
        .0
        .iter()
        .map(|c| i32::from_le_bytes([c[0], c[1], c[2], c[3]]));
    let mut take = |n: usize| -> Vec<i32> { vals.by_ref().take(n).collect() };
    let bottom = Boundary {
        h: take(want[0]),
        e: take(want[1]),
        f: take(want[2]),
    };
    let right = Boundary {
        h: take(want[3]),
        e: take(want[4]),
        f: take(want[5]),
    };
    let b = take(3);
    let lod = take(want[7]);
    let coord = |v: i32| usize::try_from(v).map_err(|_| bad("negative best coordinate"));
    let best = (b[0], coord(b[1])?, coord(b[2])?);
    Ok((
        meta,
        t,
        TileResult {
            bottom,
            right,
            best,
            lod,
        },
    ))
}

fn read_exact(r: &mut dyn Read, buf: &mut [u8]) -> Result<()> {
    r.read_exact(buf).map_err(|e| {
        if e.kind() == std::io::ErrorKind::UnexpectedEof {
            bad("truncated file")
        } else {
            bad(format!("read error: {e}"))
        }
    })
}

fn parse_header(bytes: &[u8]) -> Result<(TileMeta, TileCoords, [usize; 8])> {
    let v: serde_json::Value =
        serde_json::from_slice(bytes).map_err(|e| bad(format!("bad header JSON: {e}")))?;
    let get = |v: &serde_json::Value, k: &str| -> Result<serde_json::Value> {
        v.get(k)
            .cloned()
            .ok_or_else(|| bad(format!("header lacks \"{k}\"")))
    };
    let uint = |v: serde_json::Value, what: &str| -> Result<usize> {
        v.as_u64()
            .and_then(|x| usize::try_from(x).ok())
            .ok_or_else(|| bad(format!("header \"{what}\" is not an unsigned integer")))
    };
    let int = |v: serde_json::Value, what: &str| -> Result<i32> {
        v.as_i64()
            .and_then(|x| i32::try_from(x).ok())
            .ok_or_else(|| bad(format!("header \"{what}\" is not an i32")))
    };
    let mode = get(&v, "mode")?
        .as_str()
        .and_then(mode_from)
        .ok_or_else(|| bad("unknown mode"))?;
    let g = get(&v, "gaps")?;
    let gaps = GapModel {
        open: int(get(&g, "open")?, "gaps.open")?,
        extend: int(get(&g, "extend")?, "gaps.extend")?,
    };
    let scale = int(get(&v, "score_scale")?, "score_scale")?;
    if scale != SCALE {
        return Err(bad(format!("score_scale {scale}, expected {SCALE}")));
    }
    let tj = get(&v, "tile")?;
    let t = TileCoords {
        ti: uint(get(&tj, "ti")?, "tile.ti")?,
        tj: uint(get(&tj, "tj")?, "tile.tj")?,
        r0: uint(get(&tj, "r0")?, "tile.r0")?,
        r1: uint(get(&tj, "r1")?, "tile.r1")?,
        c0: uint(get(&tj, "c0")?, "tile.c0")?,
        c1: uint(get(&tj, "c1")?, "tile.c1")?,
    };
    check_coords(&t)?;
    let layers = get(&v, "layers")?;
    let mut lens = [0usize; 8];
    for (l, name) in lens.iter_mut().zip(LAYERS) {
        *l = uint(get(&layers, name)?, name)?;
    }
    Ok((TileMeta { mode, gaps }, t, lens))
}
