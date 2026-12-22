//! The `alignwave` binary end to end: exit codes, outputs, progress logs
//! and the local server.
//!
//! Fixtures are small: two ~40-base DNA sequences written to a temp dir,
//! `prot1` / `prot2` only for the brief's pairwise bundle test, and the
//! first 1000 bases of `dna1`–`dna4` for the brief's MSA test (the full
//! files are up to 66 kb; a debug MSA of those would take far too long).

use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::process::{Child, Command as StdCommand, Stdio};
use std::time::Duration;

use alignwave_core::bundle::Bundle;
use assert_cmd::Command;
use predicates::prelude::*;

const A: &str = "ACGTACGTTAGCCGATAGGCTTACGATCGATCGGATCCAT";
const B: &str = "ACGTCCGTTAGCGATAGGCTAACGATCGTTCGGATCAT";

fn data(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/data")
        .join(name)
}

fn aw() -> Command {
    Command::cargo_bin("alignwave").unwrap()
}

fn write(dir: &Path, name: &str, text: &str) -> PathBuf {
    let p = dir.join(name);
    std::fs::write(&p, text).unwrap();
    p
}

/// `a.fa` and `b.fa` with one record each.
fn pair(dir: &Path) -> (PathBuf, PathBuf) {
    (
        write(dir, "a.fa", &format!(">seqA\n{A}\n")),
        write(dir, "b.fa", &format!(">seqB\n{B}\n")),
    )
}

fn open_bundle(p: &Path) -> Bundle {
    Bundle::open(&std::fs::read(p).unwrap()).unwrap()
}

// ---------- the brief's tests ----------

#[test]
fn align_global_writes_a_bundle_that_opens() {
    let tmp = tempfile::tempdir().unwrap();
    let out = tmp.path().join("t.awb");
    aw().args(["align", "global"])
        .arg(data("prot1.fasta"))
        .arg(data("prot2.fasta"))
        .arg("--bundle")
        .arg(&out)
        .arg("--quiet")
        .assert()
        .success();
    let b = open_bundle(&out);
    let m = b.manifest();
    assert_eq!(m.runs.len(), 1);
    assert_eq!(m.runs[0].mode, "global");
    assert!(m.command.contains("align global"), "{}", m.command);
    assert!(m.created_utc.ends_with('Z'), "{}", m.created_utc);
    assert_ne!(m.git_hash, "");
    assert!(b.file("viewer.html").is_some());
}

#[test]
fn msa_outdir_writes_clustal() {
    let tmp = tempfile::tempdir().unwrap();
    let mut files = Vec::new();
    for n in ["dna1", "dna2", "dna3", "dna4"] {
        let text = std::fs::read_to_string(data(&format!("{n}.fasta"))).unwrap();
        let mut lines = text.lines();
        let header = lines.next().unwrap();
        let seq: String = lines.collect::<String>().chars().take(1000).collect();
        files.push(write(
            tmp.path(),
            &format!("{n}.fasta"),
            &format!("{header}\n{seq}\n"),
        ));
    }
    let d = tmp.path().join("d");
    aw().arg("msa")
        .args(&files)
        .args(["--seed", "1", "--outdir"])
        .arg(&d)
        .arg("--quiet")
        .assert()
        .success();
    let aln = std::fs::read_to_string(d.join("alignment/msa.aln")).unwrap();
    assert!(aln.starts_with("CLUSTAL"), "{}", &aln[..aln.len().min(80)]);
    let man: serde_json::Value =
        serde_json::from_slice(&std::fs::read(d.join("manifest.json")).unwrap()).unwrap();
    assert_eq!(man["seeds"], serde_json::json!([1]));
}

#[test]
fn gap_not_a_quarter_multiple_is_a_usage_error() {
    let tmp = tempfile::tempdir().unwrap();
    let (a, b) = pair(tmp.path());
    aw().args(["align", "global"])
        .arg(&a)
        .arg(&b)
        .args(["--gap-extend", "-0.3", "--quiet"])
        .current_dir(tmp.path())
        .assert()
        .code(2)
        .stderr(predicate::str::contains("multiple of 0.25"));
}

#[test]
fn missing_file_is_a_runtime_error_naming_the_path() {
    let tmp = tempfile::tempdir().unwrap();
    let (a, _) = pair(tmp.path());
    let missing = tmp.path().join("no-such-file.fa");
    aw().args(["align", "global"])
        .arg(&a)
        .arg(&missing)
        .arg("--quiet")
        .current_dir(tmp.path())
        .assert()
        .code(1)
        .stderr(predicate::str::contains(missing.display().to_string()));
}

#[test]
fn log_json_emits_parseable_progress_lines() {
    let tmp = tempfile::tempdir().unwrap();
    let (a, b) = pair(tmp.path());
    let out = aw()
        .args(["align", "global"])
        .arg(&a)
        .arg(&b)
        .args(["--log-json", "--bundle"])
        .arg(tmp.path().join("t.awb"))
        .output()
        .unwrap();
    assert!(out.status.success());
    let err = String::from_utf8(out.stderr).unwrap();
    let mut starts = 0;
    for line in err.lines() {
        let v: serde_json::Value =
            serde_json::from_str(line).unwrap_or_else(|e| panic!("{e}: {line}"));
        if v["event"] == "StageStart" {
            starts += 1;
            assert!(v["id"].is_string() && v["total"].is_u64(), "{line}");
        }
    }
    assert!(starts > 0, "no StageStart in:\n{err}");
}

/// A running `serve` / `view`, killed on drop.
struct Server {
    child: Child,
    port: u16,
}

impl Drop for Server {
    fn drop(&mut self) {
        let _ = self.child.kill();
        let _ = self.child.wait();
    }
}

fn spawn_server(args: &[&std::ffi::OsStr]) -> Server {
    let mut child = StdCommand::new(assert_cmd::cargo::cargo_bin("alignwave"))
        .args(args)
        .stdout(Stdio::null())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let mut lines = BufReader::new(child.stderr.take().unwrap()).lines();
    let port = loop {
        let line = lines
            .next()
            .expect("server exited before listening")
            .unwrap();
        if let Some(rest) = line.strip_prefix("listening on http://127.0.0.1:") {
            break rest.trim_end_matches('/').parse().unwrap();
        }
    };
    // Keep draining stderr so the server never blocks on a full pipe.
    std::thread::spawn(move || for _ in lines {});
    Server { child, port }
}

fn get(port: u16, path: &str) -> ureq::http::Response<ureq::Body> {
    ureq::get(format!("http://127.0.0.1:{port}{path}"))
        .config()
        .http_status_as_error(false)
        .timeout_global(Some(Duration::from_secs(20)))
        .build()
        .call()
        .unwrap()
}

/// A raw HTTP/1.1 request (any Host, method and path, unnormalised; an
/// empty `host` sends no Host header): `(status, lower-case header lines,
/// body)`.
fn raw(port: u16, method: &str, path: &str, host: &str) -> (u16, Vec<String>, Vec<u8>) {
    use std::io::{Read, Write};
    let mut s = std::net::TcpStream::connect(("127.0.0.1", port)).unwrap();
    s.set_read_timeout(Some(Duration::from_secs(20))).unwrap();
    s.set_write_timeout(Some(Duration::from_secs(20))).unwrap();
    let host_line = if host.is_empty() {
        String::new()
    } else {
        format!("Host: {host}\r\n")
    };
    write!(
        s,
        "{method} {path} HTTP/1.1\r\n{host_line}Connection: close\r\nContent-Length: 0\r\n\r\n"
    )
    .unwrap();
    let mut buf = Vec::new();
    s.read_to_end(&mut buf).unwrap();
    let split = buf
        .windows(4)
        .position(|w| w == b"\r\n\r\n")
        .expect("end of headers");
    let head = String::from_utf8(buf[..split].to_vec()).unwrap();
    let mut lines = head.split("\r\n");
    let status = lines
        .next()
        .unwrap()
        .split(' ')
        .nth(1)
        .unwrap()
        .parse()
        .unwrap();
    let headers = lines.map(str::to_ascii_lowercase).collect();
    (status, headers, buf[split + 4..].to_vec())
}

fn has_isolation(headers: &[String]) {
    for h in [
        "cross-origin-opener-policy: same-origin",
        "cross-origin-embedder-policy: require-corp",
        "cross-origin-resource-policy: same-origin",
    ] {
        assert!(headers.iter().any(|l| l == h), "no '{h}' in {headers:?}");
    }
}

fn header<'r>(r: &'r ureq::http::Response<ureq::Body>, name: &str) -> &'r str {
    r.headers()
        .get(name)
        .unwrap_or_else(|| panic!("no {name} header"))
        .to_str()
        .unwrap()
}

#[test]
fn serve_answers_with_isolation_headers() {
    let s = spawn_server(&[
        "serve".as_ref(),
        "--no-open".as_ref(),
        "--port".as_ref(),
        "0".as_ref(),
    ]);
    let mut r = get(s.port, "/");
    assert_eq!(r.status(), 200);
    assert_eq!(header(&r, "Cross-Origin-Opener-Policy"), "same-origin");
    assert_eq!(header(&r, "Cross-Origin-Embedder-Policy"), "require-corp");
    assert_eq!(header(&r, "Cross-Origin-Resource-Policy"), "same-origin");
    assert!(header(&r, "Content-Type").starts_with("text/html"));
    let body = r.body_mut().read_to_string().unwrap();
    assert!(
        body.contains("<html") || body.contains("<!DOCTYPE"),
        "{body}"
    );
    // No bundle given: 404, still with the headers.
    let r = get(s.port, "/bundle.awb");
    assert_eq!(r.status(), 404);
    assert_eq!(header(&r, "Cross-Origin-Embedder-Policy"), "require-corp");
}

// ---------- controller rulings ----------

#[test]
fn view_serves_the_bundle() {
    let tmp = tempfile::tempdir().unwrap();
    let (a, b) = pair(tmp.path());
    let out = tmp.path().join("v.awb");
    aw().args(["align", "local"])
        .arg(&a)
        .arg(&b)
        .arg("--bundle")
        .arg(&out)
        .arg("--quiet")
        .assert()
        .success();
    let s = spawn_server(&[
        "view".as_ref(),
        out.as_os_str(),
        "--no-open".as_ref(),
        "--port".as_ref(),
        "0".as_ref(),
    ]);
    let mut r = get(s.port, "/bundle.awb");
    assert_eq!(r.status(), 200);
    assert_eq!(header(&r, "Cross-Origin-Opener-Policy"), "same-origin");
    let bytes = r.body_mut().read_to_vec().unwrap();
    assert_eq!(bytes, std::fs::read(&out).unwrap());
}

#[test]
fn view_rejects_a_file_that_is_not_a_bundle() {
    let tmp = tempfile::tempdir().unwrap();
    let (a, _) = pair(tmp.path());
    aw().arg("view")
        .arg(&a)
        .arg("--no-open")
        .assert()
        .code(1)
        .stderr(predicate::str::contains("a.fa"));
}

#[test]
fn ref_gaps_reach_the_manifest() {
    let tmp = tempfile::tempdir().unwrap();
    let f = write(
        tmp.path(),
        "m.fa",
        ">s1\nMKTAYIAKQRQISFVKSHFSRQLE\n>s2\nMKTAYIAKQRQISFVKSHFSRQ\n>s3\nMKSAYIAKQRQLSFVKSHFSRQLE\n",
    );
    let out = tmp.path().join("m.awb");
    aw().arg("msa")
        .arg(&f)
        .args(["--ref-gaps", "-12,-1.5", "--builder", "progressive"])
        .args(["--refine-rounds", "1", "--refine-iters", "1", "--quiet"])
        .arg("--bundle")
        .arg(&out)
        .assert()
        .success();
    let b = open_bundle(&out);
    let o = &b.manifest().options;
    assert_eq!(
        o["ref_gaps"],
        serde_json::json!({"open": -12.0, "extend": -1.5})
    );
}

#[test]
fn ref_gaps_must_be_two_quarter_multiples() {
    let tmp = tempfile::tempdir().unwrap();
    let f = write(tmp.path(), "m.fa", ">s1\nMKTAY\n>s2\nMKTAY\n");
    for bad in ["-11", "-11,-0.3", "x,-1"] {
        aw().arg("msa")
            .arg(&f)
            .args(["--ref-gaps", bad, "--quiet"])
            .current_dir(tmp.path())
            .assert()
            .code(2)
            .stderr(predicate::str::contains("--ref-gaps"));
    }
    // Without a grid search there is nothing to score under it.
    aw().arg("msa")
        .arg(&f)
        .args([
            "--ref-gaps",
            "-11,-1",
            "--gap-open",
            "-10",
            "--gap-extend",
            "-1",
        ])
        .current_dir(tmp.path())
        .assert()
        .code(2)
        .stderr(predicate::str::contains("--ref-gaps"));
}

/// Decision: an unknown built-in matrix name (and no file of that name) is
/// a usage error, exit 2, with the core's message naming it.
#[test]
fn unknown_matrix_is_a_usage_error_naming_it() {
    let tmp = tempfile::tempdir().unwrap();
    let (a, b) = pair(tmp.path());
    aw().args(["align", "global"])
        .arg(&a)
        .arg(&b)
        .args(["--matrix", "NOSUCHMATRIX", "--quiet"])
        .current_dir(tmp.path())
        .assert()
        .code(2)
        .stderr(predicate::str::contains("NOSUCHMATRIX"));
}

#[test]
fn matrix_file_is_loaded() {
    let tmp = tempfile::tempdir().unwrap();
    let (a, b) = pair(tmp.path());
    let m = write(
        tmp.path(),
        "MYDNA",
        "   A  C  G  T\nA  2 -1 -1 -1\nC -1  2 -1 -1\nG -1 -1  2 -1\nT -1 -1 -1  2\n",
    );
    let out = tmp.path().join("t.awb");
    aw().args(["align", "global"])
        .arg(&a)
        .arg(&b)
        .arg("--matrix")
        .arg(&m)
        .arg("--bundle")
        .arg(&out)
        .arg("--quiet")
        .assert()
        .success();
    assert_eq!(open_bundle(&out).manifest().options["matrix"], "MYDNA");
}

#[test]
fn piped_and_no_color_output_has_no_ansi_escapes() {
    let tmp = tempfile::tempdir().unwrap();
    let (a, b) = pair(tmp.path());
    for extra in [&[][..], &["--no-color"][..]] {
        let out = aw()
            .args(["align", "global"])
            .arg(&a)
            .arg(&b)
            .args(extra)
            .arg("--bundle")
            .arg(tmp.path().join("t.awb"))
            .output()
            .unwrap();
        assert!(out.status.success());
        let so = String::from_utf8(out.stdout).unwrap();
        assert!(so.contains("seqA") && so.contains("seqB"), "{so}");
        assert!(!so.contains('\x1b'), "ANSI in stdout: {so:?}");
        assert!(!out.stderr.contains(&0x1b), "ANSI in stderr");
    }
}

#[test]
fn width_sets_the_display_line_length() {
    let tmp = tempfile::tempdir().unwrap();
    let (a, b) = pair(tmp.path());
    let out = aw()
        .args(["align", "global"])
        .arg(&a)
        .arg(&b)
        .args(["--width", "10", "--bundle"])
        .arg(tmp.path().join("t.awb"))
        .output()
        .unwrap();
    let so = String::from_utf8(out.stdout).unwrap();
    let first = so.lines().find(|l| l.starts_with("seqA")).unwrap();
    let residues = first.split_whitespace().nth(2).unwrap();
    assert_eq!(residues.len(), 10, "{first}");
    // The bundle's plain pair file stays one line per row (width 0).
    let b = open_bundle(&tmp.path().join("t.awb"));
    let plain =
        String::from_utf8(b.read("alignment/pair-global-seqA-seqB.fasta").unwrap()).unwrap();
    assert!(plain.lines().any(|l| l.len() >= A.len()), "{plain}");
}

#[test]
fn quiet_suppresses_the_display_but_keeps_the_summary() {
    let tmp = tempfile::tempdir().unwrap();
    let (a, b) = pair(tmp.path());
    let out = aw()
        .args(["align", "global"])
        .arg(&a)
        .arg(&b)
        .arg("--quiet")
        .arg("--bundle")
        .arg(tmp.path().join("t.awb"))
        .output()
        .unwrap();
    let so = String::from_utf8(out.stdout).unwrap();
    assert!(!so.lines().any(|l| l.starts_with("seqA ")), "{so}");
    assert!(so.contains("score"), "{so}");
    // Warnings may still go to stderr; bars never do.
    assert!(
        !out.stderr.contains(&b'\r'),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
}

#[test]
fn align_all_writes_one_result_per_mode() {
    let tmp = tempfile::tempdir().unwrap();
    let (a, b) = pair(tmp.path());
    let out = tmp.path().join("all.awb");
    aw().args(["align", "all"])
        .arg(&a)
        .arg(&b)
        .args(["--tile", "16", "--no-inputs", "--quiet", "--bundle"])
        .arg(&out)
        .assert()
        .success();
    let bundle = open_bundle(&out);
    let m = bundle.manifest();
    let modes: Vec<&str> = m.runs.iter().map(|r| r.mode.as_str()).collect();
    assert_eq!(modes, ["global", "local", "semiglobal", "lcs"]);
    for r in &m.runs {
        assert!(bundle
            .file(&format!("alignment/{}.fasta", r.run_id))
            .is_some());
        assert_eq!(r.tile, 16);
    }
    assert!(bundle
        .files()
        .any(|f| f.starts_with("dp/") && f.ends_with(".awdp")));
    assert!(!bundle.files().any(|f| f.ends_with(".png")));
    assert!(!bundle.files().any(|f| f.starts_with("inputs/")));
    assert_eq!(m.inputs.len(), 2);
}

#[test]
fn no_playback_bundles_without_tiles() {
    let tmp = tempfile::tempdir().unwrap();
    let (a, b) = pair(tmp.path());
    let out = tmp.path().join("np.awb");
    aw().args(["align", "local"])
        .arg(&a)
        .arg(&b)
        .args(["--no-playback", "--png", "--quiet", "--kernel", "scalar"])
        .arg("--bundle")
        .arg(&out)
        .assert()
        .success();
    let bundle = open_bundle(&out);
    assert!(!bundle.files().any(|f| f.ends_with(".awdp")));
    assert!(bundle.files().any(|f| f.ends_with(".png")));
    assert_eq!(bundle.manifest().kernel, "scalar");
    // The user turned playback off: no warning about the missing tiles.
    assert!(!bundle
        .manifest()
        .warnings
        .iter()
        .any(|w| w.code == "dp_tiles_skipped_no_store"));
}

#[test]
fn bundle_and_outdir_are_both_written() {
    let tmp = tempfile::tempdir().unwrap();
    let (a, b) = pair(tmp.path());
    let out = tmp.path().join("t.awb");
    let d = tmp.path().join("o");
    aw().args(["align", "global"])
        .arg(&a)
        .arg(&b)
        .arg("--bundle")
        .arg(&out)
        .arg("--outdir")
        .arg(&d)
        .arg("--quiet")
        .assert()
        .success();
    open_bundle(&out);
    assert!(d.join("manifest.json").is_file());
    assert!(d.join("alignment/pair-global-seqA-seqB.fasta").is_file());
}

#[test]
fn default_output_is_a_timestamped_bundle_in_the_working_dir() {
    let tmp = tempfile::tempdir().unwrap();
    let (a, b) = pair(tmp.path());
    aw().args(["align", "global"])
        .arg(&a)
        .arg(&b)
        .arg("--quiet")
        .current_dir(tmp.path())
        .assert()
        .success();
    let names: Vec<String> = std::fs::read_dir(tmp.path())
        .unwrap()
        .map(|e| e.unwrap().file_name().into_string().unwrap())
        .filter(|n| n.ends_with(".awb"))
        .collect();
    assert_eq!(names.len(), 1, "{names:?}");
    let n = &names[0];
    // alignwave-20261222T101500Z.awb
    assert_eq!(n.len(), "alignwave-20261222T101500Z.awb".len(), "{n}");
    assert!(n.starts_with("alignwave-2") && n.ends_with("Z.awb"), "{n}");
    assert_eq!(&n[18..19], "T", "{n}");
}

#[test]
fn extra_records_are_ignored_with_a_manifest_warning() {
    let tmp = tempfile::tempdir().unwrap();
    let q = write(
        tmp.path(),
        "q.fa",
        &format!(">q1\n{A}\n>q2\n{B}\n>q3\n{A}\n"),
    );
    let (_, t) = pair(tmp.path());
    let out = tmp.path().join("t.awb");
    aw().args(["align", "global"])
        .arg(&q)
        .arg(&t)
        .arg("--bundle")
        .arg(&out)
        .assert()
        .success()
        .stderr(predicate::str::contains("q2").and(predicate::str::contains("q3")));
    let b = open_bundle(&out);
    let m = b.manifest();
    assert_eq!(m.runs.len(), 1);
    let w = m
        .warnings
        .iter()
        .find(|w| w.code == "ignored_records")
        .expect("ignored_records warning");
    assert!(
        w.message.contains("q2") && w.message.contains("q3"),
        "{}",
        w.message
    );
}

#[test]
fn pair_all_puts_every_pair_in_one_bundle() {
    let tmp = tempfile::tempdir().unwrap();
    let q = write(tmp.path(), "q.fa", &format!(">q1\n{A}\n>q2\n{B}\n"));
    let t = write(tmp.path(), "t.fa", &format!(">t1\n{B}\n>t2\n{A}\n"));
    let out = tmp.path().join("pa.awb");
    aw().args(["align", "global"])
        .arg(&q)
        .arg(&t)
        .args(["--pair-all", "--quiet", "--bundle"])
        .arg(&out)
        .assert()
        .success();
    let b = open_bundle(&out);
    let m = b.manifest();
    let mut ids: Vec<&str> = m.runs.iter().map(|r| r.run_id.as_str()).collect();
    assert_eq!(ids.len(), 4);
    ids.sort();
    ids.dedup();
    assert_eq!(ids.len(), 4, "run ids not distinct");
    assert!(!m.warnings.iter().any(|w| w.code == "ignored_records"));
}

#[test]
fn hits_and_anchor_options_are_passed_on() {
    let tmp = tempfile::tempdir().unwrap();
    let (a, b) = pair(tmp.path());
    let out = tmp.path().join("h.awb");
    aw().args(["align", "local"])
        .arg(&a)
        .arg(&b)
        .args([
            "--hits",
            "2",
            "--anchor",
            "off",
            "--alphabet",
            "dna",
            "--quiet",
        ])
        .args(["--gap-open", "-6", "--gap-extend", "-1.25", "--bundle"])
        .arg(&out)
        .assert()
        .success();
    let b = open_bundle(&out);
    let o = &b.manifest().options;
    assert_eq!(o["local_hits"], 2);
    assert_eq!(o["anchoring"], "off");
    assert_eq!(o["gap_open"], -6.0);
    assert_eq!(o["gap_extend"], -1.25);
}

#[test]
fn usage_errors_exit_2() {
    let tmp = tempfile::tempdir().unwrap();
    let (a, b) = pair(tmp.path());
    // Unknown mode, open less negative than extend, zero threads.
    let cases: [&[&str]; 3] = [
        &["align", "sideways"],
        &["align", "global", "--gap-open", "-1", "--gap-extend", "-2"],
        &["align", "global", "--threads", "0"],
    ];
    for c in cases {
        let mut cmd = aw();
        cmd.args(&c[..2]);
        if c[1] != "sideways" {
            cmd.arg(&a).arg(&b);
        }
        cmd.args(&c[2..])
            .arg("--quiet")
            .current_dir(tmp.path())
            .assert()
            .code(2);
    }
}

#[test]
fn threads_option_runs() {
    let tmp = tempfile::tempdir().unwrap();
    let f = write(
        tmp.path(),
        "m.fa",
        ">s1\nMKTAYIAKQRQISFVKSHFSRQLE\n>s2\nMKTAYIAKQRQISFVKSHFSRQ\n>s3\nMKSAYIAKQRQLSFVKSHFSRQLE\n",
    );
    let out = aw()
        .arg("msa")
        .arg(&f)
        .args(["--threads", "2", "--gap-open", "-10", "--gap-extend", "-1"])
        .args([
            "--tree",
            "nj",
            "--refine-rounds",
            "1",
            "--refine-iters",
            "2",
        ])
        .arg("--bundle")
        .arg(tmp.path().join("m.awb"))
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let so = String::from_utf8(out.stdout).unwrap();
    assert!(so.contains("s1") && so.contains("builder"), "{so}");
    let m = open_bundle(&tmp.path().join("m.awb")).manifest().clone();
    assert_eq!(m.options["tree"], "nj");
}

/// Ctrl-C (SIGINT) stops the server with exit 0.
#[cfg(unix)]
#[test]
fn serve_exits_cleanly_on_ctrl_c() {
    let mut s = spawn_server(&["serve".as_ref(), "--no-open".as_ref()]);
    assert_eq!(get(s.port, "/").status(), 200);
    let st = StdCommand::new("kill")
        .args(["-INT", &s.child.id().to_string()])
        .status()
        .unwrap();
    assert!(st.success());
    let code = s.child.wait().unwrap();
    assert_eq!(code.code(), Some(0), "{code:?}");
}

/// DNS rebinding: only `127.0.0.1:<port>` and `localhost:<port>` are served.
#[test]
fn serve_rejects_foreign_host_headers() {
    let tmp = tempfile::tempdir().unwrap();
    let (a, b) = pair(tmp.path());
    let out = tmp.path().join("h.awb");
    aw().args(["align", "global"])
        .arg(&a)
        .arg(&b)
        .arg("--bundle")
        .arg(&out)
        .arg("--quiet")
        .assert()
        .success();
    let s = spawn_server(&["serve".as_ref(), out.as_os_str(), "--no-open".as_ref()]);
    let p = s.port;
    for host in [
        String::new(), // no Host header at all
        "evil.example".to_string(),
        format!("evil.example:{p}"),
        "127.0.0.1".to_string(),
        format!("127.0.0.1:{}", p.wrapping_add(1)),
        format!("localhost.evil.example:{p}"),
    ] {
        for path in ["/", "/bundle.awb"] {
            let (st, h, body) = raw(p, "GET", path, &host);
            assert_eq!(st, 403, "{host} {path}");
            has_isolation(&h);
            assert!(!body.starts_with(b"PK"), "bundle bytes leaked to {host}");
        }
    }
    for host in [format!("127.0.0.1:{p}"), format!("localhost:{p}")] {
        let (st, h, body) = raw(p, "GET", "/bundle.awb", &host);
        assert_eq!(st, 200, "{host}");
        has_isolation(&h);
        assert_eq!(body, std::fs::read(&out).unwrap());
        assert_eq!(raw(p, "GET", "/", &host).0, 200, "{host}");
    }
}

#[test]
fn serve_404_405_and_head() {
    let s = spawn_server(&["serve".as_ref(), "--no-open".as_ref()]);
    let host = format!("127.0.0.1:{}", s.port);
    let (st, h, _) = raw(s.port, "GET", "/../Cargo.toml", &host);
    assert_eq!(st, 404);
    has_isolation(&h);
    let (st, h, _) = raw(s.port, "POST", "/", &host);
    assert_eq!(st, 405);
    has_isolation(&h);
    let (st, h, body) = raw(s.port, "HEAD", "/", &host);
    assert_eq!(st, 200);
    has_isolation(&h);
    assert!(
        h.iter().any(|l| l.starts_with("content-type: text/html")),
        "{h:?}"
    );
    assert!(body.is_empty(), "HEAD returned a body");
}

/// M1: a thread pool that cannot start is exit 1 with a message, not a
/// rayon panic (exit 101). `ulimit -u 1` leaves no room for any thread.
#[cfg(target_os = "linux")]
#[test]
fn thread_pool_that_cannot_start_is_a_clean_error() {
    let tmp = tempfile::tempdir().unwrap();
    let (a, b) = pair(tmp.path());
    let bin = assert_cmd::cargo::cargo_bin("alignwave");
    for extra in [&[][..], &["--threads", "4"][..]] {
        let out = std::process::Command::new("bash")
            .arg("-c")
            .arg(r#"ulimit -u 1 && exec "$0" "$@""#)
            .arg(&bin)
            .args(["align", "global"])
            .arg(&a)
            .arg(&b)
            .args(["--quiet", "--bundle"])
            .arg(tmp.path().join("t.awb"))
            .args(extra)
            .output()
            .unwrap();
        let err = String::from_utf8_lossy(&out.stderr);
        if out.status.code() == Some(0) {
            // Root or a runner without RLIMIT_NPROC enforcement: nothing
            // to check here.
            eprintln!("ulimit -u had no effect; skipped");
            return;
        }
        assert_eq!(out.status.code(), Some(1), "{extra:?}: {err}");
        assert!(err.starts_with("error: cannot start"), "{extra:?}: {err}");
        assert!(!err.contains("panicked"), "{err}");
    }
}
