//! `alignwave serve`: the web app on 127.0.0.1 with cross-origin isolation.
//!
//! Routes (GET and HEAD): `/` and `/index.html` give the embedded page,
//! `/bundle.awb` the bundle (404 without one); anything else is 404, other
//! methods 405. A request whose `Host` header is not exactly
//! `127.0.0.1:<port>` or `localhost:<port>` gets 403 (against DNS
//! rebinding: a page on another name resolving to 127.0.0.1 must not read
//! `/bundle.awb`, which holds the input sequences). Each request is
//! answered on its own thread, so a large download blocks neither other
//! requests nor Ctrl-C. Every response, 403/404/405 included, carries
//! `Cross-Origin-Opener-Policy:
//! same-origin`, `Cross-Origin-Embedder-Policy: require-corp` and
//! `Cross-Origin-Resource-Policy: same-origin` (spec §9: worker pools need
//! SharedArrayBuffer, which needs isolation). Ctrl-C stops the server and
//! exits 0.

use std::io::Cursor;
use std::path::Path;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::Arc;

use alignwave_core::bundle::Bundle;
use tiny_http::{Header, Method, Request, Response, Server, StatusCode};

use crate::args::ServerArgs;
use crate::common::{CliError, CliResult, VIEWER_HTML};

/// Bytes shared between responses without copying.
#[derive(Clone)]
struct Shared(Arc<Vec<u8>>);

impl AsRef<[u8]> for Shared {
    fn as_ref(&self) -> &[u8] {
        &self.0
    }
}

fn header(name: &str, value: &str) -> Header {
    Header::from_bytes(name.as_bytes(), value.as_bytes()).expect("valid header")
}

fn respond(req: Request, status: u16, ctype: &str, body: Shared) {
    let len = body.0.len();
    let headers = vec![
        header("Content-Type", ctype),
        header("Cross-Origin-Opener-Policy", "same-origin"),
        header("Cross-Origin-Embedder-Policy", "require-corp"),
        header("Cross-Origin-Resource-Policy", "same-origin"),
        header("Cache-Control", "no-store"),
        header("X-Content-Type-Options", "nosniff"),
    ];
    let head = *req.method() == Method::Head;
    let resp = Response::new(
        StatusCode(status),
        headers,
        Cursor::new(if head {
            Shared(Arc::new(Vec::new()))
        } else {
            body
        }),
        Some(len),
        None,
    )
    // Always Content-Length, never chunked: the browser can show download
    // progress of a large bundle.
    .with_chunked_threshold(usize::MAX);
    // A client that went away is not an error of the server.
    let _ = req.respond(resp);
}

fn text(s: &str) -> Shared {
    Shared(Arc::new(s.as_bytes().to_vec()))
}

/// `recv` errors in a row after which the server gives up (exit 1)
/// instead of spinning.
const MAX_CONSECUTIVE_ERRORS: u32 = 100;

/// Whether `req`'s `Host` header is one of `allowed` (exact match).
fn host_ok(req: &Request, allowed: &[String]) -> bool {
    req.headers()
        .iter()
        .find(|h| h.field.equiv("Host"))
        .is_some_and(|h| allowed.iter().any(|a| h.value.as_str() == a))
}

fn handle(req: Request, page: &Shared, bundle: Option<&Shared>, allowed: &[String]) {
    const PLAIN: &str = "text/plain; charset=utf-8";
    if !host_ok(&req, allowed) {
        return respond(req, 403, PLAIN, text("forbidden host\n"));
    }
    if !matches!(req.method(), Method::Get | Method::Head) {
        return respond(req, 405, PLAIN, text("method not allowed\n"));
    }
    let path = req
        .url()
        .split(['?', '#'])
        .next()
        .unwrap_or("/")
        .to_string();
    match (path.as_str(), bundle) {
        ("/" | "/index.html", _) => respond(req, 200, "text/html; charset=utf-8", page.clone()),
        ("/bundle.awb", Some(b)) => respond(req, 200, "application/zip", b.clone()),
        _ => respond(req, 404, PLAIN, text("not found\n")),
    }
}

/// Serve until Ctrl-C. `bundle`, when given, must open as a bundle.
pub fn run(bundle: Option<&Path>, server: &ServerArgs) -> CliResult<()> {
    let bundle_bytes = match bundle {
        None => None,
        Some(p) => {
            let name = p.display();
            let bytes = std::fs::read(p)
                .map_err(|e| CliError::Runtime(format!("cannot read '{name}': {e}")))?;
            Bundle::open(&bytes).map_err(|e| {
                CliError::Runtime(format!("'{name}' is not a readable bundle: {e}"))
            })?;
            Some(Shared(Arc::new(bytes)))
        }
    };
    let page = Shared(Arc::new(VIEWER_HTML.to_vec()));

    let srv = Server::http(("127.0.0.1", server.port)).map_err(|e| {
        CliError::Runtime(format!("cannot listen on 127.0.0.1:{}: {e}", server.port))
    })?;
    let srv = Arc::new(srv);
    let port = srv
        .server_addr()
        .to_ip()
        .map(|a| a.port())
        .ok_or_else(|| CliError::Runtime("server has no IP address".into()))?;
    let url = format!("http://127.0.0.1:{port}/");

    let stop = Arc::new(AtomicBool::new(false));
    {
        let (srv, stop) = (srv.clone(), stop.clone());
        if let Err(e) = ctrlc::set_handler(move || {
            stop.store(true, Ordering::SeqCst);
            srv.unblock();
        }) {
            eprintln!("warning: Ctrl-C handler not installed: {e}");
        }
    }

    eprintln!("listening on {url}");
    if bundle_bytes.is_some() {
        eprintln!("bundle at {url}bundle.awb");
    }
    if !server.no_open {
        if let Err(e) = open::that_detached(&url) {
            eprintln!("warning: could not open a browser ({e}); open {url} yourself");
        }
    }

    let allowed = [format!("127.0.0.1:{port}"), format!("localhost:{port}")];
    let mut errors = 0u32;
    loop {
        let req = match srv.recv() {
            Ok(r) => {
                errors = 0;
                r
            }
            Err(_) if stop.load(Ordering::SeqCst) => break,
            Err(e) => {
                errors += 1;
                eprintln!("warning: {e}");
                if errors >= MAX_CONSECUTIVE_ERRORS {
                    return Err(CliError::Runtime(format!(
                        "server stopped after {errors} consecutive errors (last: {e})"
                    )));
                }
                continue;
            }
        };
        let (page, bundle_bytes, allowed) = (page.clone(), bundle_bytes.clone(), allowed.clone());
        std::thread::spawn(move || handle(req, &page, bundle_bytes.as_ref(), &allowed));
    }
    eprintln!("stopped");
    Ok(())
}
