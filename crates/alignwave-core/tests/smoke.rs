use alignwave_core::{NoProgress, ProgressEvent, ProgressSink};

#[test]
fn version_matches_package() {
    assert_eq!(alignwave_core::VERSION, env!("CARGO_PKG_VERSION"));
}

#[test]
fn no_progress_accepts_events() {
    let sink = NoProgress;
    sink.event(ProgressEvent::StageStart {
        id: "s".into(),
        label: "stage".into(),
        total: 10,
    });
    sink.event(ProgressEvent::Advance {
        id: "s".into(),
        n: 10,
    });
    sink.event(ProgressEvent::StageEnd { id: "s".into() });
}
