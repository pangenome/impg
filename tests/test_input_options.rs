//! Options of the other input type are an error, not silently ignored.
use std::process::Command;

#[test]
fn options_of_the_other_input_type_are_rejected() {
    let dir = tempfile::tempdir().unwrap();
    std::fs::write(dir.path().join("s.1khash"), "").unwrap();
    let stderr = |command: &str, input: &str, option: &[&str]| {
        let out = Command::new(env!("CARGO_BIN_EXE_impg"))
            .current_dir(dir.path())
            .args(command.split(' '))
            .args(["-a", input])
            .args(option)
            .output()
            .unwrap();
        assert!(!out.status.success());
        String::from_utf8_lossy(&out.stderr).into_owned()
    };
    for command in [
        "query",
        "refine",
        "similarity",
        "depth",
        "partition -w 1000",
        "untangle -w 1000",
    ] {
        let err = stderr(command, "a.paf", &["--syng-padding", "120"]);
        assert!(
            err.contains("only for a SYNG index, but the input is alignments: --syng-padding"),
            "{command}: {err}"
        );
        let err = stderr(command, "s", &["--unidirectional"]);
        assert!(
            err.contains("but the input is a SYNG index: --unidirectional"),
            "{command}: {err}"
        );
    }
    let err = stderr("query", "s", &["--min-result-identity", "0.9"]);
    assert!(
        err.contains("but the input is a SYNG index: --min-result-identity"),
        "{err}"
    );
}
