use std::process::Command;

#[test]
fn cli_uses_scindere_name_and_exposes_required_commands() {
    let output = Command::new(env!("CARGO_BIN_EXE_scindere"))
        .arg("--help")
        .output()
        .expect("run Scindere help");
    assert!(output.status.success());
    let help = String::from_utf8(output.stdout).unwrap();
    assert!(help.contains("scindere"));
    assert!(help.contains("run"));
    assert!(help.contains("write-output"));
}

#[test]
fn cli_reports_development_version() {
    let output = Command::new(env!("CARGO_BIN_EXE_scindere"))
        .arg("--version")
        .output()
        .expect("run Scindere version");
    assert!(output.status.success());
    assert_eq!(
        String::from_utf8(output.stdout).unwrap().trim(),
        concat!("scindere ", env!("CARGO_PKG_VERSION"))
    );
}

#[test]
fn cli_exposes_runbd_and_inspect_commands() {
    let binary = env!("CARGO_BIN_EXE_scindere");
    let help_of = |command: &str| {
        let output = Command::new(binary)
            .arg(command)
            .arg("--help")
            .output()
            .unwrap_or_else(|e| panic!("run {command} help: {e}"));
        assert!(output.status.success(), "{command} help failed");
        String::from_utf8(output.stdout).unwrap()
    };
    // `runbd` accepts the GTF both positionally and as a flag.
    let bd_help = help_of("runbd");
    assert!(bd_help.contains("--gtf"), "runbd help lacks --gtf");
    // `inspect` inspects a BAM without counting it.
    let inspect_help = help_of("inspect");
    assert!(
        inspect_help.contains("BAM file to inspect") || inspect_help.contains("bamfile"),
        "inspect help lacks the BAM input"
    );
    // The generic `run` command accepts both the existing and the documented tag
    // flag spellings; aliases do not appear in `--help`, so prove them by parsing.
    // Run in a temp cwd because the sorter writes its lock next to the input.
    for tags in [["--cb-tag", "CB"], ["--cell-tag", "CB"]] {
        let scratch = tempfile::tempdir().unwrap();
        let output = Command::new(binary)
            .current_dir(scratch.path())
            .args(["run", "nonexistent.bam", "nonexistent.gtf"])
            .args(tags)
            .args(["--ub-tag", "UB"])
            .output()
            .unwrap();
        let stderr = String::from_utf8(output.stderr).unwrap();
        assert!(
            !stderr.contains("unexpected argument"),
            "{tags:?} was not accepted: {stderr}"
        );
    }
}

#[cfg(not(feature = "bam"))]
#[test]
fn inspect_reports_bam_feature_requirement_when_disabled() {
    let output = Command::new(env!("CARGO_BIN_EXE_scindere"))
        .args(["inspect", "input.bam"])
        .output()
        .expect("run inspect without BAM support");
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr)
        .contains("BAM support required. Recompile with: cargo build --features bam"));
}
