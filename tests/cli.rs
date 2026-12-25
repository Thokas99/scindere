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

#[test]
fn h5ad_is_the_only_output() {
    let help_or_error = |args: &[&str]| {
        let scratch = tempfile::tempdir().unwrap();
        let output = Command::new(env!("CARGO_BIN_EXE_scindere"))
            .current_dir(scratch.path())
            .args(args)
            .output()
            .unwrap();
        assert!(!output.status.success(), "{args:?} succeeded");
        String::from_utf8(output.stderr).unwrap()
    };
    for command in ["run", "run10x", "runbd", "write-output"] {
        for flag in ["--output-format", "--dtype"] {
            let stderr = help_or_error(&[command, flag, "x"]);
            assert!(
                stderr.contains("unexpected argument"),
                "{command}: {stderr}"
            );
        }
    }
    #[cfg(feature = "bam")]
    for args in [
        &["run", "a.bam", "g.gtf", "--output", "out.loom"][..],
        &["run10x", "sample", "g.gtf", "--output", "out.loom"],
        &["runbd", "a.bam", "g.gtf", "--output", "out.loom"],
    ] {
        let stderr = help_or_error(args);
        assert!(stderr.contains("must end in .h5ad"), "{args:?}: {stderr}");
    }
}

#[cfg(feature = "bam")]
#[test]
fn runbd_accepts_bare_bam_paths_in_the_working_directory() {
    use noodles_sam::alignment::io::Write;

    let dir = tempfile::tempdir().unwrap();
    let sam = concat!(
        "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\n",
        "later\t0\tchr1\t150\t255\t20M\t*\t0\t0\t*\t*\tCB:i:2\tMA:Z:AAAA\tCN:Z:T\tNH:i:1\n",
        "earlier\t0\tchr1\t120\t255\t20M\t*\t0\t0\t*\t*\tCB:i:1\tMA:Z:AAAA\tCN:Z:T\tNH:i:1\n",
    );
    let mut reader = noodles_sam::io::Reader::new(sam.as_bytes());
    let header = reader.read_header().unwrap();
    let mut writer = noodles_bam::io::Writer::new(
        std::fs::File::create(dir.path().join("sample_Bioproduct.bam")).unwrap(),
    );
    writer.write_header(&header).unwrap();
    for record in reader.record_bufs(&header) {
        writer
            .write_alignment_record(&header, &record.unwrap())
            .unwrap();
    }
    writer.try_finish().unwrap();
    drop(writer);
    std::fs::write(
        dir.path().join("genes.gtf"),
        "chr1\ttest\texon\t100\t199\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"Gene1\"; exon_number \"1\";\n",
    )
    .unwrap();

    let args = [
        "runbd",
        "sample_Bioproduct.bam",
        "--gtf",
        "genes.gtf",
        "--min-molecules",
        "0",
    ];
    for name in ["first.h5ad", "second.h5ad"] {
        let output = Command::new(env!("CARGO_BIN_EXE_scindere"))
            .current_dir(dir.path())
            .args(args)
            .args(["--output", name])
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{name}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        let h5ad = hdf5::File::open(dir.path().join(name)).unwrap();
        assert_eq!(
            h5ad.group("obs").unwrap().dataset("_index").unwrap().size(),
            2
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

#[test]
fn dropest_and_smartseq2_subcommands_are_gone() {
    for command in ["run-dropest", "dropest-bc-correct", "run-smartseq2"] {
        let output = Command::new(env!("CARGO_BIN_EXE_scindere"))
            .args([command, "--help"])
            .output()
            .unwrap();
        let stderr = String::from_utf8(output.stderr).unwrap();
        assert!(
            stderr.contains("unrecognized subcommand"),
            "{command}: {stderr}"
        );
    }
}
