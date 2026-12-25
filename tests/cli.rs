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
// The second exon exists because the last feature of a strand is never matched.
const GTF: &str = concat!(
    "chr1\ttest\texon\t100\t199\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; exon_number \"1\";\n",
    "chr1\ttest\texon\t300\t399\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; exon_number \"2\";\n",
);

/// Writes `name` as a BAM of BD-style exon reads, one per cell label 1 and 2,
/// plus `genes.gtf`.
#[cfg(feature = "bam")]
fn write_inputs(dir: &std::path::Path, name: &str) {
    write_bam(
        &dir.join(name),
        concat!(
            "later\t0\tchr1\t150\t255\t20M\t*\t0\t0\t*\t*\tCB:i:2\tMA:Z:AAAA\tCN:Z:T\tNH:i:1\n",
            "earlier\t0\tchr1\t120\t255\t20M\t*\t0\t0\t*\t*\tCB:i:1\tMA:Z:AAAA\tCN:Z:T\tNH:i:1\n",
        ),
    );
    std::fs::write(dir.join("genes.gtf"), GTF).unwrap();
}

#[cfg(feature = "bam")]
fn write_bam(path: &std::path::Path, records: &str) {
    use noodles_sam::alignment::io::Write;

    let sam = format!("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\n{records}");
    let mut reader = noodles_sam::io::Reader::new(sam.as_bytes());
    let header = reader.read_header().unwrap();
    let mut writer = noodles_bam::io::Writer::new(std::fs::File::create(path).unwrap());
    writer.write_header(&header).unwrap();
    for record in reader.record_bufs(&header) {
        writer
            .write_alignment_record(&header, &record.unwrap())
            .unwrap();
    }
    writer.try_finish().unwrap();
}

/// A single-exon-strand read for `-c` runs: one molecule, UMI `AAAA`.
#[cfg(feature = "bam")]
fn read_at(position: u32, cigar: &str) -> String {
    format!("r\t0\tchr1\t{position}\t255\t{cigar}\t*\t0\t0\t*\t*\tMA:Z:AAAA\tNH:i:1\n")
}

/// Runs `-c` over `bams` and returns one layer's total from the diagnostics.
#[cfg(feature = "bam")]
fn layer_total(dir: &std::path::Path, bams: &[&str], logic: &str, layer: &str) -> u64 {
    let out = tempfile::tempdir_in(dir).unwrap();
    let h5ad = out.path().join("out.h5ad");
    let mut args = vec!["run", "-c"];
    args.extend(bams);
    args.extend([
        "genes.gtf",
        "--ub-tag",
        "MA",
        "--min-molecules",
        "0",
        "-l",
        logic,
        "--output",
        h5ad.to_str().unwrap(),
    ]);
    succeeds(dir, &args);
    let report = std::fs::read_to_string(out.path().join("out.diagnostics.json")).unwrap();
    let key = format!("\"{layer}\": ");
    let totals = &report[report.find("\"matrix_count_totals\"").unwrap()..];
    let value = &totals[totals.find(&key).unwrap() + key.len()..];
    value[..value.find(|c: char| !c.is_ascii_digit()).unwrap()]
        .parse()
        .unwrap()
}

#[cfg(feature = "bam")]
#[test]
fn intron_validation_does_not_depend_on_bam_order() {
    let dir = tempfile::tempdir().unwrap();
    let gtf: String = [(100, 199, 1), (300, 399, 2), (500, 599, 3)]
        .iter()
        .map(|(start, end, n)| {
            format!("chr1\ttest\texon\t{start}\t{end}\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; exon_number \"{n}\";\n")
        })
        .collect();
    std::fs::write(dir.path().join("genes.gtf"), gtf).unwrap();
    write_bam(&dir.path().join("late.bam"), &read_at(450, "20M"));
    // Spans the first exon-intron boundary, which validates that intron.
    write_bam(&dir.path().join("span.bam"), &read_at(190, "20M"));
    let total = |bams: &[&str]| layer_total(dir.path(), bams, "ValidatedIntrons10X", "unspliced");
    let forward = total(&["span.bam", "late.bam"]);
    assert!(forward > 0);
    assert_eq!(total(&["late.bam", "span.bam"]), forward);
}

#[cfg(feature = "bam")]
#[test]
fn sequence_match_and_mismatch_cigars_count_like_m() {
    let dir = tempfile::tempdir().unwrap();
    std::fs::write(dir.path().join("genes.gtf"), GTF).unwrap();
    // No single run is longer than the 5 bp flank: only joined runs can map.
    write_bam(&dir.path().join("eqx.bam"), &read_at(120, "4=1X4=1X4=1X4="));
    assert_eq!(
        layer_total(dir.path(), &["eqx.bam"], "Default", "spliced"),
        1
    );
}

/// A BD MEX archive holding only the stored `barcodes.tsv` local entry.
#[cfg(feature = "bam")]
fn write_mex_zip(dir: &std::path::Path, barcodes: &str) {
    let mut zip = b"PK\x03\x04".to_vec();
    zip.resize(18, 0);
    zip.extend((barcodes.len() as u32).to_le_bytes());
    zip.extend((barcodes.len() as u32).to_le_bytes());
    zip.extend(12u16.to_le_bytes());
    zip.extend(0u16.to_le_bytes());
    zip.extend(b"barcodes.tsv");
    zip.extend(barcodes.bytes());
    std::fs::write(dir.join("sample_RSEC_MolsPerCell_MEX.zip"), zip).unwrap();
}

#[cfg(feature = "bam")]
fn scindere(dir: &std::path::Path, args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_scindere"))
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap()
}

#[cfg(feature = "bam")]
fn succeeds(dir: &std::path::Path, args: &[&str]) -> String {
    let output = scindere(dir, args);
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    assert!(output.status.success(), "{args:?}: {stderr}");
    stderr
}

#[cfg(feature = "bam")]
fn fails(dir: &std::path::Path, args: &[&str]) -> String {
    let output = scindere(dir, args);
    assert!(!output.status.success(), "{args:?} succeeded");
    String::from_utf8_lossy(&output.stderr).into_owned()
}

#[cfg(feature = "bam")]
fn cells(h5ad: std::path::PathBuf) -> usize {
    let file = hdf5::File::open(h5ad).unwrap();
    file.group("obs").unwrap().dataset("_index").unwrap().size()
}

#[cfg(feature = "bam")]
#[test]
fn runbd_accepts_bare_bam_paths_in_the_working_directory() {
    let dir = tempfile::tempdir().unwrap();
    write_inputs(dir.path(), "sample_Bioproduct.bam");
    for name in ["first.h5ad", "second.h5ad"] {
        succeeds(
            dir.path(),
            &[
                "runbd",
                "sample_Bioproduct.bam",
                "--gtf",
                "genes.gtf",
                "--min-molecules",
                "0",
                "--output",
                name,
            ],
        );
        assert_eq!(cells(dir.path().join(name)), 2);
    }
}

#[cfg(feature = "bam")]
#[test]
fn a_gtf_that_yields_no_genes_is_an_error() {
    use std::io::Write;

    let dir = tempfile::tempdir().unwrap();
    write_inputs(dir.path(), "a.bam");
    let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    gz.write_all(GTF.as_bytes()).unwrap();
    std::fs::write(dir.path().join("genes.gtf.gz"), gz.finish().unwrap()).unwrap();
    std::fs::write(dir.path().join("wrong.gtf"), "not a gtf\n").unwrap();
    for gtf in ["genes.gtf.gz", "wrong.gtf"] {
        let stderr = fails(
            dir.path(),
            &["run", "a.bam", gtf, "--ub-tag", "MA", "-e", gtf],
        );
        assert!(stderr.contains("gunzip"), "{gtf}: {stderr}");
    }
    let stderr = fails(
        dir.path(),
        &[
            "run",
            "a.bam",
            "genes.gtf",
            "--ub-tag",
            "MA",
            "-m",
            "genes.gtf.gz",
        ],
    );
    assert!(stderr.contains("gunzip"), "mask: {stderr}");
}

#[cfg(feature = "bam")]
#[test]
fn runbd_finds_the_whitelist_beside_a_bare_bam_name() {
    let dir = tempfile::tempdir().unwrap();
    write_inputs(dir.path(), "sample_Bioproduct.bam");
    write_mex_zip(dir.path(), "1\n");
    for bam in ["sample_Bioproduct.bam", "./sample_Bioproduct.bam"] {
        succeeds(
            dir.path(),
            &["runbd", bam, "genes.gtf", "--output", "out.h5ad"],
        );
        assert_eq!(cells(dir.path().join("out.h5ad")), 1, "{bam}");
        std::fs::remove_file(dir.path().join("out.h5ad")).unwrap();
        std::fs::remove_dir_all(dir.path().join("out.counts")).unwrap();
    }
    std::fs::write(dir.path().join("sample_RSEC_MolsPerCell_MEX.zip"), "junk").unwrap();
    let stderr = fails(dir.path(), &["runbd", "sample_Bioproduct.bam", "genes.gtf"]);
    assert!(stderr.contains("MEX.zip"), "{stderr}");
}

#[cfg(feature = "bam")]
#[test]
fn run10x_and_runbd_resume_from_their_checkpoint() {
    let dir = tempfile::tempdir().unwrap();
    write_inputs(dir.path(), "sample_Bioproduct.bam");
    write_mex_zip(dir.path(), "1\n");
    let outs = dir.path().join("cr/outs");
    std::fs::create_dir_all(outs.join("filtered_gene_bc_matrices/g")).unwrap();
    std::fs::write(outs.join("filtered_gene_bc_matrices/g/barcodes.tsv"), "1\n").unwrap();
    write_inputs(&outs, "possorted_genome_bam.bam");
    let xf = |command: &str| -> Vec<String> {
        match command {
            "runbd" => vec!["runbd".into(), "sample_Bioproduct.bam".into()],
            _ => vec!["run10x".into(), "cr".into()],
        }
    };
    for command in ["runbd", "run10x"] {
        let mut args = xf(command);
        args.extend(["genes.gtf", "--output"].map(String::from));
        args.push(format!("{command}.h5ad"));
        if command == "run10x" {
            // The fixture carries BD-style integer barcodes and `MA` UMIs.
            args.extend(["--cb-tag", "CB", "--ub-tag", "MA"].map(String::from));
        }
        let args: Vec<&str> = args.iter().map(String::as_str).collect();
        succeeds(dir.path(), &args);
        std::fs::remove_file(dir.path().join(format!("{command}.h5ad"))).unwrap();
        let checkpoint = format!("{command}.counts");
        let telemetry = format!("{command}.jsonl");
        let mut resume = args.clone();
        resume.extend([
            "--resume-from",
            &checkpoint,
            "--telemetry-jsonl",
            &telemetry,
        ]);
        succeeds(dir.path(), &resume);
        assert!(dir.path().join(format!("{command}.h5ad")).exists());
        assert!(dir.path().join(&telemetry).exists(), "{command}");
    }
}

#[cfg(feature = "bam")]
#[test]
fn several_bams_that_would_share_cell_ids_are_refused() {
    let dir = tempfile::tempdir().unwrap();
    std::fs::create_dir(dir.path().join("other")).unwrap();
    for name in ["a.bam", "b.bam", "other/a.bam"] {
        write_inputs(dir.path(), name);
    }
    let stderr = fails(
        dir.path(),
        &["run", "a.bam", "b.bam", "genes.gtf", "--ub-tag", "MA"],
    );
    assert!(stderr.contains("samtools merge"), "{stderr}");
    let stderr = fails(
        dir.path(),
        &[
            "run",
            "-c",
            "a.bam",
            "other/a.bam",
            "genes.gtf",
            "--ub-tag",
            "MA",
        ],
    );
    assert!(stderr.contains("same file name"), "{stderr}");
}

#[cfg(feature = "bam")]
#[test]
fn write_output_accepts_a_bare_checkpoint_name() {
    let dir = tempfile::tempdir().unwrap();
    write_inputs(dir.path(), "a.bam");
    succeeds(
        dir.path(),
        &[
            "run",
            "a.bam",
            "genes.gtf",
            "--ub-tag",
            "MA",
            "--output",
            "s.h5ad",
        ],
    );
    succeeds(dir.path(), &["write-output", "s.counts"]);
}

#[cfg(feature = "bam")]
#[test]
fn options_without_effect_are_rejected_and_output_names_the_file() {
    let dir = tempfile::tempdir().unwrap();
    for command in ["run", "run10x"] {
        for flag in ["--metadatatable", "--dump"] {
            let stderr = fails(dir.path(), &[command, "x", "g.gtf", flag, "1"]);
            assert!(stderr.contains("unexpected argument"), "{stderr}");
        }
    }
    let stderr = fails(
        dir.path(),
        &["run10x", "x", "g.gtf", "--min-molecules", "0"],
    );
    assert!(stderr.contains("has no effect"), "{stderr}");

    write_inputs(dir.path(), "sample_Bioproduct.bam");
    succeeds(
        dir.path(),
        &[
            "runbd",
            "sample_Bioproduct.bam",
            "genes.gtf",
            "--output",
            "x.h5ad",
            "-e",
            "S1",
        ],
    );
    assert!(dir.path().join("x.h5ad").exists());
}

#[cfg(feature = "bam")]
#[test]
fn counted_molecules_are_not_reported_as_trashed() {
    let dir = tempfile::tempdir().unwrap();
    write_inputs(dir.path(), "a.bam");
    let stderr = succeeds(
        dir.path(),
        &[
            "run",
            "a.bam",
            "genes.gtf",
            "--cb-tag",
            "CB",
            "--ub-tag",
            "MA",
            "--cb-is-integer",
            "--min-molecules",
            "0",
            "-l",
            "Intermediate10X",
            "--output",
            "out.h5ad",
        ],
    );
    let report = std::fs::read_to_string(dir.path().join("out.diagnostics.json")).unwrap();
    assert!(report.contains("\"spliced\": 2"), "{report}");
    assert!(!stderr.contains("trashed"), "{stderr}");
}

#[cfg(feature = "bam")]
#[test]
fn a_truncated_or_corrupt_bam_is_an_error() {
    let dir = tempfile::tempdir().unwrap();
    write_inputs(dir.path(), "a.bam");
    let good = std::fs::read(dir.path().join("a.bam")).unwrap();
    let eof = &good[good.len() - 28..];
    let mut data = &good[..];
    while let Some(rest) = data.strip_suffix(eof) {
        data = rest; // noodles' single-threaded writer can append the block twice
    }
    let args = [
        "run",
        "-c",
        "-U",
        "a.bam",
        "genes.gtf",
        "-e",
        "s",
        "-o",
        "out",
    ];
    // Cut between two blocks: every record left still reads.
    std::fs::write(dir.path().join("a.bam"), data).unwrap();
    assert!(fails(dir.path(), &args).contains("no end-of-file block"));
    // A block the file thread cannot read, in front of an intact EOF block.
    std::fs::write(dir.path().join("a.bam"), [data, &[0xff; 40], eof].concat()).unwrap();
    assert!(fails(dir.path(), &args).contains("BAM read error"));
    assert!(!dir.path().join("out/s.h5ad").exists());
}

#[cfg(feature = "bam")]
#[test]
fn a_misspelled_logic_is_a_usage_error_not_a_panic() {
    let dir = tempfile::tempdir().unwrap();
    for command in ["run", "run10x", "runbd"] {
        let stderr = fails(dir.path(), &[command, "x", "g.gtf", "--logic", "Permisive"]);
        assert!(stderr.contains("possible values"), "{command}: {stderr}");
    }
}

#[cfg(feature = "bam")]
#[test]
fn umi_extension_help_lists_only_accepted_values() {
    let dir = tempfile::tempdir().unwrap();
    let help = scindere(dir.path(), &["run", "--help"]).stdout;
    let help = String::from_utf8(help).unwrap();
    assert!(help.contains("`<N>bp`"), "{help}");
    assert!(!help.contains("Cluster"), "{help}");
}

#[cfg(feature = "bam")]
#[test]
fn a_foreign_sorted_bam_does_not_suggest_write_output() {
    let dir = tempfile::tempdir().unwrap();
    write_inputs(dir.path(), "a.bam");
    std::fs::write(dir.path().join("cellsorted_a.bam"), "junk").unwrap();
    let stderr = fails(dir.path(), &["run", "a.bam", "genes.gtf", "--ub-tag", "MA"]);
    assert!(stderr.contains("Move it aside and rerun"), "{stderr}");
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
