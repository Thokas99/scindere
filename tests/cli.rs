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
fn layer_total(
    dir: &std::path::Path,
    bams: &[&str],
    logic: &str,
    layer: &str,
    extra: &[&str],
) -> u64 {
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
    args.extend(extra);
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
    let total =
        |bams: &[&str]| layer_total(dir.path(), bams, "ValidatedIntrons10X", "unspliced", &[]);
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
        layer_total(dir.path(), &["eqx.bam"], "Default", "spliced", &[]),
        1
    );
}

#[cfg(feature = "bam")]
#[test]
fn a_junction_read_cannot_support_a_transcript_that_reads_it_as_intron() {
    let dir = tempfile::tempdir().unwrap();
    // T2 has an intron (61-203) where T1 has its first exon.
    let gtf: String = [
        ("T1", 100, 199, 1),
        ("T1", 300, 399, 2),
        ("T2", 50, 60, 1),
        ("T2", 204, 240, 2),
        ("T2", 300, 399, 3),
    ]
    .iter()
    .map(|(t, start, end, n)| {
        format!("chr1\ttest\texon\t{start}\t{end}\t.\t+\t.\tgene_id \"G1\"; transcript_id \"{t}\"; exon_number \"{n}\";\n")
    })
    .collect();
    std::fs::write(dir.path().join("genes.gtf"), gtf).unwrap();
    std::fs::write(
        dir.path().join("mask.gtf"),
        "chr1\ttest\texon\t800\t900\t.\t+\t.\tgene_id \"R\";\n",
    )
    .unwrap();
    // RPL36-like: the first block ends 4 bp before T2's intron does.
    write_bam(&dir.path().join("rpl36.bam"), &read_at(180, "20M100N20M"));
    write_bam(&dir.path().join("plain.bam"), &read_at(120, "20M"));
    // Unannotated acceptor inside T1's intron: no transcript is left.
    write_bam(&dir.path().join("novel.bam"), &read_at(180, "20M80N20M"));
    let layers = |bam: &str, logic: &str, extra: &[&str]| {
        ["spliced", "unspliced", "ambiguous"]
            .map(|layer| layer_total(dir.path(), &[bam], logic, layer, extra))
    };
    for logic in [
        "Default",
        "Intermediate10X",
        "ValidatedIntrons10X",
        "Stricter10X",
        "ObservedSpanning10X",
        "Discordant10X",
        "SmartSeq2",
    ] {
        assert_eq!(layers("rpl36.bam", logic, &[]), [1, 0, 0], "{logic}");
        assert_eq!(layers("novel.bam", logic, &[]), [0, 0, 0], "{logic}");
    }
    assert_eq!(
        layers("rpl36.bam", "Default", &["-m", "mask.gtf"]),
        [1, 0, 0]
    );
    // Unspliced reads are untouched: exon in T1, intron in T2.
    assert_eq!(layers("plain.bam", "Default", &[]), [0, 0, 1]);
    write_bam(
        &dir.path().join("reverse.bam"),
        &read_at(180, "20M100N20M").replacen("\t0\t", "\t16\t", 1),
    );
    assert_eq!(
        layers("reverse.bam", "Default", &["--five-prime"]),
        [1, 0, 0]
    );
}

#[cfg(feature = "bam")]
#[test]
fn a_transcript_does_not_win_by_splitting_a_read_into_more_hits() {
    let dir = tempfile::tempdir().unwrap();
    // T1 is exonic where T2 has an exon edge; T3 starts where T1's second exon does.
    let gtf: String = [
        ("T1", 100, 199, 1),
        ("T1", 300, 399, 2),
        ("T2", 100, 160, 1),
        ("T2", 240, 260, 2),
        ("T3", 300, 450, 1),
    ]
    .iter()
    .map(|(t, start, end, n)| {
        format!("chr1\ttest\texon\t{start}\t{end}\t.\t+\t.\tgene_id \"G1\"; transcript_id \"{t}\"; exon_number \"{n}\";\n")
    })
    .collect();
    std::fs::write(dir.path().join("genes.gtf"), gtf).unwrap();
    let crossing = read_at(140, "41M"); // exonic in T1, over T2's exon edge
    let bam = |name: &str, reads: String| write_bam(&dir.path().join(name), &reads);
    bam("exonic.bam", crossing.clone());
    // These two used to leave no transcript common to both reads.
    bam(
        "junction.bam",
        crossing.clone() + &read_at(180, "20M100N20M"),
    );
    bam("emptied.bam", crossing + &read_at(320, "20M"));
    bam("spanning.bam", read_at(280, "41M")); // T1's intron into its exon
    for logic in [
        "Default",
        "Intermediate10X",
        "ValidatedIntrons10X",
        "Stricter10X",
        "ObservedSpanning10X",
        "Discordant10X",
        "SmartSeq2",
    ] {
        let layer = |bam: &str, layer: &str| layer_total(dir.path(), &[bam], logic, layer, &[]);
        for name in ["exonic.bam", "junction.bam", "emptied.bam"] {
            assert_eq!(layer(name, "spliced"), 1, "{logic} {name}");
        }
        let spanning = if logic == "SmartSeq2" {
            "spanning"
        } else {
            "unspliced"
        };
        assert_eq!(layer("spanning.bam", spanning), 1, "{logic}");
    }
}

#[cfg(feature = "bam")]
#[test]
fn five_prime_flips_every_read_but_the_first_mate() {
    let dir = tempfile::tempdir().unwrap();
    std::fs::write(dir.path().join("genes.gtf"), GTF).unwrap();
    let five = ["--five-prime"];
    let flagged = |position, cigar, flag: u16| {
        read_at(position, cigar).replacen("\t0\t", &format!("\t{flag}\t"), 1)
    };
    // flag, default count, 5' count on a `+` gene
    for (flag, three, fifth) in [
        (0, 1, 0),   // unpaired
        (16, 0, 1),  // unpaired, reverse
        (99, 1, 1),  // first mate, forward
        (83, 0, 0),  // first mate, reverse
        (163, 1, 0), // second mate, forward
        (147, 0, 1), // second mate, reverse
    ] {
        write_bam(&dir.path().join("r.bam"), &flagged(120, "30M", flag));
        let spliced =
            |extra: &[&str]| layer_total(dir.path(), &["r.bam"], "Default", "spliced", extra);
        assert_eq!(
            (spliced(&[]), spliced(&five)),
            (three, fifth),
            "flag {flag}"
        );
    }

    // Intron validation follows the same strand: this read spans a boundary.
    write_bam(&dir.path().join("span.bam"), &flagged(190, "20M", 16));
    let logic = "ValidatedIntrons10X";
    let unspliced = layer_total(dir.path(), &["span.bam"], logic, "unspliced", &five);
    assert_eq!(unspliced, 1);
}

#[cfg(feature = "bam")]
#[test]
fn five_prime_is_recorded_and_cannot_be_mixed_on_resume() {
    let dir = tempfile::tempdir().unwrap();
    std::fs::write(dir.path().join("genes.gtf"), GTF).unwrap();
    write_bam(&dir.path().join("r.bam"), &read_at(120, "30M"));
    let run = |name: &str, checkpoint: &str, extra: &[&str]| {
        let at = format!("ck-{name}");
        let out = format!("{name}.h5ad");
        let mut args = vec!["run", "-c", "r.bam", "genes.gtf", "--ub-tag", "MA"];
        args.extend(["--min-molecules", "0", "--output", &out, checkpoint, &at]);
        args.extend(extra);
        scindere(dir.path(), &args).status.success()
    };
    for (name, flags, other) in [
        ("three", &[][..], &["--five-prime"][..]),
        ("five", &["--five-prime"][..], &[][..]),
    ] {
        assert!(run(name, "--checkpoint-dir", flags));
        let file = hdf5::File::open(dir.path().join(format!("{name}.h5ad"))).unwrap();
        let uns = |key: &str| {
            let data = file.dataset(&format!("uns/scindere/{key}")).unwrap();
            let values = data.read_raw::<hdf5::types::VarLenUnicode>().unwrap();
            values[0].to_string()
        };
        assert_eq!(uns("classification_mode"), "Default");
        let five = format!("\"five_prime\":{}", !flags.is_empty());
        assert!(uns("classification_settings_json").contains(&five));
        assert!(!run(name, "--resume-from", other), "{name} mixed modes");
    }
}

#[cfg(feature = "bam")]
#[test]
fn strand_is_detected_from_the_reads_and_the_gtf() {
    let dir = tempfile::tempdir().unwrap();
    std::fs::write(dir.path().join("genes.gtf"), GTF).unwrap();
    // flags of 120 exon reads on a `+` gene, extra arguments, counted as 5'
    for (name, flags, extra, five) in [
        ("3'", &[0][..], &[][..], false),
        ("5' R2", &[16], &[], true),
        ("5' paired", &[99, 147], &[], true),
        ("mixed", &[0, 16], &[], false),
        ("forced forward", &[16], &["--forward-strand"], false),
    ] {
        let reads: String = (0..120)
            .map(|i| {
                let flag = format!("\t{}\t", flags[i % flags.len()]);
                read_at(120, "30M").replacen("\t0\t", &flag, 1)
            })
            .collect();
        write_bam(&dir.path().join("r.bam"), &reads);
        let mut args = vec!["run", "-c", "r.bam", "genes.gtf", "--ub-tag", "MA"];
        let out = format!("{name}.h5ad");
        args.extend(["--min-molecules", "0", "--output", &out]);
        args.extend(extra);
        let run = scindere(dir.path(), &args);
        let log = String::from_utf8_lossy(&run.stderr);
        assert!(run.status.success(), "{name}: {log}");
        let strand = if five { "antisense" } else { "sense" };
        assert!(
            log.contains(&format!("Counting reads as {strand} (")),
            "{name}: {log}"
        );
        assert_eq!(log.contains("Strand unclear"), name == "mixed", "{log}");
        let disagrees = log.contains("but the reads look");
        assert_eq!(disagrees, name == "forced forward", "{log}");
    }
}

#[test]
fn five_prime_is_offered_by_run_and_run10x_only() {
    for (command, offered) in [("run", true), ("run10x", true), ("runbd", false)] {
        let output = Command::new(env!("CARGO_BIN_EXE_scindere"))
            .args([command, "--help"])
            .output()
            .unwrap();
        let help = String::from_utf8(output.stdout).unwrap();
        assert_eq!(help.contains("--five-prime"), offered, "{command}");
    }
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
    let dir = tempfile::tempdir().unwrap();
    write_inputs(dir.path(), "a.bam");
    std::fs::write(dir.path().join("wrong.gtf"), "not a gtf\n").unwrap();
    let stderr = fails(dir.path(), &["run", "a.bam", "wrong.gtf", "--ub-tag", "MA"]);
    assert!(stderr.contains("no exon records"), "{stderr}");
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
fn runbd_reads_cell_labels_as_integers_or_decimal_strings() {
    let dir = tempfile::tempdir().unwrap();
    std::fs::write(dir.path().join("genes.gtf"), GTF).unwrap();
    // The whitelist run also takes both labels through the whitelist check and
    // intron validation; `x1` and `07` are not labels and count nothing.
    write_mex_zip(dir.path(), "7\n8\n");
    let read = |tag: &str, umi: &str| {
        format!("r\t0\tchr1\t120\t255\t20M\t*\t0\t0\t*\t*\t{tag}\tMA:Z:{umi}\tCN:Z:T\tNH:i:1\n")
    };
    let sam: String = [
        ("CB:i:7", "AAAA"),
        ("CB:Z:7", "CCCC"),
        ("CB:Z:8", "AAAA"),
        ("CB:Z:x1", "AAAA"),
        ("CB:Z:07", "GGGG"),
    ]
    .iter()
    .map(|(tag, umi)| read(tag, umi))
    .collect();
    write_bam(&dir.path().join("sample_Bioproduct.bam"), &sam);
    succeeds(
        dir.path(),
        &[
            "runbd",
            "sample_Bioproduct.bam",
            "genes.gtf",
            "--output",
            "out.h5ad",
        ],
    );
    let file = hdf5::File::open(dir.path().join("out.h5ad")).unwrap();
    let ids = file.dataset("obs/_index").unwrap();
    let ids = ids.read_raw::<hdf5::types::VarLenUnicode>().unwrap();
    let ids: Vec<&str> = ids.iter().map(|id| id.as_str()).collect();
    assert_eq!(ids, ["out:7", "out:8"]);
    let spliced = file.dataset("layers/spliced/data").unwrap();
    assert_eq!(spliced.read_raw::<u32>().unwrap().iter().sum::<u32>(), 3);
}

#[cfg(feature = "bam")]
#[test]
fn runbd_fails_when_every_read_is_rejected() {
    let dir = tempfile::tempdir().unwrap();
    std::fs::write(dir.path().join("genes.gtf"), GTF).unwrap();
    write_bam(
        &dir.path().join("sample_Bioproduct.bam"),
        "r\t0\tchr1\t120\t255\t20M\t*\t0\t0\t*\t*\tCB:Z:x1\tMA:Z:AAAA\tCN:Z:T\tNH:i:1\n",
    );
    let stderr = fails(
        dir.path(),
        &[
            "runbd",
            "sample_Bioproduct.bam",
            "genes.gtf",
            "--output",
            "out.h5ad",
        ],
    );
    assert!(stderr.contains("every read was rejected"), "{stderr}");
    assert!(!dir.path().join("out.h5ad").exists());
}

/// Spliced counts per `(cell, gene)` of an H5AD.
#[cfg(feature = "bam")]
fn spliced_by_gene(path: &std::path::Path) -> Vec<(String, String, u32)> {
    let file = hdf5::File::open(path).unwrap();
    let text = |name: &str| -> Vec<String> {
        let values = file.dataset(name).unwrap();
        let values = values.read_raw::<hdf5::types::VarLenUnicode>().unwrap();
        values.iter().map(|v| v.to_string()).collect()
    };
    let (cells, genes) = (text("obs/_index"), text("var/Accession"));
    let ints = |name: &str| -> Vec<usize> {
        let data = file.dataset(&format!("layers/spliced/{name}")).unwrap();
        data.read_raw::<u64>()
            .unwrap()
            .into_iter()
            .map(|v| v as usize)
            .collect()
    };
    let (indptr, indices, data) = (ints("indptr"), ints("indices"), ints("data"));
    let mut counts = Vec::new();
    for (row, cell) in cells.iter().enumerate() {
        for k in indptr[row]..indptr[row + 1] {
            counts.push((cell.clone(), genes[indices[k]].clone(), data[k] as u32));
        }
    }
    counts
}

#[cfg(feature = "bam")]
#[test]
fn experimental_gene_umi_splits_only_molecules_of_different_genes() {
    let dir = tempfile::tempdir().unwrap();
    // G1 (two transcripts that differ in their second exon), G2, and G3 over G2's exon.
    let exon = |gene: &str, tr: &str, start: u32, n: u32| {
        format!(
            "chr1\ttest\texon\t{start}\t{}\t.\t+\t.\tgene_id \"{gene}\"; transcript_id \"{tr}\"; exon_number \"{n}\";\n",
            start + 99
        )
    };
    let gtf = [
        exon("G1", "T1", 100, 1),
        exon("G1", "T1", 300, 2),
        exon("G1", "T1b", 100, 1),
        exon("G1", "T1b", 500, 2),
        exon("G2", "T2", 700, 1),
        exon("G2", "T2", 900, 2),
        exon("G3", "T3", 780, 1),
        exon("G3", "T3", 1100, 2),
    ]
    .concat();
    std::fs::write(dir.path().join("genes.gtf"), gtf).unwrap();
    let read = |sample: u32, umi: &str, pos: u32| {
        format!("r\t0\tchr1\t{pos}\t255\t20M\t*\t0\t0\t*\t*\tCB:i:1\tST:Z:{sample}\tMA:Z:{umi}\tCN:Z:T\tNH:i:1\n")
    };
    let sam = [
        // a collision: one molecule of G1 and one of G2, two reads each
        read(1, "AAAA", 120),
        read(1, "AAAA", 130),
        read(1, "AAAA", 720),
        read(1, "AAAA", 730),
        // one molecule with conflicting isoforms of G1: still dropped, not split
        read(1, "CCCC", 320),
        read(1, "CCCC", 520),
        // a G2 molecule and a G3 one (spliced), then a read compatible with
        // both genes: they are one molecule with no common transcript
        read(1, "GGGG", 720),
        read(1, "GGGG", 870).replace("20M", "10M220N10M"),
        read(1, "GGGG", 920),
        // the same UMI in another sample is its own molecule
        read(2, "AAAA", 120),
    ]
    .concat();
    write_bam(&dir.path().join("sample_Bioproduct.bam"), &sam);
    let run = |name: &str, extra: &[&str]| {
        let out = format!("{name}.h5ad");
        let mut args = vec!["runbd", "sample_Bioproduct.bam", "genes.gtf"];
        args.extend([
            "--sample-tag",
            "ST",
            "--min-molecules",
            "0",
            "--output",
            &out,
        ]);
        args.extend(extra);
        succeeds(dir.path(), &args);
        spliced_by_gene(&dir.path().join(&out))
    };
    let row = |sample: u32, gene: &str| (format!("out_{sample}:1"), gene.to_string(), 1);
    let flag = "--experimental-gene-umi";
    let split = run("out", &[flag]);
    assert_eq!(split, [row(1, "G1"), row(1, "G2"), row(2, "G1")]);
    // A changed BAM needs its sorted copy and checkpoint gone.
    let replace_bam = |sam: &str| {
        for entry in std::fs::read_dir(dir.path()).unwrap() {
            let path = entry.unwrap().path();
            match path.is_dir() {
                true => std::fs::remove_dir_all(path).unwrap(),
                false if !path.ends_with("genes.gtf") => std::fs::remove_file(path).unwrap(),
                false => {}
            }
        }
        write_bam(&dir.path().join("sample_Bioproduct.bam"), sam);
    };
    replace_bam(&sam.replace(&read(1, "GGGG", 920), ""));
    let apart = run("out", &[flag]);
    assert!(
        apart.contains(&row(1, "G3")) && apart.len() == 4,
        "{apart:?}"
    );
    replace_bam(&sam);
    assert_eq!(run("out", &[flag]), split);
    // The same result at another batch size, thread count and budget, and on resume.
    std::fs::remove_file(dir.path().join("out.h5ad")).unwrap();
    std::fs::remove_dir_all(dir.path().join("out.counts")).unwrap();
    let report = dir.path().join("out.diagnostics.json");
    block_export(&report);
    let base = [
        "runbd",
        "sample_Bioproduct.bam",
        "genes.gtf",
        "--sample-tag",
        "ST",
        "--output",
        "out.h5ad",
    ];
    fails(
        dir.path(),
        &[&base[..], &["--min-molecules", "0", flag]].concat(),
    );
    unblock_export(&report);
    // Without the flag the collision is lost, and the checkpoints do not mix.
    let stderr = fails(
        dir.path(),
        &[&base[..], &["--resume-from", "out.counts"]].concat(),
    );
    assert!(stderr.contains("settings"), "{stderr}");
    let resumed = [
        flag,
        "--resume-from",
        "out.counts",
        "--cell-batch-size",
        "1",
        "--threads",
        "4",
        "--memory",
        "64",
    ];
    assert_eq!(run("out", &resumed), split);
    let file = hdf5::File::open(dir.path().join("out.h5ad")).unwrap();
    let settings = file
        .dataset("uns/scindere/classification_settings_json")
        .unwrap();
    let settings = settings.read_raw::<hdf5::types::VarLenUnicode>().unwrap();
    assert!(settings[0].contains("\"experimental_gene_umi\":true"));
    std::fs::remove_file(dir.path().join("out.h5ad")).unwrap();
    std::fs::remove_dir_all(dir.path().join("out.counts")).unwrap();
    assert_eq!(run("out", &[]), [row(2, "G1")]);
    // Every logic with UMIs takes the flag and splits the collision the same way.
    for logic in [
        "Permissive10X",
        "Intermediate10X",
        "ValidatedIntrons10X",
        "Stricter10X",
        "ObservedSpanning10X",
        "Discordant10X",
    ] {
        std::fs::remove_dir_all(dir.path().join("out.counts")).unwrap();
        std::fs::remove_file(dir.path().join("out.h5ad")).unwrap();
        assert_eq!(run("out", &[flag, "-l", logic]), split, "{logic}");
    }
    let stderr = fails(
        dir.path(),
        &[
            "runbd",
            "sample_Bioproduct.bam",
            "genes.gtf",
            flag,
            "-l",
            "SmartSeq2",
        ],
    );
    assert!(stderr.contains("SmartSeq2"), "{stderr}");
}

#[test]
fn experimental_gene_umi_is_offered_by_runbd_only() {
    for (command, offered) in [("run", false), ("run10x", false), ("runbd", true)] {
        let output = Command::new(env!("CARGO_BIN_EXE_scindere"))
            .args([command, "--help"])
            .output()
            .unwrap();
        let help = String::from_utf8(output.stdout).unwrap();
        assert_eq!(
            help.contains("--experimental-gene-umi"),
            offered,
            "{command}"
        );
    }
}

/// A folder where the report goes makes the export fail, leaving an unfinished run.
#[cfg(feature = "bam")]
fn block_export(report: &std::path::Path) {
    let _ = std::fs::remove_file(report);
    std::fs::create_dir(report).unwrap();
}

#[cfg(feature = "bam")]
fn unblock_export(report: &std::path::Path) {
    std::fs::remove_dir(report).unwrap();
    let h5ad = report
        .to_str()
        .unwrap()
        .replace(".diagnostics.json", ".h5ad");
    let _ = std::fs::remove_file(h5ad);
}

/// Names of the sort and barcode files under `folder`, at any depth.
#[cfg(feature = "bam")]
fn temporary(folder: &std::path::Path) -> Vec<String> {
    let mut found = Vec::new();
    for entry in std::fs::read_dir(folder).unwrap().flatten() {
        let name = entry.file_name().to_string_lossy().into_owned();
        if name.starts_with("cellsorted_")
            || name.ends_with(".barcodes.tsv")
            || name.contains(".partial-")
        {
            found.push(name);
        } else if entry.path().is_dir() {
            found.extend(temporary(&entry.path()));
        }
    }
    found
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
    // Cell Ranger writes `CB` as a string.
    write_bam(
        &outs.join("possorted_genome_bam.bam"),
        "r\t0\tchr1\t120\t255\t20M\t*\t0\t0\t*\t*\tCB:Z:1\tMA:Z:AAAA\tNH:i:1\n",
    );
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
            // The fixture carries `MA` UMIs.
            args.extend(["--cb-tag", "CB", "--ub-tag", "MA"].map(String::from));
        }
        let args: Vec<&str> = args.iter().map(String::as_str).collect();
        let report = dir.path().join(format!("{command}.diagnostics.json"));
        block_export(&report);
        fails(dir.path(), &args);
        assert!(!temporary(dir.path()).is_empty(), "{command}: copy kept");
        unblock_export(&report);
        // without --resume-from the checkpoint and its copy are left alone
        fails(dir.path(), &args);
        let h5ad = dir.path().join(format!("{command}.h5ad"));
        assert!(!h5ad.exists());
        // an earlier export that was killed
        std::fs::write(
            dir.path()
                .join(format!("{command}.h5ad.partial-0123456789abcdef")),
            "",
        )
        .unwrap();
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
        assert_eq!(temporary(dir.path()), Vec::<String>::new(), "{command}");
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
    let left = std::fs::read(dir.path().join("cellsorted_a.bam")).unwrap();
    assert_eq!(left, b"junk");
    assert!(!dir.path().join("cellsorted_a.bam.sort.lock").exists());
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

/// Cell IDs and the spliced+unspliced+ambiguous total of one `run`.
#[cfg(feature = "bam")]
fn cells_and_total(dir: &std::path::Path, extra: &[&str]) -> (Vec<String>, u32) {
    let out = tempfile::tempdir_in(dir).unwrap();
    let h5ad = out.path().join("s.h5ad");
    let mut args = vec!["run", "w.bam", "genes.gtf", "--min-molecules", "0"];
    args.extend(["--output", h5ad.to_str().unwrap()]);
    args.extend(extra);
    succeeds(dir, &args);
    let file = hdf5::File::open(h5ad).unwrap();
    let mut ids: Vec<String> = file
        .dataset("obs/_index")
        .unwrap()
        .read_raw::<hdf5::types::VarLenUnicode>()
        .unwrap()
        .iter()
        .map(ToString::to_string)
        .collect();
    ids.sort();
    let total = ["spliced", "unspliced", "ambiguous"]
        .iter()
        .flat_map(|layer| {
            let data = file.dataset(&format!("layers/{layer}/data")).unwrap();
            data.read_raw::<u32>().unwrap()
        })
        .sum();
    (ids, total)
}

#[cfg(feature = "bam")]
#[test]
fn gem_wells_that_share_a_barcode_stay_separate_cells() {
    use std::io::Write;

    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    std::fs::write(path.join("genes.gtf"), GTF).unwrap();
    // The same barcode and UMI in wells 1 and 2, and a hyphen that is no GEM suffix.
    let read = |cb: &str| {
        format!("r\t0\tchr1\t120\t255\t20M\t*\t0\t0\t*\t*\tCB:Z:{cb}\tUB:Z:TTTT\tNH:i:1\n")
    };
    write_bam(
        &path.join("w.bam"),
        &["AAAA-1", "AAAA-2", "AAAA-CC"].map(read).concat(),
    );
    let run = |whitelist: Option<&str>| match whitelist {
        Some(text) => {
            std::fs::write(path.join("bc.tsv"), text).unwrap();
            cells_and_total(path, &["-b", "bc.tsv"])
        }
        None => cells_and_total(path, &[]),
    };
    let expect = |names: &[&str]| {
        let ids: Vec<String> = names.iter().map(|bc| format!("s:{bc}")).collect();
        // one molecule per cell
        (ids, names.len() as u32)
    };
    // `-e` is not set, so the sample name comes from `--output`.
    let all = expect(&["AAAA-1", "AAAA-2", "AAAA-CC"]);
    assert_eq!(run(None), all);
    assert_eq!(run(Some("AAAA\nAAAA-CC\n")), all);
    // A bare entry covers GEM suffixes only, not any hyphenated tail.
    assert_eq!(run(Some("AAAA\n")), expect(&["AAAA-1", "AAAA-2"]));
    assert_eq!(run(Some("AAAA-2\n")), expect(&["AAAA-2"]));
    assert_eq!(
        run(Some("AAAA-1\nAAAA-2\nAAAA-1\n")),
        expect(&["AAAA-1", "AAAA-2"])
    );
    assert_eq!(
        run(Some("AAAA-1\r\nAAAA\nAAAA\n")),
        expect(&["AAAA-1", "AAAA-2"])
    );

    let gz = std::fs::File::create(path.join("bc.tsv.gz")).unwrap();
    let mut gz = flate2::write::GzEncoder::new(gz, flate2::Compression::default());
    gz.write_all(b"AAAA-2\n").unwrap();
    gz.finish().unwrap();
    assert_eq!(
        cells_and_total(path, &["-b", "bc.tsv.gz"]),
        expect(&["AAAA-2"])
    );
    let (ids, _) = cells_and_total(path, &["--no-sample-prefix"]);
    assert_eq!(ids, ["AAAA-1", "AAAA-2", "AAAA-CC"]);
}

/// Cell IDs, sample IDs and every layer's sparse arrays.
#[cfg(feature = "bam")]
fn content(h5ad: &std::path::Path) -> (Vec<Vec<String>>, Vec<Vec<u64>>) {
    let file = hdf5::File::open(h5ad).unwrap();
    let text = |name: &str| {
        let data = file.dataset(name).unwrap();
        let values = data.read_raw::<hdf5::types::VarLenUnicode>().unwrap();
        values.iter().map(ToString::to_string).collect()
    };
    let numbers = ["spliced", "unspliced", "ambiguous"]
        .iter()
        .flat_map(|layer| ["data", "indices", "indptr"].map(|part| (layer, part)))
        .map(|(layer, part)| {
            let data = file.dataset(&format!("layers/{layer}/{part}")).unwrap();
            data.read_raw::<u64>().unwrap()
        })
        .collect();
    (vec![text("obs/_index"), text("obs/SampleID")], numbers)
}

/// A barcode's sample columns follow the BAM, also when the memory budget forces
/// the one-barcode-at-a-time retry, and after resuming.
#[cfg(feature = "bam")]
#[test]
fn output_does_not_depend_on_memory_batch_size_or_threads() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    // Many genes make a batch's dense matrix large, one cell's evidence does the rest.
    let mut gtf = GTF.to_string();
    for gene in 0..5000 {
        gtf.push_str(&format!(
            "chr1\ttest\texon\t{}\t{}\t.\t+\t.\tgene_id \"F{gene}\"; transcript_id \"F{gene}\";\n",
            1000 + 20 * gene,
            1010 + 20 * gene,
        ));
    }
    std::fs::write(path.join("genes.gtf"), gtf).unwrap();
    let mut records = String::new();
    let mut add = |barcode: String, molecules: u32| {
        // sample 2 comes first in the BAM, sample 1 first by position
        for (sample, position) in [("2", 150), ("1", 120)] {
            for umi in 0..molecules {
                records.push_str(&format!(
                    "r\t0\tchr1\t{position}\t255\t20M\t*\t0\t0\t*\t*\tCB:Z:{barcode}\tUB:Z:{umi:08}\tST:Z:{sample}\tNH:i:1\n"
                ));
            }
        }
    };
    for cell in 0..40 {
        add(format!("A{cell:03}-1"), 1);
    }
    add("T-1".to_string(), 5000);
    write_bam(&path.join("w.bam"), &records);
    let run = |name: &str, extra: &[&str]| {
        let out = path.join(name);
        std::fs::create_dir_all(&out).unwrap();
        let h5ad = out.join("s.h5ad");
        let mut args = vec!["run", "w.bam", "genes.gtf", "--sample-tag", "ST"];
        args.extend(["--min-molecules", "0", "--output", h5ad.to_str().unwrap()]);
        args.extend(extra);
        succeeds(path, &args);
        content(&h5ad)
    };
    let reference = run("big", &["--count-memory-mb", "512"]);
    for (name, extra) in [
        ("small", &["--count-memory-mb", "12"][..]),
        ("single", &["--cell-batch-size", "1"][..]),
        ("threads", &["--count-threads", "4"][..]),
    ] {
        assert!(run(name, extra) == reference, "{name} differs");
    }
    std::fs::remove_file(path.join("small/s.h5ad")).unwrap();
    std::fs::remove_dir_all(path.join("small/s.counts")).unwrap();
    let report = path.join("small/s.diagnostics.json");
    block_export(&report);
    fails(
        path,
        &[
            "run",
            "w.bam",
            "genes.gtf",
            "--sample-tag",
            "ST",
            "--min-molecules",
            "0",
            "--output",
            "small/s.h5ad",
            "--count-memory-mb",
            "12",
        ],
    );
    unblock_export(&report);
    let resumed = run(
        "small",
        &[
            "--count-memory-mb",
            "512",
            "--resume-from",
            "small/s.counts",
        ],
    );
    assert!(resumed == reference, "resumed export differs");
}

/// Small barcodes and then a large one that fits the budget only on its own.
#[cfg(feature = "bam")]
#[test]
fn a_large_barcode_closes_the_batch_instead_of_stopping_the_run() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    std::fs::write(path.join("genes.gtf"), GTF).unwrap();
    let mut records = String::new();
    let mut add = |barcode: String, molecules: u32| {
        for umi in 0..molecules {
            let sample = 2 - umi % 2;
            records.push_str(&format!(
                "r\t0\tchr1\t120\t255\t20M\t*\t0\t0\t*\t*\tCB:Z:{barcode}\tUB:Z:{umi:08}\tST:Z:{sample}\tNH:i:1\n"
            ));
        }
    };
    for cell in 0..40 {
        add(format!("A{cell:03}-1"), 120);
    }
    add("T-1".to_string(), 10_000);
    write_bam(&path.join("w.bam"), &records);
    let args = |output: &str, mib: &str| {
        let mut args = vec!["run", "w.bam", "genes.gtf", "--min-molecules", "0"];
        args.extend(["--sample-tag", "ST"]);
        let output = path.join(output);
        args.extend([
            "--output",
            output.to_str().unwrap(),
            "--count-memory-mb",
            mib,
        ]);
        args.into_iter().map(String::from).collect::<Vec<_>>()
    };
    let run = |output: &str, mib: &str| {
        let owned = args(output, mib);
        succeeds(path, &owned.iter().map(String::as_str).collect::<Vec<_>>());
        content(&path.join(output))
    };
    std::fs::create_dir(path.join("big")).unwrap();
    std::fs::create_dir(path.join("tight")).unwrap();
    assert!(run("tight/s.h5ad", "12") == run("big/s.h5ad", "0"));
    std::fs::create_dir(path.join("tiny")).unwrap();
    let owned = args("tiny/s.h5ad", "4");
    let stderr = fails(path, &owned.iter().map(String::as_str).collect::<Vec<_>>());
    assert!(
        stderr.contains("\"T-1\" does not fit on its own"),
        "{stderr}"
    );
    // the barcodes before it are committed, and a larger budget finishes the job
    assert!(path.join("cellsorted_w.bam").exists());
    let mut owned = args("tiny/s.h5ad", "0");
    owned.extend(["--resume-from".into(), "tiny/s.counts".into()]);
    succeeds(path, &owned.iter().map(String::as_str).collect::<Vec<_>>());
    assert!(content(&path.join("tiny/s.h5ad")) == content(&path.join("big/s.h5ad")));
    assert_eq!(temporary(path), Vec::<String>::new());
}

#[cfg(feature = "bam")]
#[test]
fn a_whitelist_that_matches_no_barcode_is_an_error() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    std::fs::write(path.join("genes.gtf"), GTF).unwrap();
    write_bam(
        &path.join("w.bam"),
        "r\t0\tchr1\t120\t255\t20M\t*\t0\t0\t*\t*\tCB:Z:AAAA\tUB:Z:TTTT\tNH:i:1\n",
    );
    std::fs::write(path.join("bc.tsv"), "AAAA-1\n").unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_scindere"))
        .args(["run", "w.bam", "genes.gtf", "-b", "bc.tsv"])
        .args(["--output", "s.h5ad"])
        .current_dir(path)
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!output.status.success());
    assert!(stderr.contains("remove the suffix"), "{stderr}");
    assert!(!path.join("s.h5ad").exists() && !path.join("s.counts").exists());
    // A matching list whose reads are all dropped (no sample tag) still succeeds.
    std::fs::write(path.join("bc.tsv"), "AAAA\n").unwrap();
    let args = ["run", "w.bam", "genes.gtf", "-b", "bc.tsv"];
    succeeds(
        path,
        &[&args[..], &["--sample-tag", "ST", "--output", "s.h5ad"]].concat(),
    );
}

/// Two reads of one cell and UMI that only the sequence or the `GX` tag tells
/// apart: each extension must still see them in the sorted copy.
#[cfg(feature = "bam")]
#[test]
fn umi_extensions_read_their_field_from_the_sorted_bam() {
    let dir = tempfile::tempdir().unwrap();
    write_bam(
        &dir.path().join("in.bam"),
        concat!(
            "a\t0\tchr1\t120\t255\t20M\t*\t0\t0\tAAAAAAAAAAAAAAAAAAAA\t*\tCB:Z:c\tUB:Z:AAAA\tGX:Z:x\tNH:i:1\n",
            "b\t0\tchr1\t150\t255\t20M\t*\t0\t0\tCCCCCCCCCCCCCCCCCCCC\t*\tCB:Z:c\tUB:Z:AAAA\tGX:Z:y\tNH:i:1\n",
        ),
    );
    std::fs::write(dir.path().join("genes.gtf"), GTF).unwrap();
    for (extension, molecules) in [("no", 1), ("Gene", 2), ("4bp", 2)] {
        let out = dir.path().join(extension);
        succeeds(
            dir.path(),
            &[
                "run",
                "in.bam",
                "genes.gtf",
                "--cb-tag",
                "CB",
                "--ub-tag",
                "UB",
                "--min-molecules",
                "0",
                "-u",
                extension,
                "--output",
                out.join("s.h5ad").to_str().unwrap(),
            ],
        );
        let total: u32 = spliced_by_gene(&out.join("s.h5ad"))
            .iter()
            .map(|(_, _, count)| count)
            .sum();
        assert_eq!(total, molecules, "-u {extension}");
        assert_eq!(temporary(dir.path()), Vec::<String>::new());
    }
}

#[cfg(feature = "bam")]
#[test]
fn gzip_gtf_and_mask_count_like_plain_ones() {
    use std::io::Write;
    let dir = tempfile::tempdir().unwrap();
    write_inputs(dir.path(), "r.bam");
    let mask = "chr1\tm\texon\t900\t950\t.\t+\t.\tgene_id \"m\";\n";
    std::fs::write(dir.path().join("mask.gtf"), mask).unwrap();
    // Two members, as bgzip writes; the split falls inside a line.
    let gzip = |name: &str, text: &str| {
        let mut bytes = Vec::new();
        for part in [&text[..10], &text[10..]] {
            let mut member = flate2::write::GzEncoder::new(Vec::new(), Default::default());
            member.write_all(part.as_bytes()).unwrap();
            bytes.extend(member.finish().unwrap());
        }
        std::fs::write(dir.path().join(name), bytes).unwrap();
    };
    gzip("genes.gtf.gz", GTF);
    gzip("mask.gtf.gz", mask);
    let count = |gtf: &str, mask: &str, out: &str| {
        let mut args = vec!["run", "-c", "r.bam", gtf, "-m", mask, "--ub-tag", "MA"];
        args.extend(["--min-molecules", "0", "--output", out]);
        args.extend([
            "--checkpoint-dir",
            &out[..1],
            "--sample-tag",
            "CN",
            "-e",
            "s",
        ]);
        succeeds(dir.path(), &args);
        content(&dir.path().join(out)).1 // cell IDs carry the output name
    };
    let plain = count("genes.gtf", "mask.gtf", "p.h5ad");
    assert_eq!(count("genes.gtf.gz", "mask.gtf.gz", "z.h5ad"), plain);

    let inspected = scindere(dir.path(), &["inspect", "r.bam", "genes.gtf.gz"]);
    let report = String::from_utf8_lossy(&inspected.stdout);
    assert!(report.contains("GTF contigs in BAM"), "{report}");

    // A cut-off file is an error, not a shorter annotation.
    let whole = std::fs::read(dir.path().join("genes.gtf.gz")).unwrap();
    std::fs::write(dir.path().join("cut.gtf.gz"), &whole[..whole.len() - 12]).unwrap();
    let error = fails(dir.path(), &["inspect", "r.bam", "cut.gtf.gz"]);
    assert!(error.contains("cut.gtf.gz"), "{error}");
}
