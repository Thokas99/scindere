use crate::{counter::ExInCounter, logic::logic_from_name};
use std::{
    collections::{BTreeMap, HashMap, HashSet},
    io::Cursor,
    path::Path,
};

pub(crate) fn fixture(dir: &Path) -> (String, String) {
    let gtf = dir.join("genes.gtf");
    std::fs::write(&gtf, concat!(
        "chr1\ttest\texon\t100\t199\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"Gene1\"; exon_number \"1\";\n",
        "chr1\ttest\texon\t300\t399\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"Gene1\"; exon_number \"2\";\n",
        "chr1\ttest\texon\t100\t249\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T2\"; gene_name \"Gene1\"; exon_number \"1\";\n",
        "chr1\ttest\texon\t300\t399\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T2\"; gene_name \"Gene1\"; exon_number \"2\";\n",
    )).unwrap();
    let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n");
    for cell in ["a", "b", "c"] {
        for (i, (pos, cigar, umi)) in [
            (120, "30M", "exon"),
            (120, "30M", "exon"),
            (210, "30M", "mixed"),
            (260, "30M", "intron"),
            (180, "20M100N20M", "junction"),
        ]
        .iter()
        .enumerate()
        {
            sam.push_str(&format!("r{cell}{i}\t0\tchr1\t{pos}\t255\t{cigar}\t*\t0\t0\t*\t*\tCB:Z:{cell}\tMA:Z:{umi}\tNH:i:1\tST:Z:S1\n"));
        }
    }
    let bam = dir.join("cellsorted.bam");
    write_bam(&bam, &sam);
    (bam.to_string_lossy().into(), gtf.to_string_lossy().into())
}

fn write_bam(path: &Path, sam: &str) {
    use noodles_sam::alignment::io::Write;
    let mut reader = noodles_sam::io::Reader::new(Cursor::new(sam));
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

fn high_depth_fixture(dir: &Path) -> (String, String) {
    let (bam, gtf) = fixture(dir);
    let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n");
    for umi in 0..100 {
        for read in 0..100 {
            sam.push_str(&format!(
                "r{umi}_{read}\t0\tchr1\t120\t255\t30M\t*\t0\t0\t*\t*\tCB:Z:a\tMA:Z:u{umi}\tNH:i:1\tST:Z:S1\n"
            ));
        }
    }
    for read in 0..90_000 {
        sam.push_str(&format!(
            "excluded{read}\t0\tchr1\t120\t255\t30M\t*\t0\t0\t*\t*\tCB:Z:z\tMA:Z:outside\tNH:i:1\tST:Z:S1\n"
        ));
    }
    write_bam(Path::new(&bam), &sam);
    (bam, gtf)
}

fn high_multiplicity_fixture(dir: &Path) -> (String, String) {
    let (bam, gtf) = fixture(dir);
    let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n");
    for read in 0..64 {
        sam.push_str(&format!(
            "r{read}\t0\tchr1\t120\t255\t30M\t*\t0\t0\t*\t*\tCB:Z:a\tMA:Z:one_umi\tNH:i:1\tST:Z:S1\n"
        ));
    }
    write_bam(Path::new(&bam), &sam);
    (bam, gtf)
}

fn adaptive_fixture(dir: &Path) -> (String, String) {
    let (bam, gtf) = fixture(dir);
    let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n");
    for cell in ["a", "b", "c"] {
        for read in 0..20 {
            sam.push_str(&format!(
                "r{cell}{read}\t0\tchr1\t700\t255\t30M\t*\t0\t0\t*\t*\tCB:Z:{cell}\tMA:Z:u{read}\tNH:i:1\tST:Z:S1\n"
            ));
        }
    }
    write_bam(Path::new(&bam), &sam);
    (bam, gtf)
}

fn evidence_budget_fixture(dir: &Path) -> (String, String) {
    let gtf = dir.join("evidence.gtf");
    std::fs::write(
        &gtf,
        concat!(
            "chr1\ttest\texon\t100\t199\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"Gene1\"; exon_number \"1\";\n",
            "chr1\ttest\texon\t300\t399\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"Gene1\"; exon_number \"2\";\n",
        ),
    )
    .unwrap();
    let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n");
    for cell in ["a", "b", "c"] {
        for umi in 0..150 {
            sam.push_str(&format!(
                "r{cell}{umi}\t0\tchr1\t120\t255\t30M\t*\t0\t0\t*\t*\tCB:Z:{cell}\tMA:Z:u{umi}\tNH:i:1\tST:Z:S1\n"
            ));
        }
    }
    let bam = dir.join("evidence.bam");
    write_bam(&bam, &sam);
    (bam.to_string_lossy().into(), gtf.to_string_lossy().into())
}

fn oversized_group_fixture(dir: &Path) -> (String, String) {
    let (bam, gtf) = fixture(dir);
    let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n");
    sam.push_str("ra\t0\tchr1\t700\t255\t30M\t*\t0\t0\t*\t*\tCB:Z:a\tMA:Z:u\tNH:i:1\tST:Z:S1\n");
    for read in 0..1_000 {
        sam.push_str(&format!(
            "rb{read}\t0\tchr1\t700\t255\t30M\t*\t0\t0\t*\t*\tCB:Z:b\tMA:Z:u{read}\tNH:i:1\tST:Z:S1\n"
        ));
    }
    write_bam(Path::new(&bam), &sam);
    (bam, gtf)
}

fn reverse_strand_fixture(dir: &Path) -> (String, String, String) {
    let gtf = dir.join("reverse.gtf");
    std::fs::write(
        &gtf,
        concat!(
            "chr1\ttest\texon\t100\t199\t.\t-\t.\tgene_id \"Gminus\"; transcript_id \"Tminus\"; gene_name \"ReverseGene\"; exon_number \"1\";\n",
            "chr1\ttest\texon\t300\t399\t.\t-\t.\tgene_id \"Gminus\"; transcript_id \"Tminus\"; gene_name \"ReverseGene\"; exon_number \"2\";\n",
        ),
    )
    .unwrap();
    let repeats = dir.join("repeats.gtf");
    std::fs::write(
        &repeats,
        concat!(
            "chr1\ttest\trepeat\t100\t199\t.\t+\t.\tgene_id \"R1\";\n",
            "chr1\ttest\trepeat\t300\t399\t.\t+\t.\tgene_id \"R2\";\n",
        ),
    )
    .unwrap();
    let sam = concat!(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n",
        "reverse_gene\t0\tchr1\t120\t255\t30M\t*\t0\t0\t*\t*\tCB:Z:a\tMA:Z:reverse\tNH:i:1\tST:Z:S1\n",
    );
    let bam = dir.join("reverse.bam");
    write_bam(&bam, sam);
    (
        bam.to_string_lossy().into(),
        gtf.to_string_lossy().into(),
        repeats.to_string_lossy().into(),
    )
}

fn tag_edge_fixture(dir: &Path) -> (String, String) {
    let (bam, gtf) = fixture(dir);
    let sam = concat!(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n",
        "valid\t0\tchr1\t120\t255\t30M\t*\t0\t0\t*\t*\tCB:Z:a\tMA:Z:valid\tNH:i:1\tST:Z:S1\n",
        "missing_cb\t0\tchr1\t120\t255\t30M\t*\t0\t0\t*\t*\tMA:Z:no_cb\tNH:i:1\tST:Z:S1\n",
        "missing_umi\t0\tchr1\t120\t255\t30M\t*\t0\t0\t*\t*\tCB:Z:a\tNH:i:1\tST:Z:S1\n",
        "typed_cb\t0\tchr1\t120\t255\t30M\t*\t0\t0\t*\t*\tCB:i:1\tMA:Z:typed_cb\tNH:i:1\tST:Z:S1\n",
        "typed_umi\t0\tchr1\t120\t255\t30M\t*\t0\t0\t*\t*\tCB:Z:a\tMA:i:3\tNH:i:1\tST:Z:S1\n",
    );
    write_bam(Path::new(&bam), sam);
    (bam, gtf)
}

fn counter(gtf: &str, bam: &str, logic: &str) -> ExInCounter {
    let whitelist: HashSet<_> = ["a", "b", "c"].into_iter().map(str::to_string).collect();
    let mut c = ExInCounter::new(
        "test".into(),
        logic_from_name(logic),
        Some(whitelist),
        "no",
        false,
        "0",
        "/tmp".into(),
        "uint32".into(),
    )
    .unwrap();
    c.umibarcode_str = "MA".into();
    c.read_transcriptmodels(gtf).unwrap();
    c.mark_up_introns(bam, false).unwrap();
    c
}

fn unique_ids(file: &hdf5::File, path: &str) -> Vec<String> {
    let values = file
        .dataset(path)
        .unwrap()
        .read_raw::<hdf5::types::VarLenUnicode>()
        .unwrap();
    let values: Vec<_> = values.iter().map(ToString::to_string).collect();
    assert_eq!(
        values.iter().collect::<HashSet<_>>().len(),
        values.len(),
        "{path} must be unique"
    );
    values
}

fn read_h5ad_counts(path: &Path, layer: &str) -> BTreeMap<String, BTreeMap<String, u32>> {
    let file = hdf5::File::open(path).unwrap();
    let ids = unique_ids(&file, "obs/_index");
    let genes = unique_ids(&file, "var/Accession");
    let ptr = file
        .dataset(&format!("layers/{layer}/indptr"))
        .unwrap()
        .read_raw::<i64>()
        .unwrap();
    let indices = file
        .dataset(&format!("layers/{layer}/indices"))
        .unwrap()
        .read_raw::<i32>()
        .unwrap();
    let data = file
        .dataset(&format!("layers/{layer}/data"))
        .unwrap()
        .read_raw::<u32>()
        .unwrap();
    assert_eq!(ptr.len(), ids.len() + 1);
    assert_eq!(indices.len(), data.len());
    let mut result = BTreeMap::new();
    for (cell, id) in ids.into_iter().enumerate() {
        let mut row = BTreeMap::new();
        for i in usize::try_from(ptr[cell]).unwrap()..usize::try_from(ptr[cell + 1]).unwrap() {
            let gene = genes.get(usize::try_from(indices[i]).unwrap()).unwrap();
            assert!(
                row.insert(gene.clone(), data[i]).is_none(),
                "duplicate sparse gene entry"
            );
        }
        assert!(result.insert(id, row).is_none(), "duplicate CellID");
    }
    result
}

fn read_loom_counts(path: &Path, layer: &str) -> BTreeMap<String, BTreeMap<String, u32>> {
    let file = hdf5::File::open(path).unwrap();
    let ids = unique_ids(&file, "col_attrs/CellID");
    let genes = unique_ids(&file, "row_attrs/Accession");
    let dataset = file.dataset(&format!("layers/{layer}")).unwrap();
    assert_eq!(dataset.shape(), [genes.len(), ids.len()]);
    let values = dataset.read_raw::<u32>().unwrap();
    let n_cells = ids.len();
    let mut result = BTreeMap::new();
    for (cell, id) in ids.into_iter().enumerate() {
        let mut row = BTreeMap::new();
        for (gene, accession) in genes.iter().enumerate() {
            let value = values[gene * n_cells + cell];
            if value != 0 {
                row.insert(accession.clone(), value);
            }
        }
        assert!(result.insert(id, row).is_none(), "duplicate CellID");
    }
    result
}

#[test]
fn streaming_matches_collecting_and_resumes_without_losing_lookahead() {
    let dir = tempfile::tempdir().unwrap();
    let (bam, gtf) = fixture(dir.path());
    for logic in [
        "Default",
        "Permissive10X",
        "Intermediate10X",
        "ValidatedIntrons10X",
        "Stricter10X",
        "ObservedSpanning10X",
        "Discordant10X",
        "SmartSeq2",
    ] {
        let mut original = counter(&gtf, &bam, logic);
        let (layers, keys) = original.count(&bam, false, 100).unwrap();
        let mut sorted_keys = keys.clone();
        sorted_keys.sort();
        assert_eq!(sorted_keys, ["|a", "|b", "|c"], "logic {logic}");
        let mut expected = HashMap::new();
        for (layer, arrays) in layers {
            for (col, key) in keys.iter().enumerate() {
                expected.insert((layer.clone(), key.clone()), arrays[0].column(col).to_vec());
            }
        }
        let baseline_layers: &[(&str, u32)] = match logic {
            "Default" | "Permissive10X" | "Discordant10X" => {
                &[("ambiguous", 1), ("spliced", 2), ("unspliced", 1)]
            }
            "Intermediate10X" | "ValidatedIntrons10X" | "Stricter10X" | "ObservedSpanning10X" => {
                &[("ambiguous", 1), ("spliced", 2), ("unspliced", 0)]
            }
            "SmartSeq2" => &[
                ("ambiguous", 1),
                ("spanning", 0),
                ("spliced", 2),
                ("unspliced", 1),
            ],
            _ => unreachable!("logic list above contains every baseline case"),
        };
        assert_eq!(
            expected.len(),
            baseline_layers.len() * keys.len(),
            "logic {logic}"
        );
        for key in &keys {
            for &(layer, count) in baseline_layers {
                assert_eq!(
                    expected[&(layer.to_string(), key.clone())],
                    [count],
                    "baseline {logic}/{layer}/{key}"
                );
            }
        }
        let mut optimized = counter(&gtf, &bam, logic);
        let mut observed = HashMap::new();
        let mut cursor = 0;
        let interrupted =
            optimized.count_stream(&bam, false, 1, 0, 1024 * 1024, |batch, keys, next| {
                for (layer, arr) in batch {
                    for (col, key) in keys.iter().enumerate() {
                        observed.insert((layer.clone(), key.clone()), arr.column(col).to_vec());
                    }
                }
                cursor = next;
                anyhow::bail!("simulated crash after checkpoint")
            });
        assert!(interrupted.is_err());
        assert!(cursor > 0);
        optimized
            .count_stream(&bam, false, 1, cursor, 1024 * 1024, |batch, keys, _| {
                for (layer, arr) in batch {
                    for (col, key) in keys.iter().enumerate() {
                        assert!(observed
                            .insert((layer.clone(), key.clone()), arr.column(col).to_vec())
                            .is_none());
                    }
                }
                Ok(())
            })
            .unwrap();
        assert_eq!(observed, expected, "logic {logic}");
    }
}

#[test]
fn adaptive_budget_shrinks_between_raw_barcodes_without_changing_counts() {
    let dir = tempfile::tempdir().unwrap();
    let (bam, gtf) = adaptive_fixture(dir.path());
    let mut baseline = counter(&gtf, &bam, "Default");
    let (layers, keys) = baseline.count(&bam, false, 100).unwrap();
    let mut expected = HashMap::new();
    for (layer, arrays) in layers {
        for (col, key) in keys.iter().enumerate() {
            expected.insert((layer.clone(), key.clone()), arrays[0].column(col).to_vec());
        }
    }

    let mut adaptive = counter(&gtf, &bam, "Default");
    let mut budget_calls = 0;
    let mut batches = Vec::new();
    let mut observed = HashMap::new();
    adaptive
        .count_stream_with_budget(
            &bam,
            false,
            100,
            0,
            64 * 1024 * 1024,
            || {
                budget_calls += 1;
                if budget_calls == 1 {
                    64 * 1024 * 1024
                } else {
                    128 * 1024
                }
            },
            None,
            |batch, keys, _| {
                batches.push(keys.clone());
                for (layer, array) in batch {
                    for (col, key) in keys.iter().enumerate() {
                        observed.insert((layer.clone(), key.clone()), array.column(col).to_vec());
                    }
                }
                Ok(())
            },
        )
        .unwrap();

    assert!(budget_calls >= 3);
    assert!(batches.len() > 1, "reduced budget should flush earlier");
    assert!(batches.iter().all(|batch| batch.len() == 1));
    assert_eq!(observed, expected);
}

#[test]
fn evidence_over_budget_retries_whole_barcode_groups_and_resumes_at_the_next_group() {
    let dir = tempfile::tempdir().unwrap();
    let (bam, gtf) = evidence_budget_fixture(dir.path());
    let mut complete = counter(&gtf, &bam, "Default");
    let mut complete_groups = Vec::new();
    let mut complete_counts = HashMap::new();
    complete
        .count_stream_with_budget(
            &bam,
            false,
            100,
            0,
            1024 * 1024,
            || 1024 * 1024,
            None,
            |layers, keys, _| {
                assert_eq!(keys.len(), 1);
                complete_groups.push(keys.clone());
                for (layer, array) in layers {
                    complete_counts.insert((layer, keys[0].clone()), array.column(0).to_vec());
                }
                Ok(())
            },
        )
        .unwrap();
    assert_eq!(
        complete_groups,
        vec![
            vec!["|a".to_string()],
            vec!["|b".to_string()],
            vec!["|c".to_string()]
        ]
    );
    for barcode in ["|a", "|b", "|c"] {
        assert_eq!(complete_counts[&("spliced".into(), barcode.into())], [150]);
        assert_eq!(complete_counts[&("unspliced".into(), barcode.into())], [0]);
        assert_eq!(complete_counts[&("ambiguous".into(), barcode.into())], [0]);
    }

    let mut first = counter(&gtf, &bam, "Default");
    let mut observed = HashMap::new();
    let mut resume_offset = None;
    let interruption = first.count_stream_with_budget(
        &bam,
        false,
        100,
        0,
        1024 * 1024,
        || 1024 * 1024,
        None,
        |layers, keys, next| {
            assert_eq!(keys.len(), 1);
            for (layer, array) in layers {
                observed.insert((layer, keys[0].clone()), array.column(0).to_vec());
            }
            resume_offset = Some(next);
            anyhow::bail!("simulated interruption after first committed barcode")
        },
    );
    assert!(interruption
        .unwrap_err()
        .to_string()
        .contains("simulated interruption"));
    let resume_offset = resume_offset.expect("first barcode should be emitted");

    let mut resumed = counter(&gtf, &bam, "Default");
    resumed
        .count_stream_with_budget(
            &bam,
            false,
            1,
            resume_offset,
            1024 * 1024,
            || 1024 * 1024,
            None,
            |layers, keys, _| {
                for (layer, array) in layers {
                    for (column, key) in keys.iter().enumerate() {
                        assert!(observed
                            .insert((layer.clone(), key.clone()), array.column(column).to_vec())
                            .is_none());
                    }
                }
                Ok(())
            },
        )
        .unwrap();

    assert_eq!(observed.len(), 9);
    for barcode in ["|a", "|b", "|c"] {
        assert_eq!(observed[&("spliced".into(), barcode.into())], [150]);
        assert_eq!(observed[&("unspliced".into(), barcode.into())], [0]);
        assert_eq!(observed[&("ambiguous".into(), barcode.into())], [0]);
    }
}

#[test]
fn oversized_raw_barcode_fails_without_emitting_a_partial_group() {
    let dir = tempfile::tempdir().unwrap();
    let (bam, gtf) = oversized_group_fixture(dir.path());
    let mut c = counter(&gtf, &bam, "Default");
    let mut budget_calls = 0;
    let mut emitted = Vec::new();
    let error = c
        .count_stream_with_budget(
            &bam,
            false,
            100,
            0,
            1024 * 1024,
            || {
                budget_calls += 1;
                if budget_calls == 1 {
                    64 * 1024 * 1024
                } else {
                    128 * 1024
                }
            },
            None,
            |_, keys, _| {
                emitted.extend(keys);
                Ok(())
            },
        )
        .unwrap_err()
        .to_string();

    assert!(error.contains("component=read_buffer"), "{error}");
    assert!(error.contains("requested_limit_bytes=1048576"), "{error}");
    assert!(error.contains("effective_limit_bytes="), "{error}");
    assert_eq!(emitted, ["|a"]);
}

#[test]
fn high_multiplicity_umi_matches_collecting_and_streaming_counts() {
    let dir = tempfile::tempdir().unwrap();
    let (bam, gtf) = high_multiplicity_fixture(dir.path());
    let mut collecting = counter(&gtf, &bam, "Default");
    let (layers, keys) = collecting.count(&bam, false, 100).unwrap();
    assert_eq!(keys, ["|a"]);

    let mut expected = HashMap::new();
    for (layer, arrays) in layers {
        expected.insert((layer, keys[0].clone()), arrays[0].column(0).to_vec());
    }
    assert_eq!(expected[&(String::from("spliced"), keys[0].clone())], [1]);
    assert_eq!(expected[&(String::from("unspliced"), keys[0].clone())], [0]);
    assert_eq!(expected[&(String::from("ambiguous"), keys[0].clone())], [0]);

    let mut streaming = counter(&gtf, &bam, "Default");
    let mut observed = HashMap::new();
    streaming
        .count_stream(&bam, false, 1, 0, 1024 * 1024, |layers, keys, _| {
            assert_eq!(keys, ["|a"]);
            for (layer, array) in layers {
                observed.insert((layer, keys[0].clone()), array.column(0).to_vec());
            }
            Ok(())
        })
        .unwrap();
    assert_eq!(observed, expected);
}

#[test]
fn reverse_strand_fallback_paths_match_fixed_layer_counts() {
    let dir = tempfile::tempdir().unwrap();
    let (bam, gtf, repeats) = reverse_strand_fixture(dir.path());
    for (logic, use_repeats, expected_spliced) in [
        ("Default", false, 0),
        ("Discordant10X", true, 1),
        ("SmartSeq2", false, 1),
    ] {
        let mut c = counter(&gtf, &bam, logic);
        if use_repeats {
            c.read_repeats(&repeats, 0).unwrap();
        }
        let (layers, keys) = c.count(&bam, false, 100).unwrap();
        assert_eq!(keys, ["|a"], "logic {logic}");
        let counts: HashMap<_, _> = layers
            .into_iter()
            .map(|(layer, arrays)| (layer, arrays[0].column(0).to_vec()))
            .collect();
        assert_eq!(counts["spliced"], [expected_spliced], "logic {logic}");
        assert_eq!(counts["unspliced"], [0], "logic {logic}");
        assert_eq!(counts["ambiguous"], [0], "logic {logic}");
        if logic == "SmartSeq2" {
            assert_eq!(counts["spanning"], [0]);
        }
    }
}

#[test]
fn count_limits_fail_explicitly_instead_of_splitting_molecules() {
    let dir = tempfile::tempdir().unwrap();
    let (bam, gtf) = fixture(dir.path());
    let mut c = counter(&gtf, &bam, "Default");
    let mut emitted = false;
    let result = c.count_stream(&bam, false, 100, 0, 1, |_, _, _| {
        emitted = true;
        Ok(())
    });
    let error = result.unwrap_err().to_string();
    assert!(error.contains("budget"));
    assert!(error.contains("component="));
    assert!(error.contains("requested_limit_bytes=1"));
    assert!(error.contains("effective_limit_bytes=1"));
    assert!(!emitted);
}

#[test]
fn unfiltered_stream_does_not_cache_every_observed_barcode() {
    let dir = tempfile::tempdir().unwrap();
    let (bam, gtf) = fixture(dir.path());
    let mut c = counter(&gtf, &bam, "Default");
    c.filter_mode = false;
    c.valid_bcset.clear();
    c.count_stream(&bam, false, 1, 0, 1_048_576, |_, keys, _| {
        assert!(
            keys.is_empty(),
            "fixture cells have fewer than 81 molecules"
        );
        Ok(())
    })
    .unwrap();
    assert!(
        c.valid_bcset.is_empty(),
        "unfiltered runs must not retain all raw barcodes"
    );
}

#[test]
fn cli_checkpoint_resume_and_output_only_without_inputs() {
    use clap::Parser;
    #[derive(Parser)]
    struct Cli {
        #[command(flatten)]
        args: crate::commands::run::RunArgs,
    }
    let dir = tempfile::tempdir().unwrap();
    let (bam, gtf) = evidence_budget_fixture(dir.path());
    let whitelist = dir.path().join("barcodes.txt");
    std::fs::write(&whitelist, "a\nb\nc\n").unwrap();
    let folder = dir.path().join("out");
    let telemetry = dir.path().join("telemetry.jsonl");
    let args = vec![
        "cmd",
        &bam,
        &gtf,
        "-b",
        whitelist.to_str().unwrap(),
        "-o",
        folder.to_str().unwrap(),
        "-e",
        "test",
        "--cb-tag",
        "CB",
        "--ub-tag",
        "MA",
        "--sample-tag",
        "ST",
        "--samtools-threads",
        "1",
        "--cell-batch-size",
        "100",
        "--count-memory-mb",
        "1",
        "--telemetry-jsonl",
        telemetry.to_str().unwrap(),
    ];
    crate::commands::run::run(Cli::parse_from(&args).args).unwrap();
    let report_path = folder.join("test.diagnostics.json");
    let report: serde_json::Value =
        serde_json::from_slice(&std::fs::read(&report_path).unwrap()).unwrap();
    assert_eq!(report["schema_version"], 1);
    assert_eq!(report["scindere_version"], env!("CARGO_PKG_VERSION"));
    assert_eq!(report["classification_mode"], "Default");
    assert_eq!(report["status"], "complete");
    assert_eq!(report["totals"]["input_records"], 450);
    assert_eq!(report["totals"]["candidate_molecules"], 450);
    assert_eq!(report["totals"]["accepted_by_layer"]["spliced"], 450);
    assert_eq!(report["totals"]["rejected_molecules"], 0);
    assert_eq!(report["totals"]["matrix_count_totals"]["spliced"], 450);
    assert_eq!(report["samples"]["S1"]["accepted_by_layer"]["spliced"], 450);
    let output = hdf5::File::open(folder.join("test.h5ad")).unwrap();
    assert_eq!(
        output
            .dataset("uns/scindere/scindere_version")
            .unwrap()
            .read_raw::<hdf5::types::VarLenUnicode>()
            .unwrap()[0]
            .as_str(),
        env!("CARGO_PKG_VERSION")
    );
    assert_eq!(
        output
            .dataset("uns/scindere/diagnostics_status")
            .unwrap()
            .read_raw::<hdf5::types::VarLenUnicode>()
            .unwrap()[0]
            .as_str(),
        "complete"
    );
    let events: Vec<serde_json::Value> = std::fs::read_to_string(&telemetry)
        .unwrap()
        .lines()
        .map(|line| serde_json::from_str(line).unwrap())
        .collect();
    assert!(events.iter().any(|e| e["phase"] == "bam_sort"));
    assert!(events.iter().any(|e| e["phase"] == "counting"));
    assert!(events.iter().any(|e| e["event"] == "checkpoint_commit"));
    assert!(events.iter().any(|e| e["event"] == "run_complete"));
    let commit = events
        .iter()
        .find(|e| e["event"] == "checkpoint_commit")
        .unwrap();
    assert!(commit["batch_size"]["records"].is_number());
    assert!(commit["estimated_batch_memory_bytes"]["read_batch"].is_number());
    assert!(commit["estimated_batch_memory_bytes"]["dense_scratch"].is_number());
    assert!(events
        .iter()
        .all(|e| e["rss_kib"].is_number() && e["peak_rss_kib"].is_number()));
    let root = folder.join("test.counts");
    let original = crate::count_checkpoint::Checkpoint::open(&root).unwrap();
    assert!(original.manifest.complete());
    assert_eq!(original.manifest.rows().unwrap(), 3);
    assert_eq!(original.manifest.batches.len(), 3);
    let spliced = original
        .manifest
        .metadata
        .layers
        .iter()
        .position(|layer| layer == "spliced")
        .unwrap();
    for batch_index in 0..3 {
        let batch = original.read_batch(batch_index).unwrap();
        assert_eq!(batch.keys, [format!("S1|{}", ["a", "b", "c"][batch_index])]);
        assert_eq!(batch.layers[spliced][0], [(0, 150)]);
    }
    let n_batches = original.manifest.batches.len();
    let mut resume = args;
    resume.extend(["--resume-from", root.to_str().unwrap()]);
    crate::commands::run::run(Cli::parse_from(resume).args).unwrap();
    assert_eq!(
        crate::count_checkpoint::Checkpoint::open(&root)
            .unwrap()
            .manifest
            .batches
            .len(),
        n_batches
    );
    std::fs::rename(&bam, format!("{bam}.offline")).unwrap();
    std::fs::rename(&gtf, format!("{gtf}.offline")).unwrap();
    std::fs::remove_file(&whitelist).unwrap();
    crate::commands::write_output::write_output(crate::commands::write_output::WriteOutputArgs {
        checkpoint_dir: root,
        outputfolder: Some(dir.path().join("recovered")),
        sampleid: None,
        output_format: "both".into(),
        verbose: false,
    })
    .unwrap();
    let recovered: serde_json::Value = serde_json::from_slice(
        &std::fs::read(dir.path().join("recovered/test.diagnostics.json")).unwrap(),
    )
    .unwrap();
    assert_eq!(recovered, report);
    let file = hdf5::File::open(dir.path().join("recovered/test.h5ad")).unwrap();
    assert_eq!(file.dataset("obs/_index").unwrap().size(), 3);
}

#[test]
fn all_classifiers_report_accepted_ambiguous_and_workflow_specific_rejections() {
    use clap::Parser;
    #[derive(Parser)]
    struct Cli {
        #[command(flatten)]
        args: crate::commands::run::RunArgs,
    }
    let dir = tempfile::tempdir().unwrap();
    let (bam, gtf) = fixture(dir.path());
    let whitelist = dir.path().join("barcodes.txt");
    std::fs::write(&whitelist, "a\nb\nc\n").unwrap();
    let modes = [
        ("Default", None),
        ("Permissive10X", None),
        ("Intermediate10X", Some("nonvalidated_intron_singleton")),
        ("ValidatedIntrons10X", Some("nonvalidated_intron")),
        ("Stricter10X", Some("nonvalidated_intron")),
        (
            "ObservedSpanning10X",
            Some("intron_only_without_observed_spanning"),
        ),
        ("Discordant10X", None),
        ("SmartSeq2", None),
    ];
    let run = |output: &Path, mode: &str, threads: &str, resume: Option<&Path>| {
        let mut argv = vec![
            "cmd",
            &bam,
            &gtf,
            "-b",
            whitelist.to_str().unwrap(),
            "-o",
            output.to_str().unwrap(),
            "-e",
            "sample",
            "-l",
            mode,
            "--cb-tag",
            "CB",
            "--ub-tag",
            "MA",
            "--sample-tag",
            "ST",
            "--samtools-threads",
            "1",
            "--cell-batch-size",
            "10",
            "--count-memory-mb",
            "4",
            "--count-threads",
            threads,
        ];
        if let Some(checkpoint) = resume {
            argv.extend(["--resume-from", checkpoint.to_str().unwrap()]);
        }
        argv.extend(["--output-format", "both"]);
        crate::commands::run::run(Cli::parse_from(argv).args).unwrap();
    };
    for (mode, rejection_reason) in modes {
        let serial_output = dir.path().join(format!("{mode}-serial"));
        let parallel_output = dir.path().join(format!("{mode}-parallel"));
        run(&serial_output, mode, "1", None);
        run(&parallel_output, mode, "2", None);
        let report: serde_json::Value = serde_json::from_slice(
            &std::fs::read(serial_output.join("sample.diagnostics.json")).unwrap(),
        )
        .unwrap();
        let parallel_report: serde_json::Value = serde_json::from_slice(
            &std::fs::read(parallel_output.join("sample.diagnostics.json")).unwrap(),
        )
        .unwrap();
        assert_eq!(report["status"], "complete", "{mode}");
        assert_eq!(parallel_report, report, "thread-count report drift: {mode}");
        if mode == "Default" {
            let checkpoint = parallel_output.join("sample.counts");
            run(&parallel_output, mode, "1", Some(&checkpoint));
            let resumed_report: serde_json::Value = serde_json::from_slice(
                &std::fs::read(parallel_output.join("sample.diagnostics.json")).unwrap(),
            )
            .unwrap();
            assert_eq!(resumed_report, parallel_report, "parallel resume drift");
        }
        assert_eq!(report["classification_mode"], mode, "{mode}");
        assert_eq!(report["totals"]["input_records"], 15, "{mode}");
        assert_eq!(
            report["totals"]["accepted_by_layer"]["ambiguous"], 3,
            "{mode}"
        );
        assert_eq!(report["reconciliation"]["matrix_layers"], true, "{mode}");
        if let Some(reason) = rejection_reason {
            assert_eq!(report["rejections"][reason], 3, "{mode}/{reason}");
        }
        let layers = if mode == "SmartSeq2" {
            ["spliced", "unspliced", "ambiguous", "spanning"].as_slice()
        } else {
            ["spliced", "unspliced", "ambiguous"].as_slice()
        };
        for layer in layers {
            let h5ad_counts = read_h5ad_counts(&serial_output.join("sample.h5ad"), layer);
            let parallel_h5ad = read_h5ad_counts(&parallel_output.join("sample.h5ad"), layer);
            let loom_counts = read_loom_counts(&serial_output.join("sample.loom"), layer);
            let parallel_loom = read_loom_counts(&parallel_output.join("sample.loom"), layer);
            assert_eq!(h5ad_counts, loom_counts, "{mode}/{layer}");
            assert_eq!(h5ad_counts, parallel_h5ad, "parallel H5AD {mode}/{layer}");
            assert_eq!(loom_counts, parallel_loom, "parallel Loom {mode}/{layer}");
            let exported_sum: u64 = h5ad_counts
                .values()
                .flat_map(|genes| genes.values())
                .map(|&count| u64::from(count))
                .sum();
            assert_eq!(
                report["totals"]["matrix_count_totals"][layer], exported_sum,
                "{mode}/{layer}"
            );
        }
        let serial_checkpoint =
            crate::count_checkpoint::Checkpoint::open(&serial_output.join("sample.counts"))
                .unwrap();
        let parallel_checkpoint =
            crate::count_checkpoint::Checkpoint::open(&parallel_output.join("sample.counts"))
                .unwrap();
        assert_eq!(serial_checkpoint.manifest.version, 2, "{mode}");
        assert_eq!(parallel_checkpoint.manifest.version, 2, "{mode}");
        assert_eq!(
            serial_checkpoint
                .manifest
                .sources
                .iter()
                .map(|source| (source.offset, source.complete))
                .collect::<Vec<_>>(),
            parallel_checkpoint
                .manifest
                .sources
                .iter()
                .map(|source| (source.offset, source.complete))
                .collect::<Vec<_>>(),
            "checkpoint cursor differs by thread count: {mode}"
        );
        assert_eq!(
            serial_checkpoint.manifest.batches.len(),
            parallel_checkpoint.manifest.batches.len(),
            "checkpoint batch count differs by thread count: {mode}"
        );
        for batch in 0..serial_checkpoint.manifest.batches.len() {
            let serial = serial_checkpoint.read_batch(batch).unwrap();
            let parallel = parallel_checkpoint.read_batch(batch).unwrap();
            assert_eq!(serial.keys, parallel.keys, "checkpoint order: {mode}");
            assert_eq!(serial.layers, parallel.layers, "checkpoint counts: {mode}");
        }
        let h5ad = hdf5::File::open(serial_output.join("sample.h5ad")).unwrap();
        let parallel_h5ad = hdf5::File::open(parallel_output.join("sample.h5ad")).unwrap();
        assert_eq!(
            unique_ids(&h5ad, "obs/_index"),
            unique_ids(&parallel_h5ad, "obs/_index"),
            "cell order differs by thread count: {mode}"
        );
        let loom = hdf5::File::open(serial_output.join("sample.loom")).unwrap();
        let parallel_loom = hdf5::File::open(parallel_output.join("sample.loom")).unwrap();
        assert_eq!(
            unique_ids(&loom, "col_attrs/CellID"),
            unique_ids(&parallel_loom, "col_attrs/CellID"),
            "Loom cell order differs by thread count: {mode}"
        );
        for (file, path) in [
            (&h5ad, "uns/scindere/diagnostics_status"),
            (&loom, "attrs/scindere_diagnostics_status"),
        ] {
            assert_eq!(
                file.dataset(path)
                    .unwrap()
                    .read_raw::<hdf5::types::VarLenUnicode>()
                    .unwrap()[0]
                    .as_str(),
                "complete",
                "{mode}/{path}"
            );
        }
    }
}

#[test]
fn malformed_tags_are_reported_as_input_record_filters() {
    use clap::Parser;
    #[derive(Parser)]
    struct Cli {
        #[command(flatten)]
        args: crate::commands::run::RunArgs,
    }
    let dir = tempfile::tempdir().unwrap();
    let (bam, gtf) = tag_edge_fixture(dir.path());
    let whitelist = dir.path().join("barcodes.txt");
    std::fs::write(&whitelist, "a\n").unwrap();
    let output = dir.path().join("out");
    let args = Cli::parse_from([
        "cmd",
        &bam,
        &gtf,
        "-b",
        whitelist.to_str().unwrap(),
        "-o",
        output.to_str().unwrap(),
        "-e",
        "sample",
        "--cb-tag",
        "CB",
        "--ub-tag",
        "MA",
        "--sample-tag",
        "ST",
        "--samtools-threads",
        "1",
        "--output-format",
        "both",
    ]);
    crate::commands::run::run(args.args).unwrap();
    let report: serde_json::Value =
        serde_json::from_slice(&std::fs::read(output.join("sample.diagnostics.json")).unwrap())
            .unwrap();
    assert_eq!(report["status"], "complete");
    assert_eq!(report["totals"]["input_records"], 5);
    assert_eq!(report["totals"]["filtered_records"], 3);
    assert_eq!(
        report["filtering"]["input_records_by_reason"]["invalid_cell_barcode"],
        1
    );
    assert_eq!(
        report["filtering"]["input_records_by_reason"]["invalid_umi"],
        1
    );
    assert_eq!(
        report["filtering"]["input_records_by_reason"]["barcode_not_whitelisted"],
        1
    );
    assert_eq!(report["totals"]["usable_alignments"], 2);
    assert_eq!(report["totals"]["candidate_molecules"], 2);
    assert_eq!(report["totals"]["accepted_by_layer"]["spliced"], 2);
    assert_eq!(report["samples"]["S1"]["input_records"], 5);
    assert_eq!(report["unattributed"]["input_records"], 0);
    assert_eq!(report["reconciliation"]["input_records"], true);
    assert_eq!(report["reconciliation"]["matrix_layers"], true);
}

#[test]
fn fresh_counter_resumes_second_bam_with_interleaved_samples() {
    use crate::count_checkpoint::{Checkpoint, InputIdentity, Metadata};
    use noodles_sam::alignment::io::Write;
    let dir = tempfile::tempdir().unwrap();
    let (bam, gtf) = fixture(dir.path());
    let interleaved = dir.path().join("interleaved.bam");
    let mut reader = noodles_bam::io::Reader::new(std::fs::File::open(&bam).unwrap());
    let header = reader.read_header().unwrap();
    let mut writer = noodles_bam::io::Writer::new(std::fs::File::create(&interleaved).unwrap());
    writer.write_header(&header).unwrap();
    let mut record = noodles_sam::alignment::RecordBuf::default();
    let mut index = 0;
    while reader.read_record_buf(&header, &mut record).unwrap() != 0 {
        record.data_mut().insert(
            noodles_sam::alignment::record::data::field::Tag::from(*b"ST"),
            noodles_sam::alignment::record_buf::data::field::Value::String(
                if index % 2 == 0 { "S1" } else { "S2" }.into(),
            ),
        );
        writer.write_alignment_record(&header, &record).unwrap();
        index += 1;
    }
    writer.try_finish().unwrap();
    let mut c = counter(&gtf, interleaved.to_str().unwrap(), "Default");
    c.sample_tag = Some("ST".into());
    let metadata = Metadata::from_counter(
        &c,
        "".into(),
        vec![
            InputIdentity::read(&interleaved).unwrap(),
            InputIdentity::read(&interleaved).unwrap(),
        ],
        "fixture".into(),
    )
    .unwrap();
    let root = dir.path().join("counts");
    let mut checkpoint = Checkpoint::create(&root, metadata.clone()).unwrap();
    c.count_stream_with_budget(
        interleaved.to_str().unwrap(),
        false,
        1,
        0,
        1_048_576,
        || 1_048_576,
        None,
        |layers, keys, next| checkpoint.commit_batch(0, next, &layers, &keys),
    )
    .unwrap();
    checkpoint.finish_source(0).unwrap();
    let result = c.count_stream_with_budget(
        interleaved.to_str().unwrap(),
        false,
        1,
        0,
        1_048_576,
        || 1_048_576,
        None,
        |layers, keys, next| {
            checkpoint.commit_batch(1, next, &layers, &keys)?;
            anyhow::bail!("simulated crash in second source")
        },
    );
    assert!(result.is_err());
    assert_eq!(checkpoint.manifest.rows().unwrap(), 8); // six cells in source 1 plus first two in source 2
    drop(checkpoint);
    drop(c);
    let mut c = counter(&gtf, interleaved.to_str().unwrap(), "Default");
    c.sample_tag = Some("ST".into());
    let mut checkpoint = Checkpoint::resume(&root, &metadata).unwrap();
    c.count_stream_with_budget(
        interleaved.to_str().unwrap(),
        false,
        1,
        checkpoint.manifest.sources[1].offset,
        1_048_576,
        || 1_048_576,
        None,
        |layers, keys, next| checkpoint.commit_batch(1, next, &layers, &keys),
    )
    .unwrap();
    checkpoint.finish_source(1).unwrap();
    assert!(checkpoint.manifest.complete());
    assert_eq!(checkpoint.manifest.rows().unwrap(), 12);
    let mut observed = Vec::new();
    for i in 0..checkpoint.manifest.batches.len() {
        let batch = checkpoint.read_batch(i).unwrap();
        for (l, name) in metadata.layers.iter().enumerate() {
            for (col, key) in batch.keys.iter().enumerate() {
                observed.push((name.clone(), key.clone(), batch.layers[l][col].clone()));
            }
        }
    }
    type BaselineCount = (&'static str, &'static str, &'static [(u32, u32)]);
    let baseline: [BaselineCount; 18] = [
        ("ambiguous", "S1|a", &[(0, 1)]),
        ("ambiguous", "S1|b", &[]),
        ("ambiguous", "S1|c", &[(0, 1)]),
        ("ambiguous", "S2|a", &[]),
        ("ambiguous", "S2|b", &[(0, 1)]),
        ("ambiguous", "S2|c", &[]),
        ("spliced", "S1|a", &[(0, 2)]),
        ("spliced", "S1|b", &[(0, 1)]),
        ("spliced", "S1|c", &[(0, 2)]),
        ("spliced", "S2|a", &[(0, 1)]),
        ("spliced", "S2|b", &[(0, 2)]),
        ("spliced", "S2|c", &[(0, 1)]),
        ("unspliced", "S1|a", &[]),
        ("unspliced", "S1|b", &[(0, 1)]),
        ("unspliced", "S1|c", &[]),
        ("unspliced", "S2|a", &[(0, 1)]),
        ("unspliced", "S2|b", &[]),
        ("unspliced", "S2|c", &[(0, 1)]),
    ];
    let mut expected = Vec::new();
    for _ in 0..2 {
        for &(layer, key, counts) in &baseline {
            expected.push((layer.to_string(), key.to_string(), counts.to_vec()));
        }
    }
    observed.sort();
    expected.sort();
    assert_eq!(observed, expected);
}

#[test]
#[ignore = "requires VELOCYTO_REFERENCE_BIN pointing to the original 17df61d executable"]
fn differential_against_original_cli() {
    use clap::Parser;
    let executable = std::env::var("VELOCYTO_REFERENCE_BIN").expect("set VELOCYTO_REFERENCE_BIN");
    let root = tempfile::tempdir().unwrap();
    type FixtureFn = fn(&Path) -> (String, String);
    let cases: [(&str, FixtureFn); 3] = [
        ("core", fixture),
        ("high-depth", high_depth_fixture),
        ("tag-edges", tag_edge_fixture),
    ];
    let logics = [
        "Default",
        "Permissive10X",
        "Intermediate10X",
        "ValidatedIntrons10X",
        "Stricter10X",
        "ObservedSpanning10X",
        "Discordant10X",
        "SmartSeq2",
    ];
    for (case, make_fixture) in cases {
        let case_dir = root.path().join(case);
        std::fs::create_dir_all(&case_dir).unwrap();
        let (bam, gtf) = make_fixture(&case_dir);
        let whitelist = case_dir.join("barcodes.txt");
        std::fs::write(&whitelist, "a\nb\nc\n").unwrap();
        for logic in logics {
            let reference_out = case_dir.join(format!("reference-{logic}"));
            let optimized_out = case_dir.join(format!("optimized-{logic}"));
            let result = std::process::Command::new(&executable)
                .args([
                    "run",
                    &bam,
                    &gtf,
                    "-b",
                    whitelist.to_str().unwrap(),
                    "-o",
                    reference_out.to_str().unwrap(),
                    "-e",
                    "reference",
                    "-l",
                    logic,
                    "--cb-tag",
                    "CB",
                    "--ub-tag",
                    "MA",
                    "--sample-tag",
                    "ST",
                    "--samtools-threads",
                    "1",
                    "--output-format",
                    "both",
                ])
                .output()
                .unwrap();
            assert!(
                result.status.success(),
                "{case}/{logic}: {}",
                String::from_utf8_lossy(&result.stderr)
            );
            // The two implementations must sort independently from the same raw BAM.
            let sorted = case_dir.join("cellsorted_cellsorted.bam");
            if sorted.exists() {
                std::fs::remove_file(&sorted).unwrap();
            }
            let receipt = sorted.with_extension("bam.sort.json");
            if receipt.exists() {
                std::fs::remove_file(receipt).unwrap();
            }
            #[derive(clap::Parser)]
            struct Cli {
                #[command(flatten)]
                args: crate::commands::run::RunArgs,
            }
            let telemetry = case_dir.join(format!("telemetry-{logic}.jsonl"));
            let args = Cli::parse_from([
                "cmd",
                &bam,
                &gtf,
                "-b",
                whitelist.to_str().unwrap(),
                "-o",
                optimized_out.to_str().unwrap(),
                "-e",
                "reference",
                "-l",
                logic,
                "--cb-tag",
                "CB",
                "--ub-tag",
                "MA",
                "--sample-tag",
                "ST",
                "--samtools-threads",
                "1",
                "--samtools-memory",
                "256",
                "--cell-batch-size",
                "1",
                "--count-memory-mb",
                "256",
                "--output-format",
                "both",
                "--telemetry-jsonl",
                telemetry.to_str().unwrap(),
            ])
            .args;
            crate::commands::run::run(args).unwrap();
            let checkpoint =
                crate::count_checkpoint::Checkpoint::open(&optimized_out.join("reference.counts"))
                    .unwrap();
            let diagnostics: serde_json::Value = serde_json::from_slice(
                &std::fs::read(optimized_out.join("reference.diagnostics.json")).unwrap(),
            )
            .unwrap();
            assert_eq!(diagnostics["schema_version"], 1, "{case}/{logic}");
            assert_eq!(diagnostics["status"], "complete", "{case}/{logic}");
            assert_eq!(diagnostics["classification_mode"], logic, "{case}/{logic}");
            assert_eq!(diagnostics["reconciliation"]["input_records"], true);
            assert_eq!(diagnostics["reconciliation"]["alignment_outcomes"], true);
            assert_eq!(diagnostics["reconciliation"]["molecule_outcomes"], true);
            let events: Vec<serde_json::Value> = std::fs::read_to_string(&telemetry)
                .unwrap()
                .lines()
                .map(|line| serde_json::from_str(line).unwrap())
                .collect();
            assert!(events.iter().any(|e| e["event"] == "checkpoint_commit"));
            assert!(events.iter().any(|e| e["event"] == "run_complete"));
            if case == "high-depth" {
                assert!(events.iter().any(|e| {
                    e["event"] == "count_progress"
                        && e["records_processed"].as_u64().unwrap_or(0) >= 100_000
                        && e["records_per_second"].is_number()
                }));
            }
            for layer in &checkpoint.manifest.metadata.layers {
                let reference_h5ad = read_h5ad_counts(&reference_out.join("reference.h5ad"), layer);
                let optimized_h5ad = read_h5ad_counts(&optimized_out.join("reference.h5ad"), layer);
                let reference_loom = read_loom_counts(&reference_out.join("reference.loom"), layer);
                let optimized_loom = read_loom_counts(&optimized_out.join("reference.loom"), layer);
                assert_eq!(
                    reference_h5ad, optimized_h5ad,
                    "H5AD {case}/{logic}/{layer}"
                );
                assert_eq!(
                    reference_loom, optimized_loom,
                    "loom {case}/{logic}/{layer}"
                );
                assert_eq!(
                    reference_h5ad, reference_loom,
                    "reference format counts {case}/{logic}/{layer}"
                );
                assert_eq!(
                    optimized_h5ad, optimized_loom,
                    "optimized format counts {case}/{logic}/{layer}"
                );
                let matrix_total: u64 = optimized_h5ad
                    .values()
                    .flat_map(BTreeMap::values)
                    .map(|&value| u64::from(value))
                    .sum();
                assert_eq!(
                    diagnostics["totals"]["matrix_count_totals"][layer], matrix_total,
                    "diagnostics matrix reconciliation {case}/{logic}/{layer}"
                );
                if case == "core" && logic == "Default" {
                    let total: u64 = reference_h5ad
                        .values()
                        .flat_map(BTreeMap::values)
                        .map(|&v| u64::from(v))
                        .sum();
                    assert!(total > 0, "core fixture did not exercise {layer}");
                }
                if case == "high-depth" && logic == "Default" {
                    assert_eq!(
                        reference_h5ad.len(),
                        1,
                        "whitelist admitted an outside barcode"
                    );
                    assert_eq!(reference_h5ad.keys().next().unwrap(), "reference_S1:ax");
                }
            }
        }
    }
}
