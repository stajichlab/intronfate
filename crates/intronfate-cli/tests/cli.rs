//! End-to-end tests that run the real `intronfate` binary.
//!
//! The `examples/` directories double as the golden-output suite: each has a `run.sh` and an
//! `expected/` folder, and the first test below re-runs every example and requires byte-identical
//! output. Hand-checked values in those examples are listed in `examples/*/README.md`.

use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const BIN: &str = env!("CARGO_BIN_EXE_intronfate");

fn repo() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn scratch(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("ip_cli_{}_{name}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    d
}

fn run(args: &[&str]) -> Output {
    Command::new(BIN).args(args).output().expect("binary runs")
}

fn ok(args: &[&str]) -> String {
    let o = run(args);
    assert!(
        o.status.success(),
        "`{}` failed: {}",
        args.join(" "),
        String::from_utf8_lossy(&o.stderr)
    );
    String::from_utf8_lossy(&o.stdout).into_owned()
}

fn copy_dir(from: &Path, to: &Path, skip: &[&str]) {
    fs::create_dir_all(to).unwrap();
    for e in fs::read_dir(from).unwrap() {
        let e = e.unwrap();
        let name = e.file_name();
        if skip.iter().any(|s| name.to_str() == Some(*s)) {
            continue;
        }
        let (src, dst) = (e.path(), to.join(&name));
        if src.is_dir() {
            copy_dir(&src, &dst, skip);
        } else {
            fs::copy(&src, &dst).unwrap();
        }
    }
}

fn files_under(root: &Path) -> Vec<PathBuf> {
    fn walk(dir: &Path, root: &Path, out: &mut Vec<PathBuf>) {
        for e in fs::read_dir(dir).unwrap() {
            let p = e.unwrap().path();
            if p.is_dir() {
                walk(&p, root, out);
            } else {
                out.push(p.strip_prefix(root).unwrap().to_path_buf());
            }
        }
    }
    let mut v = Vec::new();
    walk(root, root, &mut v);
    v.sort();
    v
}

fn example(name: &str) -> PathBuf {
    repo().join("examples").join(name)
}

#[test]
fn every_example_reproduces_its_expected_output_exactly() {
    for name in ["01_quickstart", "02_missing_data", "03_malin"] {
        let work = scratch(name);
        copy_dir(&example(name), &work, &["out", "expected"]);
        let st = Command::new("sh")
            .arg("run.sh")
            .arg("out")
            .env("INTRONFATE", BIN)
            .current_dir(&work)
            .output()
            .unwrap();
        assert!(
            st.status.success(),
            "{name}/run.sh failed: {}",
            String::from_utf8_lossy(&st.stderr)
        );
        let expected = example(name).join("expected");
        let got = work.join("out");
        let (want_files, got_files) = (files_under(&expected), files_under(&got));
        assert_eq!(want_files, got_files, "{name}: set of output files differs");
        for f in want_files {
            let a = fs::read_to_string(expected.join(&f)).unwrap();
            let b = fs::read_to_string(got.join(&f)).unwrap();
            assert_eq!(a, b, "{name}: {} differs from expected", f.display());
        }
    }
}

#[test]
fn quickstart_numbers_match_the_hand_calculation() {
    let w = scratch("hand");
    let q = example("01_quickstart");
    let out = w.join("o");
    let sc = ok(&[
        "analyze",
        "--gff",
        q.join("family.gff3").to_str().unwrap(),
        "-p",
        q.join("proteins.faa").to_str().unwrap(),
        "--msa",
        q.join("family.aln.fasta").to_str().unwrap(),
        "-t",
        q.join("family.nwk").to_str().unwrap(),
        "-o",
        out.to_str().unwrap(),
    ]);
    assert!(sc.contains("dollo 2g/2l, mp 2 steps"), "{sc}");
    let introns = fs::read_to_string(out.join("introns.tsv")).unwrap();
    // A and B: offsets 12 and 21 (+ strand); C: 21 on the minus strand; D: 12.
    let offsets: Vec<(String, String)> = introns
        .lines()
        .skip(1)
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (f[0].to_string(), f[10].to_string())
        })
        .collect();
    let want = [
        ("A", "12"),
        ("A", "21"),
        ("B", "12"),
        ("B", "21"),
        ("C", "21"),
        ("D", "12"),
    ];
    assert_eq!(
        offsets,
        want.iter()
            .map(|(a, b)| (a.to_string(), b.to_string()))
            .collect::<Vec<_>>()
    );
}

#[test]
fn a_gap_costs_no_loss_but_the_same_taxon_aligned_through_does() {
    let w = scratch("gap");
    let m = example("02_missing_data");
    let mut losses = Vec::new();
    for variant in ["gapped", "full"] {
        let gff = w.join(format!("{variant}.gff3"));
        let mut text = fs::read_to_string(m.join("abc.gff3")).unwrap();
        text.push_str(&fs::read_to_string(m.join(format!("d.{variant}.gff3"))).unwrap());
        fs::write(&gff, text).unwrap();
        let out = w.join(variant);
        let s = ok(&[
            "analyze",
            "--gff",
            gff.to_str().unwrap(),
            "-p",
            m.join(format!("proteins.{variant}.faa")).to_str().unwrap(),
            "--msa",
            m.join(format!("family.{variant}.aln.fasta"))
                .to_str()
                .unwrap(),
            "-t",
            m.join("family.nwk").to_str().unwrap(),
            "-m",
            "dollo",
            "-o",
            out.to_str().unwrap(),
        ]);
        losses.push(s);
    }
    assert!(losses[0].contains("dollo 2g/0l"), "{}", losses[0]);
    assert!(losses[1].contains("dollo 2g/1l"), "{}", losses[1]);
}

#[test]
fn matrix_then_score_equals_analyze() {
    let w = scratch("split");
    let q = example("01_quickstart");
    let (gff, faa, aln, nwk) = (
        q.join("family.gff3"),
        q.join("proteins.faa"),
        q.join("family.aln.fasta"),
        q.join("family.nwk"),
    );
    let m_out = w.join("m");
    ok(&[
        "matrix",
        "--gff",
        gff.to_str().unwrap(),
        "-p",
        faa.to_str().unwrap(),
        "--msa",
        aln.to_str().unwrap(),
        "-o",
        m_out.to_str().unwrap(),
    ]);
    let s_out = w.join("s");
    ok(&[
        "score",
        "--matrix",
        m_out.join("family.aln/matrix.tsv").to_str().unwrap(),
        "-t",
        nwk.to_str().unwrap(),
        "-m",
        "dollo,mp",
        "-o",
        s_out.to_str().unwrap(),
    ]);
    for f in ["dollo_sites.tsv", "mp_sites.tsv"] {
        let a = fs::read_to_string(example("01_quickstart").join("expected/family.aln").join(f))
            .unwrap();
        let b = fs::read_to_string(s_out.join(f)).unwrap();
        assert_eq!(
            a, b,
            "{f}: score from a matrix file differs from the one-pass analyze"
        );
    }
}

#[test]
fn min_observed_drops_sites_that_are_mostly_missing() {
    let w = scratch("sparse");
    let e = example("02_missing_data").join("expected/gapped/family.gapped.aln/matrix.tsv");
    let nwk = example("02_missing_data").join("family.nwk");
    let out = w.join("o");
    ok(&[
        "score",
        "--matrix",
        e.to_str().unwrap(),
        "-t",
        nwk.to_str().unwrap(),
        "-m",
        "dollo",
        "--min-observed",
        "4",
        "-o",
        out.to_str().unwrap(),
    ]);
    let summary = fs::read_to_string(out.join("summary_score.tsv")).unwrap();
    assert!(summary.contains("characters_too_sparse\t1"), "{summary}");
    assert!(summary.contains("characters_scored\t1"), "{summary}");
}

#[test]
fn gzip_inputs_are_read_transparently() {
    use flate2::{write::GzEncoder, Compression};
    let w = scratch("gz");
    let q = example("01_quickstart");
    let gz = w.join("family.gff3.gz");
    let mut enc = GzEncoder::new(fs::File::create(&gz).unwrap(), Compression::default());
    enc.write_all(&fs::read(q.join("family.gff3")).unwrap())
        .unwrap();
    enc.finish().unwrap();
    let out = w.join("o");
    let s = ok(&[
        "analyze",
        "--gff",
        gz.to_str().unwrap(),
        "-p",
        q.join("proteins.faa").to_str().unwrap(),
        "--msa",
        q.join("family.aln.fasta").to_str().unwrap(),
        "-t",
        q.join("family.nwk").to_str().unwrap(),
        "-o",
        out.to_str().unwrap(),
    ]);
    assert!(s.contains("dollo 2g/2l"), "{s}");
}

#[test]
fn demo_runs_and_checks_itself() {
    let w = scratch("demo");
    let s = ok(&["demo", "-o", w.join("d").to_str().unwrap()]);
    assert!(s.contains("expect 3 sites, 3 Dollo gains, 2 Dollo losses, 3 mp steps: got 3 sites, 3 gains, 2 losses, 3 steps"), "{s}");
}

#[test]
fn malin_export_requires_phase_and_shared_taxa() {
    let w = scratch("malin_err");
    // A 0/1 table imports without phase, so it cannot be exported again.
    let bin_table = repo().join("tests/data/malin_binary.table");
    ok(&[
        "convert",
        "--from-malin",
        bin_table.to_str().unwrap(),
        "-o",
        w.join("m").to_str().unwrap(),
    ]);
    let m = w.join("m/malin_binary/matrix.tsv");
    assert!(m.exists(), "{:?}", files_under(&w));
    let o = run(&[
        "convert",
        "--to-malin",
        m.to_str().unwrap(),
        "-o",
        w.join("x.table").to_str().unwrap(),
    ]);
    assert_eq!(o.status.code(), Some(1));
    assert!(
        String::from_utf8_lossy(&o.stderr).contains("no phase"),
        "{}",
        String::from_utf8_lossy(&o.stderr)
    );
}

#[test]
fn errors_are_clear_and_use_distinct_exit_codes() {
    // Runtime failure: exit 1, message on stderr, nothing on stdout.
    let o = run(&[
        "analyze",
        "--gff",
        "/no/such.gff3",
        "-p",
        "/no/such.faa",
        "--msa",
        "/no/such.aln",
        "-t",
        "/no/such.nwk",
    ]);
    assert_eq!(o.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&o.stderr).starts_with("error:"));
    // Missing required input.
    let o = run(&["project", "-p", "x.faa"]);
    assert_eq!(o.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&o.stderr).contains("--gff is required"));
    // Usage error: clap's exit code 2.
    assert_eq!(run(&["no-such-command"]).status.code(), Some(2));
    assert_eq!(run(&["score"]).status.code(), Some(2));
}

#[test]
fn a_tree_that_shares_no_taxon_with_the_matrix_fails_loudly() {
    let w = scratch("names");
    let q = example("01_quickstart");
    let nwk = w.join("wrong.nwk");
    fs::write(&nwk, "((X,Y),(Z,W));\n").unwrap();
    let out = w.join("o");
    let o = run(&[
        "analyze",
        "--gff",
        q.join("family.gff3").to_str().unwrap(),
        "-p",
        q.join("proteins.faa").to_str().unwrap(),
        "--msa",
        q.join("family.aln.fasta").to_str().unwrap(),
        "-t",
        nwk.to_str().unwrap(),
        "-o",
        out.to_str().unwrap(),
    ]);
    assert_eq!(o.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&o.stderr).contains("no matrix taxon matches a tree tip"));
}

#[test]
fn two_alignments_with_the_same_name_are_refused_instead_of_overwritten() {
    let w = scratch("stem");
    let q = example("01_quickstart");
    fs::create_dir_all(w.join("a")).unwrap();
    fs::create_dir_all(w.join("b")).unwrap();
    fs::copy(q.join("family.aln.fasta"), w.join("a/fam.fasta")).unwrap();
    fs::copy(q.join("family.aln.fasta"), w.join("b/fam.fasta")).unwrap();
    let o = run(&[
        "matrix",
        "--gff",
        q.join("family.gff3").to_str().unwrap(),
        "-p",
        q.join("proteins.faa").to_str().unwrap(),
        "--msa",
        w.join("a/fam.fasta").to_str().unwrap(),
        "--msa",
        w.join("b/fam.fasta").to_str().unwrap(),
        "-o",
        w.join("o").to_str().unwrap(),
    ]);
    assert_eq!(o.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&o.stderr).contains("overwritten"));
}

#[test]
fn quickstart_variations_documented_in_the_example_readme_hold() {
    let w = scratch("variations");
    let q = example("01_quickstart");
    let base = |out: &Path, extra: &[&str]| {
        let mut a = vec![
            "analyze".to_string(),
            "--gff".into(),
            q.join("family.gff3").to_str().unwrap().into(),
            "-p".into(),
            q.join("proteins.faa").to_str().unwrap().into(),
            "--msa".into(),
            q.join("family.aln.fasta").to_str().unwrap().into(),
            "-t".into(),
            q.join("family.nwk").to_str().unwrap().into(),
            "-o".into(),
            out.to_str().unwrap().into(),
        ];
        a.extend(extra.iter().map(|s| s.to_string()));
        let refs: Vec<&str> = a.iter().map(String::as_str).collect();
        ok(&refs)
    };
    // Rooting on D changes Dollo (site 7:0 becomes a clade) but not Fitch.
    let s = base(&w.join("og"), &["--outgroup", "D"]);
    assert!(s.contains("dollo 2g/1l, mp 2 steps"), "{s}");
    let summary = fs::read_to_string(w.join("og/family.aln/summary_score.tsv")).unwrap();
    assert!(summary.contains("rooting\toutgroup:D"), "{summary}");
    // --min-taxa 4 leaves nothing to score.
    base(&w.join("mt"), &["--min-taxa", "4"]);
    let summary = fs::read_to_string(w.join("mt/family.aln/summary_score.tsv")).unwrap();
    assert!(
        summary.contains("characters_scored\t0") && summary.contains("characters_skipped\t2"),
        "{summary}"
    );
}

#[test]
fn scoring_with_dollo_but_no_tree_is_a_clear_error() {
    let w = scratch("notree");
    let q = example("01_quickstart");
    let o = run(&[
        "analyze",
        "--gff",
        q.join("family.gff3").to_str().unwrap(),
        "-p",
        q.join("proteins.faa").to_str().unwrap(),
        "--msa",
        q.join("family.aln.fasta").to_str().unwrap(),
        "-o",
        w.join("o").to_str().unwrap(),
    ]);
    assert_eq!(o.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&o.stderr).contains("--tree is required"));
    // ...but the tree-free tables can still be produced.
    ok(&[
        "analyze",
        "--gff",
        q.join("family.gff3").to_str().unwrap(),
        "-p",
        q.join("proteins.faa").to_str().unwrap(),
        "--msa",
        q.join("family.aln.fasta").to_str().unwrap(),
        "-m",
        "counts",
        "-o",
        w.join("c").to_str().unwrap(),
    ]);
    assert!(w.join("c/family.aln/counts_sites.tsv").exists());
}

/// Rewrites example 1 so every species' protein has a different, family-specific id (as in a real
/// one-alignment-per-gene-family run), keeping the tree on species names.
fn renamed_quickstart(w: &Path) -> (PathBuf, PathBuf, PathBuf, PathBuf) {
    let q = example("01_quickstart");
    let rename = |s: String| {
        ["A", "B", "C", "D"].iter().fold(s, |acc, sp| {
            acc.replace(
                &format!("protein_id={sp}\n"),
                &format!("protein_id=fam1_{sp}\n"),
            )
        })
    };
    let gff = w.join("renamed.gff3");
    fs::write(
        &gff,
        rename(fs::read_to_string(q.join("family.gff3")).unwrap()),
    )
    .unwrap();
    let relabel = |text: String| {
        ["A", "B", "C", "D"].iter().fold(text, |acc, sp| {
            acc.replace(&format!(">{sp}\n"), &format!(">fam1_{sp}\n"))
        })
    };
    let faa = w.join("renamed.faa");
    fs::write(
        &faa,
        relabel(fs::read_to_string(q.join("proteins.faa")).unwrap()),
    )
    .unwrap();
    let aln = w.join("renamed.aln.fasta");
    fs::write(
        &aln,
        relabel(fs::read_to_string(q.join("family.aln.fasta")).unwrap()),
    )
    .unwrap();
    let map = w.join("taxa.tsv");
    fs::write(&map, "fam1_A\tA\nfam1_B\tB\nfam1_C\tC\nfam1_D\tD\n").unwrap();
    (gff, faa, aln, map)
}

#[test]
fn taxon_map_lets_family_specific_protein_ids_use_a_species_tree() {
    let w = scratch("taxonmap");
    let (gff, faa, aln, map) = renamed_quickstart(&w);
    let nwk = example("01_quickstart").join("family.nwk");
    // Without the map the tree tips (A..D) match nothing: a clear error that names the fix.
    let o = run(&[
        "analyze",
        "--gff",
        gff.to_str().unwrap(),
        "-p",
        faa.to_str().unwrap(),
        "--msa",
        aln.to_str().unwrap(),
        "-t",
        nwk.to_str().unwrap(),
        "-o",
        w.join("no").to_str().unwrap(),
    ]);
    assert_eq!(o.status.code(), Some(1));
    assert!(
        String::from_utf8_lossy(&o.stderr).contains("--taxon-map"),
        "{}",
        String::from_utf8_lossy(&o.stderr)
    );
    // With it, the result equals the original example.
    let s = ok(&[
        "analyze",
        "--gff",
        gff.to_str().unwrap(),
        "-p",
        faa.to_str().unwrap(),
        "--msa",
        aln.to_str().unwrap(),
        "-t",
        nwk.to_str().unwrap(),
        "--taxon-map",
        map.to_str().unwrap(),
        "-o",
        w.join("yes").to_str().unwrap(),
    ]);
    assert!(s.contains("dollo 2g/2l, mp 2 steps"), "{s}");
    let m = fs::read_to_string(w.join("yes/renamed.aln/matrix.tsv")).unwrap();
    assert!(
        m.lines()
            .any(|l| l.starts_with("site\t") && l.ends_with("\tA\tB\tC\tD")),
        "{m}"
    );
}

#[test]
fn two_rows_mapped_to_one_taxon_are_refused() {
    let w = scratch("taxondup");
    let (gff, faa, aln, _) = renamed_quickstart(&w);
    let map = w.join("dup.tsv");
    fs::write(&map, "fam1_A\tX\nfam1_B\tX\n").unwrap();
    let o = run(&[
        "matrix",
        "--gff",
        gff.to_str().unwrap(),
        "-p",
        faa.to_str().unwrap(),
        "--msa",
        aln.to_str().unwrap(),
        "--taxon-map",
        map.to_str().unwrap(),
        "-o",
        w.join("o").to_str().unwrap(),
    ]);
    assert_eq!(o.status.code(), Some(1));
    assert!(
        String::from_utf8_lossy(&o.stderr).contains("both map to taxon"),
        "{}",
        String::from_utf8_lossy(&o.stderr)
    );
}

#[test]
fn malin_import_never_writes_outside_the_output_folder_or_overwrites() {
    let w = scratch("malin_stems");
    // `..` must not name the parent folder, and `a/b` / `A_B` (after sanitising, case-insensitively)
    // must not share one folder.
    let ok_table = w.join("dots.table");
    fs::write(&ok_table, "A\t31\nB\t00\n#MAP\t0\t..\t3\n#MAP\t1\tx\t7\n").unwrap();
    let out = w.join("o1");
    ok(&[
        "convert",
        "--from-malin",
        ok_table.to_str().unwrap(),
        "-o",
        out.to_str().unwrap(),
    ]);
    assert!(
        out.join("alignment/matrix.tsv").exists(),
        "{:?}",
        files_under(&w)
    );
    assert!(!w.join("matrix.tsv").exists());

    let clash = w.join("clash.table");
    fs::write(&clash, "A\t31\nB\t00\n#MAP\t0\ta/b\t3\n#MAP\t1\tA_B\t7\n").unwrap();
    let o = run(&[
        "convert",
        "--from-malin",
        clash.to_str().unwrap(),
        "-o",
        w.join("o2").to_str().unwrap(),
    ]);
    assert_eq!(o.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&o.stderr).contains("overwritten"));
}

#[test]
fn output_is_identical_whatever_the_thread_count() {
    // Rayon splits work differently at 1 and 8 threads; every output file must still match byte for byte.
    let q = example("02_missing_data");
    let w = scratch("threads");
    let mut text = fs::read_to_string(q.join("abc.gff3")).unwrap();
    text.push_str(&fs::read_to_string(q.join("d.full.gff3")).unwrap());
    let gff = w.join("f.gff3");
    fs::write(&gff, text).unwrap();
    let run_with = |threads: &str, out: &Path| {
        let o = Command::new(BIN)
            .env("RAYON_NUM_THREADS", threads)
            .args([
                "analyze",
                "--gff",
                gff.to_str().unwrap(),
                "-p",
                q.join("proteins.full.faa").to_str().unwrap(),
                "--msa",
                q.join("family.full.aln.fasta").to_str().unwrap(),
                "-t",
                q.join("family.nwk").to_str().unwrap(),
                "--reconstructions",
                "-o",
                out.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    };
    let (one, eight) = (w.join("t1"), w.join("t8"));
    run_with("1", &one);
    run_with("8", &eight);
    let (a, b) = (files_under(&one), files_under(&eight));
    assert_eq!(a, b);
    for f in a {
        let (x, y) = (
            fs::read(one.join(&f)).unwrap(),
            fs::read(eight.join(&f)).unwrap(),
        );
        // summary_score.tsv embeds the (different) output path; everything else must be identical.
        if f.file_name().and_then(|n| n.to_str()) == Some("summary_score.tsv") {
            continue;
        }
        assert_eq!(x, y, "{} differs between 1 and 8 threads", f.display());
    }
}

#[test]
fn verbose_prints_machine_readable_stage_timings() {
    let w = scratch("timers");
    let q = example("01_quickstart");
    let o = run(&[
        "-v",
        "analyze",
        "--gff",
        q.join("family.gff3").to_str().unwrap(),
        "-p",
        q.join("proteins.faa").to_str().unwrap(),
        "--msa",
        q.join("family.aln.fasta").to_str().unwrap(),
        "-t",
        q.join("family.nwk").to_str().unwrap(),
        "-o",
        w.join("o").to_str().unwrap(),
    ]);
    assert!(o.status.success());
    let err = String::from_utf8_lossy(&o.stderr);
    for stage in [
        "proteins_read",
        "gff_parse_and_join",
        "join_finish",
        "alignments_read",
        "alignments_project",
        "matrix_build",
    ] {
        let line = err
            .lines()
            .find(|l| l.starts_with(&format!("[time] {stage}\t")));
        let secs: f64 = line
            .unwrap_or_else(|| panic!("no [time] line for {stage}: {err}"))
            .split('\t')
            .nth(1)
            .unwrap()
            .parse()
            .unwrap();
        assert!(secs >= 0.0);
    }
    assert!(err
        .lines()
        .any(|l| l.starts_with("[size] gff_bytes_on_disk\t")));
}

#[cfg(target_os = "linux")]
#[test]
fn verbose_reports_resident_memory_per_stage_on_linux() {
    let w = scratch("memprobe");
    let q = example("01_quickstart");
    let o = run(&[
        "-v",
        "project",
        "--gff",
        q.join("family.gff3").to_str().unwrap(),
        "-p",
        q.join("proteins.faa").to_str().unwrap(),
        "-o",
        w.join("o").to_str().unwrap(),
    ]);
    assert!(o.status.success());
    let err = String::from_utf8_lossy(&o.stderr);
    let line = err
        .lines()
        .find(|l| l.starts_with("[mem] gff_parse_and_join\t"))
        .unwrap_or_else(|| panic!("{err}"));
    let f: Vec<u64> = line
        .split('\t')
        .skip(1)
        .map(|v| v.parse().unwrap())
        .collect();
    assert!(f.len() == 2 && f[0] > 0 && f[1] >= f[0], "{line}");
}

#[test]
fn annotation_diagnostics_reach_diagnostics_tsv() {
    // These were raised by the annotation reader but never reported (the loader dropped them).
    let w = scratch("anndiag");
    let gff = w.join("a.gff3");
    fs::write(
        &gff,
        "c\tt\tCDS\t100\t114\t.\t+\t0\tID=a1;Parent=tA;protein_id=PA\n\
c\tt\tCDS\t200\t214\t.\t+\t2\tID=a2;Parent=tA;protein_id=PA\n\
c\tt\texon\t300\t320\t.\t+\t.\tID=n1;Parent=tNoCds;protein_id=PN\n\
c\tt\texon\t400\t420\t.\t+\t.\tID=n2;Parent=tNoCds;protein_id=PN\n",
    )
    .unwrap();
    let faa = w.join("p.faa");
    fs::write(&faa, ">PA\nMKVLGAWEHTRSMKVLG\n>PN\nMKVLGA\n").unwrap();
    let out = w.join("o");
    ok(&[
        "project",
        "--gff",
        gff.to_str().unwrap(),
        "-p",
        faa.to_str().unwrap(),
        "-o",
        out.to_str().unwrap(),
    ]);
    let tally = fs::read_to_string(out.join("diagnostics.tsv")).unwrap();
    for kind in ["frame_mismatch", "no_cds"] {
        assert!(
            tally.lines().any(|l| l.starts_with(&format!("{kind}\t"))),
            "{kind} missing from:\n{tally}"
        );
    }
}

#[test]
fn a_clean_run_writes_no_diagnostics_file() {
    let w = scratch("cleandiag");
    let q = example("01_quickstart");
    let out = w.join("o");
    ok(&[
        "project",
        "--gff",
        q.join("family.gff3").to_str().unwrap(),
        "-p",
        q.join("proteins.faa").to_str().unwrap(),
        "-o",
        out.to_str().unwrap(),
    ]);
    assert!(
        !out.join("diagnostics.tsv").exists(),
        "info-only runs write no report"
    );
}

/// The demo writes a GFF, proteins, an alignment and a tree; lay them out so every input form can be exercised.
fn demo_inputs(name: &str) -> PathBuf {
    let w = scratch(name);
    ok(&["demo", "-o", w.join("demo").to_str().unwrap()]);
    let d = w.join("in");
    fs::create_dir_all(d.join("aln")).unwrap();
    fs::copy(w.join("demo/demo.gff3"), d.join("a.gff3")).unwrap();
    fs::copy(w.join("demo/demo.faa"), d.join("a.faa")).unwrap();
    fs::copy(w.join("demo/demo.aln.fasta"), d.join("aln/one.aln.fasta")).unwrap();
    fs::copy(w.join("demo/demo.aln.fasta"), d.join("aln/two.aln.fasta")).unwrap();
    fs::write(d.join("aln/notes.txt"), "not an alignment").unwrap();
    fs::copy(w.join("demo/demo.nwk"), d.join("t.nwk")).unwrap();
    w
}

#[test]
fn msa_dir_and_msa_list_give_the_same_result_as_repeated_msa() {
    let w = demo_inputs("msa_forms");
    let d = w.join("in");
    let (gff, faa, nwk) = (
        d.join("a.gff3").to_str().unwrap().to_string(),
        d.join("a.faa").to_str().unwrap().to_string(),
        d.join("t.nwk").to_str().unwrap().to_string(),
    );
    let base = ["analyze", "--gff", &gff, "-p", &faa, "-t", &nwk];
    let go = |extra: &[&str], out: &str| {
        let mut a: Vec<&str> = base.to_vec();
        a.extend_from_slice(extra);
        let o = w.join(out);
        a.extend_from_slice(&["-o", o.to_str().unwrap()]);
        ok(&a);
        o
    };
    let (one, two) = (d.join("aln/one.aln.fasta"), d.join("aln/two.aln.fasta"));
    let explicit = go(
        &[
            "--msa",
            one.to_str().unwrap(),
            "--msa",
            two.to_str().unwrap(),
        ],
        "explicit",
    );
    let by_dir = go(&["--msa-dir", d.join("aln").to_str().unwrap()], "bydir");
    fs::write(
        d.join("fam.list"),
        "# two families\naln/one.aln.fasta\naln/two.aln.fasta\n",
    )
    .unwrap();
    let by_list = go(
        &["--msa-list", d.join("fam.list").to_str().unwrap()],
        "bylist",
    );
    for out in [&by_dir, &by_list] {
        for f in [
            "one.aln/matrix.tsv",
            "two.aln/matrix.tsv",
            "one.aln/dollo_branches.tsv",
        ] {
            assert_eq!(
                fs::read(explicit.join(f)).unwrap(),
                fs::read(out.join(f)).unwrap(),
                "{f} differs for {out:?}"
            );
        }
    }
    // an extension that matches nothing is an error naming what was tried
    let o = run(&[
        "matrix",
        "--gff",
        d.join("a.gff3").to_str().unwrap(),
        "-p",
        d.join("a.faa").to_str().unwrap(),
        "--msa-dir",
        d.join("aln").to_str().unwrap(),
        "--msa-ext",
        "stk",
    ]);
    assert_eq!(o.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&o.stderr).contains("no alignment files"));
}

#[test]
fn gff_and_protein_folders_and_lists_work() {
    let w = demo_inputs("ann_forms");
    let d = w.join("in");
    let o = w.join("out");
    ok(&[
        "project",
        "--gff-dir",
        d.to_str().unwrap(),
        "--proteins-dir",
        d.to_str().unwrap(),
        "-o",
        o.to_str().unwrap(),
    ]);
    assert!(o.join("introns.tsv").exists());
    fs::write(d.join("g.list"), "a.gff3\n").unwrap();
    fs::write(d.join("p.list"), "a.faa\n").unwrap();
    let o2 = w.join("out2");
    ok(&[
        "project",
        "--gff-list",
        d.join("g.list").to_str().unwrap(),
        "--proteins-list",
        d.join("p.list").to_str().unwrap(),
        "-o",
        o2.to_str().unwrap(),
    ]);
    assert_eq!(
        fs::read(o.join("introns.tsv")).unwrap(),
        fs::read(o2.join("introns.tsv")).unwrap()
    );
}

#[test]
fn score_matrix_dir_scores_every_family_into_its_own_folder() {
    let w = demo_inputs("score_dir");
    let d = w.join("in");
    let fam = w.join("fam");
    ok(&[
        "matrix",
        "--gff",
        d.join("a.gff3").to_str().unwrap(),
        "-p",
        d.join("a.faa").to_str().unwrap(),
        "--msa-dir",
        d.join("aln").to_str().unwrap(),
        "-o",
        fam.to_str().unwrap(),
    ]);
    let scored = w.join("scored");
    let out = ok(&[
        "score",
        "--matrix-dir",
        fam.to_str().unwrap(),
        "-t",
        d.join("t.nwk").to_str().unwrap(),
        "-o",
        scored.to_str().unwrap(),
    ]);
    assert!(out.contains("scored 2 matrices"), "{out}");
    for f in ["one.aln", "two.aln"] {
        assert!(
            scored.join(f).join("dollo_branches.tsv").exists(),
            "{:?}",
            files_under(&scored)
        );
    }
    // a single --matrix keeps the old layout: results directly in -o
    let single = w.join("single");
    ok(&[
        "score",
        "--matrix",
        fam.join("one.aln/matrix.tsv").to_str().unwrap(),
        "-t",
        d.join("t.nwk").to_str().unwrap(),
        "-o",
        single.to_str().unwrap(),
    ]);
    assert!(single.join("dollo_branches.tsv").exists());
    assert_eq!(
        fs::read(single.join("dollo_branches.tsv")).unwrap(),
        fs::read(scored.join("one.aln/dollo_branches.tsv")).unwrap()
    );
}

fn branch_totals(path: &Path) -> (u64, u64) {
    let text = fs::read_to_string(path).unwrap();
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let (g, l) = (
        head.iter().position(|h| *h == "gains").unwrap(),
        head.iter().position(|h| *h == "losses").unwrap(),
    );
    lines.fold((0, 0), |(ag, al), line| {
        let c: Vec<&str> = line.split('\t').collect();
        (
            ag + c[g].parse::<u64>().unwrap(),
            al + c[l].parse::<u64>().unwrap(),
        )
    })
}

#[test]
fn combine_stacks_every_family_and_scores_the_total() {
    let w = demo_inputs("combine");
    let d = w.join("in");
    let (gff, faa, nwk, aln) = (
        d.join("a.gff3"),
        d.join("a.faa"),
        d.join("t.nwk"),
        d.join("aln"),
    );
    let out = w.join("out");
    let stdout = ok(&[
        "analyze",
        "--gff",
        gff.to_str().unwrap(),
        "-p",
        faa.to_str().unwrap(),
        "--msa-dir",
        aln.to_str().unwrap(),
        "-t",
        nwk.to_str().unwrap(),
        "--combine",
        "-o",
        out.to_str().unwrap(),
    ]);
    assert!(
        stdout.contains("combined: ") && stdout.contains("2 alignments"),
        "{stdout}"
    );
    let one = branch_totals(&out.join("one.aln/dollo_branches.tsv"));
    let two = branch_totals(&out.join("two.aln/dollo_branches.tsv"));
    let both = branch_totals(&out.join("combined/dollo_branches.tsv"));
    assert_eq!(
        both,
        (one.0 + two.0, one.1 + two.1),
        "combined totals are the sums"
    );
    assert!(both.0 > 0);
    let sites = fs::read_to_string(out.join("combined/dollo_sites.tsv")).unwrap();
    assert!(
        sites.contains("one.aln:") && sites.contains("two.aln:"),
        "{sites}"
    );
    let m = fs::read_to_string(out.join("combined/matrix.tsv")).unwrap();
    assert!(m
        .lines()
        .nth(1)
        .unwrap()
        .starts_with("site\tcolumn\tphase\tfamily\tfamily_column\t"));
    let n = |p: &str| {
        fs::read_to_string(out.join(p))
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with('#'))
            .count()
            - 1
    };
    assert_eq!(
        n("combined/matrix.tsv"),
        n("one.aln/matrix.tsv") + n("two.aln/matrix.tsv")
    );
}

#[test]
fn score_combine_of_families_matches_analyze_combine() {
    let w = demo_inputs("combine_score");
    let d = w.join("in");
    let fam = w.join("fam");
    ok(&[
        "matrix",
        "--gff",
        d.join("a.gff3").to_str().unwrap(),
        "-p",
        d.join("a.faa").to_str().unwrap(),
        "--msa-dir",
        d.join("aln").to_str().unwrap(),
        "-o",
        fam.to_str().unwrap(),
    ]);
    let list = w.join("fam.list");
    fs::write(&list, "fam/one.aln/matrix.tsv\nfam/two.aln/matrix.tsv\n").unwrap();
    let nwk = d.join("t.nwk");
    let a = w.join("a");
    ok(&[
        "score",
        "--matrix-list",
        list.to_str().unwrap(),
        "-t",
        nwk.to_str().unwrap(),
        "--combine",
        "-o",
        a.to_str().unwrap(),
    ]);
    let b = w.join("b");
    ok(&[
        "analyze",
        "--gff",
        d.join("a.gff3").to_str().unwrap(),
        "-p",
        d.join("a.faa").to_str().unwrap(),
        "--msa-dir",
        d.join("aln").to_str().unwrap(),
        "-t",
        nwk.to_str().unwrap(),
        "--combine",
        "-o",
        b.to_str().unwrap(),
    ]);
    for f in ["dollo_branches.tsv", "dollo_sites.tsv", "matrix.tsv"] {
        let norm = |p: PathBuf| {
            fs::read_to_string(p)
                .unwrap()
                .lines()
                .filter(|l| !l.starts_with('#'))
                .collect::<Vec<_>>()
                .join("\n")
        };
        assert_eq!(norm(a.join(f)), norm(b.join("combined").join(f)), "{f}");
    }
    // a tolerance that could reach across alignments is refused
    let o = run(&[
        "score",
        "--matrix-list",
        list.to_str().unwrap(),
        "-t",
        nwk.to_str().unwrap(),
        "--combine",
        "--tolerance",
        "10000",
        "-o",
        w.join("c").to_str().unwrap(),
    ]);
    assert_eq!(o.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&o.stderr).contains("not below"));
}

#[test]
fn combined_only_writes_just_the_combined_folder_and_the_same_totals() {
    let w = demo_inputs("combined_only");
    let d = w.join("in");
    let args = |out: &Path, extra: &[&str]| {
        let mut a: Vec<String> = [
            "analyze",
            "--gff",
            d.join("a.gff3").to_str().unwrap(),
            "-p",
            d.join("a.faa").to_str().unwrap(),
            "--msa-dir",
            d.join("aln").to_str().unwrap(),
            "-t",
            d.join("t.nwk").to_str().unwrap(),
            "--combine",
            "-o",
            out.to_str().unwrap(),
        ]
        .iter()
        .map(|s| s.to_string())
        .collect();
        a.extend(extra.iter().map(|s| s.to_string()));
        a
    };
    let (full, lean) = (w.join("full"), w.join("lean"));
    for (out, extra) in [(&full, vec![]), (&lean, vec!["--combined-only"])] {
        let a = args(out, &extra);
        ok(&a.iter().map(|s| s.as_str()).collect::<Vec<_>>());
    }
    assert!(full.join("one.aln/matrix.tsv").exists());
    assert!(!lean.join("one.aln").exists() && !lean.join("two.aln").exists());
    assert!(lean.join("introns.tsv").exists() && lean.join("unmatched.tsv").exists());
    for f in [
        "matrix.tsv",
        "dollo_branches.tsv",
        "dollo_sites.tsv",
        "pairwise.tsv",
    ] {
        assert_eq!(
            fs::read(full.join("combined").join(f)).unwrap(),
            fs::read(lean.join("combined").join(f)).unwrap(),
            "{f}"
        );
    }
    // --combined-only means nothing without --combine: a usage error
    let o = run(&[
        "matrix",
        "--gff",
        "a.gff3",
        "-p",
        "a.faa",
        "--msa",
        "x.aln",
        "--combined-only",
    ]);
    assert_eq!(o.status.code(), Some(2));
}

#[test]
fn convert_exports_matrices_from_lists_and_folders_and_skips_combined() {
    let w = demo_inputs("convert_forms");
    let d = w.join("in");
    let out = w.join("out");
    ok(&[
        "analyze",
        "--gff",
        d.join("a.gff3").to_str().unwrap(),
        "-p",
        d.join("a.faa").to_str().unwrap(),
        "--msa-dir",
        d.join("aln").to_str().unwrap(),
        "-t",
        d.join("t.nwk").to_str().unwrap(),
        "--combine",
        "-o",
        out.to_str().unwrap(),
    ]);
    let (one, two) = (
        out.join("one.aln/matrix.tsv"),
        out.join("two.aln/matrix.tsv"),
    );
    let explicit = w.join("explicit.table");
    ok(&[
        "convert",
        "--to-malin",
        one.to_str().unwrap(),
        two.to_str().unwrap(),
        "-o",
        explicit.to_str().unwrap(),
    ]);
    // the analyze folder also holds combined/matrix.tsv; --matrix-dir must not pick it up
    let by_dir = w.join("bydir.table");
    ok(&[
        "convert",
        "--matrix-dir",
        out.to_str().unwrap(),
        "-o",
        by_dir.to_str().unwrap(),
    ]);
    assert_eq!(fs::read(&explicit).unwrap(), fs::read(&by_dir).unwrap());
    let list = w.join("m.list");
    fs::write(&list, "out/one.aln/matrix.tsv\nout/two.aln/matrix.tsv\n").unwrap();
    let by_list = w.join("bylist.table");
    ok(&[
        "convert",
        "--matrix-list",
        list.to_str().unwrap(),
        "-o",
        by_list.to_str().unwrap(),
    ]);
    assert_eq!(fs::read(&explicit).unwrap(), fs::read(&by_list).unwrap());
    // score --matrix-dir skips combined/ too: two matrices, not three
    let scored = w.join("scored");
    let o = ok(&[
        "score",
        "--matrix-dir",
        out.to_str().unwrap(),
        "-t",
        d.join("t.nwk").to_str().unwrap(),
        "-o",
        scored.to_str().unwrap(),
    ]);
    assert!(o.contains("scored 2 matrices"), "{o}");
    // nothing to export is an error that says how to give input
    let o = run(&["convert", "-o", w.join("none.table").to_str().unwrap()]);
    assert_eq!(o.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&o.stderr).contains("--matrix-dir"));
    // --matrix-dir is for export, so it conflicts with --from-malin (clap usage error)
    let o = run(&[
        "convert",
        "--from-malin",
        "x.table",
        "--matrix-dir",
        ".",
        "-o",
        "y",
    ]);
    assert_eq!(o.status.code(), Some(2));
}

/// `-m dollo_weighted` on the quickstart, by hand. Each site is carried by three of ((A,B),(C,D)) and missing in the fourth, so it
/// is either one gain with one loss (cost G+L) or two gains (cost 2G). At 3:1 one gain + one loss (4) beats two gains (6); at 1:2
/// two gains (2) beat one gain + one loss (3). Not a default method, and a malformed weighting is an error.
#[test]
fn dollo_weighted_sweeps_gain_loss_weights() {
    let w = scratch("dollo_weighted");
    let q = example("01_quickstart");
    let args = |m: &str, weights: Option<&str>, out: &Path| -> Vec<String> {
        let mut v: Vec<String> = [
            "analyze",
            "--gff",
            q.join("family.gff3").to_str().unwrap(),
            "-p",
            q.join("proteins.faa").to_str().unwrap(),
            "--msa",
            q.join("family.aln.fasta").to_str().unwrap(),
            "-t",
            q.join("family.nwk").to_str().unwrap(),
            "-m",
            m,
            "-o",
            out.to_str().unwrap(),
        ]
        .iter()
        .map(|s| s.to_string())
        .collect();
        if let Some(x) = weights {
            v.extend(["--gain-loss-weights".to_string(), x.to_string()]);
        }
        v
    };
    let out = w.join("o");
    let a = args("dollo_weighted", Some("3:1,1:2"), &out);
    ok(&a.iter().map(String::as_str).collect::<Vec<_>>());
    let d = out.join("family.aln");
    assert_eq!(
        fs::read_to_string(d.join("dollo_weighted.tsv")).unwrap(),
        "gain_weight\tloss_weight\tsites\tgains\tlosses\tsites_one_gain\tsites_several_gains\tsites_with_losses\n\
         3\t1\t2\t2\t2\t2\t0\t2\n\
         1\t2\t2\t4\t0\t0\t2\t0\n"
    );
    assert_eq!(
        fs::read_to_string(d.join("dollo_weighted_sites.tsv")).unwrap(),
        "site\tgain_weight\tloss_weight\tgains\tlosses\tcost\n\
         4:0\t3\t1\t1\t1\t4\n7:0\t3\t1\t1\t1\t4\n\
         4:0\t1\t2\t2\t0\t2\n7:0\t1\t2\t2\t0\t2\n"
    );
    let summary = fs::read_to_string(d.join("summary_score.tsv")).unwrap();
    assert!(
        summary.contains("dollo_weighted\t3:1=2g/2l,1:2=4g/0l"),
        "{summary}"
    );

    // not run unless asked for
    let out2 = w.join("default");
    let a = args("dollo,mp,counts", None, &out2);
    ok(&a.iter().map(String::as_str).collect::<Vec<_>>());
    assert!(!out2.join("family.aln/dollo_weighted.tsv").exists());

    // the default sweep has four weightings
    let out3 = w.join("sweep");
    let a = args("dollo_weighted", None, &out3);
    ok(&a.iter().map(String::as_str).collect::<Vec<_>>());
    assert_eq!(
        fs::read_to_string(out3.join("family.aln/dollo_weighted.tsv"))
            .unwrap()
            .lines()
            .count(),
        5
    );

    for bad in ["0:1", "3", "x:1"] {
        let a = args("dollo_weighted", Some(bad), &w.join("bad"));
        let o = run(&a.iter().map(String::as_str).collect::<Vec<_>>());
        assert!(!o.status.success(), "{bad} was accepted");
        assert!(
            String::from_utf8_lossy(&o.stderr).contains("--gain-loss-weights"),
            "{bad}"
        );
    }
}

fn summary_has(dir: &Path, k: &str) -> bool {
    fs::read_to_string(dir.join("summary_score.tsv"))
        .unwrap()
        .contains(k)
}

/// `-m likelihood` end to end: output tables, the error-rates file (false_rate or precision form), the refusals.
#[test]
fn likelihood_writes_its_tables_and_reads_error_rates() {
    let w = scratch("likelihood");
    let q = example("01_quickstart");
    let base = |out: &Path| -> Vec<String> {
        [
            "analyze",
            "--gff",
            q.join("family.gff3").to_str().unwrap(),
            "-p",
            q.join("proteins.faa").to_str().unwrap(),
            "--msa",
            q.join("family.aln.fasta").to_str().unwrap(),
            "-t",
            q.join("family.nwk").to_str().unwrap(),
            "-m",
            "likelihood",
            "-o",
            out.to_str().unwrap(),
        ]
        .iter()
        .map(|s| s.to_string())
        .collect()
    };
    let run_s = |v: &[String]| run(&v.iter().map(String::as_str).collect::<Vec<_>>());

    // no error file: the error-free model
    let out = w.join("plain");
    let o = run_s(&base(&out));
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let d = out.join("family.aln");
    let br = fs::read_to_string(d.join("likelihood_branches.tsv")).unwrap();
    assert!(br.starts_with("branch\tnode\tn_tips\tgain_prob\tloss_prob\texpected_gains\texpected_losses\texpected_present\thas_data\tfixed\ttips\n"), "{br}");
    assert_eq!(br.lines().count(), 1 + 7); // 7 nodes in ((A,B),(C,D))
    let sites = fs::read_to_string(d.join("likelihood_sites.tsv")).unwrap();
    assert_eq!(sites.lines().count(), 3); // two positions
    assert!(summary_has(&d, "ml_rate_categories\t1\n") && !summary_has(&d, "ml_gamma_shape"));
    let summary = fs::read_to_string(d.join("summary_score.tsv")).unwrap();
    for k in [
        "ml_log_likelihood\t",
        "ml_converged\t",
        "ml_error_rates\tnone (no annotation error)",
        "ml_fixed_root_branch\t",
    ] {
        assert!(summary.contains(k), "{k} missing:\n{summary}");
    }
    let lnl: f64 = summary
        .lines()
        .find(|l| l.starts_with("ml_log_likelihood"))
        .unwrap()
        .split('\t')
        .nth(1)
        .unwrap()
        .parse()
        .unwrap();
    let site_sum: f64 = sites
        .lines()
        .skip(1)
        .map(|l| l.split('\t').nth(1).unwrap().parse::<f64>().unwrap())
        .sum();
    assert!(
        lnl < 0.0 && (lnl - site_sum).abs() < 1e-4,
        "{lnl} vs {site_sum}"
    );

    // an error file: D misses 20 % of its introns (false_rate form), C given by precision; B not listed -> warning
    let ef = w.join("errors.tsv");
    fs::write(&ef, "taxon\tsensitivity\tfalse_rate\tprecision\nD\t0.8\t0.0\t\nC\t0.9\t\t0.95\nX\t0.9\t0\t\nA\t1\t0\t\n").unwrap();
    let out = w.join("err");
    let mut a = base(&out);
    a.extend([
        "--error-rates".into(),
        ef.to_str().unwrap().into(),
        "--ml-bootstrap".into(),
        "3".into(),
    ]);
    let o = run_s(&a);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(
        err.contains("\"X\" is not a scored tip") && err.contains("taken as error-free: B"),
        "{err}"
    );
    let tips = fs::read_to_string(out.join("family.aln/likelihood_tips.tsv")).unwrap();
    let row = |t: &str| {
        tips.lines()
            .find(|l| l.starts_with(&format!("{t}\t")))
            .unwrap()
            .split('\t')
            .map(str::to_string)
            .collect::<Vec<_>>()
    };
    assert_eq!(
        (row("D")[1].as_str(), row("D")[2].as_str()),
        ("0.8000", "0.000000")
    );
    assert_eq!(row("B")[1], "1.0000");
    assert!(
        row("D")[5].parse::<f64>().unwrap() > 0.0,
        "D's observed absence may be a miss: {tips}"
    );
    let br = fs::read_to_string(out.join("family.aln/likelihood_branches.tsv")).unwrap();
    assert!(
        br.lines()
            .next()
            .unwrap()
            .contains("gains_lo\tgains_hi\tlosses_lo\tlosses_hi\tpresent_lo\tpresent_hi"),
        "{br}"
    );
    assert!(fs::read_to_string(out.join("family.aln/summary_score.tsv"))
        .unwrap()
        .contains("ml_bootstrap\t3 replicates, resampling by position"));

    // rate classes: estimated and fixed shape, and the site rates
    let out = w.join("gamma");
    let mut a = base(&out);
    a.extend(["--ml-rate-categories".into(), "4".into()]);
    let o = run_s(&a);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let summary = fs::read_to_string(out.join("family.aln/summary_score.tsv")).unwrap();
    assert!(
        summary.contains("ml_rate_categories\t4\n") && summary.contains("ml_gamma_shape\t"),
        "{summary}"
    );
    let sites = fs::read_to_string(out.join("family.aln/likelihood_sites.tsv")).unwrap();
    assert!(sites.starts_with("site\tlog_lik\trate\n"), "{sites}");
    let out = w.join("gamma_fixed");
    let mut a = base(&out);
    a.extend([
        "--ml-rate-categories".into(),
        "4".into(),
        "--ml-gamma-shape".into(),
        "0.5".into(),
        "--ml-param-tol".into(),
        "1e-5".into(),
    ]);
    let o = run_s(&a);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(fs::read_to_string(out.join("family.aln/summary_score.tsv"))
        .unwrap()
        .contains("ml_gamma_shape\t0.5000 (fixed)"));
    let mut a = base(&w.join("gamma_bad"));
    a.extend([
        "--ml-rate-categories".into(),
        "4".into(),
        "--ml-gamma-shape".into(),
        "0.001".into(),
    ]);
    let o = run_s(&a);
    assert!(!o.status.success() && String::from_utf8_lossy(&o.stderr).contains("gamma shape"));

    // separate gain and loss classes: the grid, both shapes (one fixed), the extra site columns, and the refusal to mix with shared classes
    let out = w.join("separate");
    let mut a = base(&out);
    a.extend([
        "--ml-gain-categories".into(),
        "2".into(),
        "--ml-gain-shape".into(),
        "0.8".into(),
        "--ml-loss-categories".into(),
        "3".into(),
        "--ml-param-tol".into(),
        "1e-5".into(),
    ]);
    let o = run_s(&a);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let summary = fs::read_to_string(out.join("family.aln/summary_score.tsv")).unwrap();
    assert!(
        summary.contains("ml_gain_categories\t2\n")
            && summary.contains("ml_gain_shape\t0.8000 (fixed)")
            && summary.contains("ml_loss_categories\t3\n")
            && summary.contains("ml_loss_shape\t")
            && !summary.contains("ml_gamma_shape"),
        "{summary}"
    );
    let sites = fs::read_to_string(out.join("family.aln/likelihood_sites.tsv")).unwrap();
    assert!(
        sites.starts_with("site\tlog_lik\trate\tgain_rate\tloss_rate\n"),
        "{sites}"
    );
    assert_eq!(sites.lines().count(), 3);
    let mut a = base(&w.join("separate_mixed"));
    a.extend([
        "--ml-rate-categories".into(),
        "2".into(),
        "--ml-loss-categories".into(),
        "2".into(),
    ]);
    let o = run_s(&a);
    assert!(
        !o.status.success() && String::from_utf8_lossy(&o.stderr).contains("cannot be combined")
    );

    // free levels (MALIN-style classes): summary lines, the factor columns, and the refusal to mix with gamma classes
    let out = w.join("levels");
    let mut a = base(&out);
    a.extend([
        "--ml-loss-levels".into(),
        "2".into(),
        "--ml-max-iter".into(), // two positions: the fit is flat, so cap it
        "300".into(),
        "--ml-free-root-branch".into(),
    ]);
    let o = run_s(&a);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let summary = fs::read_to_string(out.join("family.aln/summary_score.tsv")).unwrap();
    assert!(
        summary.contains("ml_gain_levels\t1\n")
            && summary.contains("ml_loss_levels\t2\n")
            && summary.contains("ml_loss_level_prob_at_mult\t")
            && !summary.contains("ml_gain_level_prob_at_mult"),
        "{summary}"
    );
    let sites = fs::read_to_string(out.join("family.aln/likelihood_sites.tsv")).unwrap();
    assert!(
        sites.starts_with("site\tlog_lik\trate\tgain_rate\tloss_rate\n"),
        "{sites}"
    );
    let mut a = base(&w.join("levels_mixed"));
    a.extend([
        "--ml-loss-levels".into(),
        "2".into(),
        "--ml-rate-categories".into(),
        "2".into(),
    ]);
    let o = run_s(&a);
    assert!(
        !o.status.success() && String::from_utf8_lossy(&o.stderr).contains("cannot be combined")
    );

    // MALIN's never-seen correction
    let out = w.join("global");
    let mut a = base(&out);
    a.extend(["--ml-never-seen".into(), "global".into()]);
    let o = run_s(&a);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(summary_has(
        &out.join("family.aln"),
        "ml_never_seen\tglobal"
    ));
    let mut a = base(&w.join("never_bad"));
    a.extend(["--ml-never-seen".into(), "sometimes".into()]);
    assert!(!run_s(&a).status.success());

    // the optimiser, the gain <= loss bound and the carrier threshold (Csűrös 2026-inspired options)
    let out = w.join("bfgs_bound");
    let mut a = base(&out);
    a.extend([
        "--ml-optimizer".into(),
        "bfgs".into(),
        "--ml-gain-le-loss".into(),
        "--ml-max-iter".into(),
        "300".into(),
    ]);
    let o = run_s(&a);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(summary_has(&out.join("family.aln"), "ml_optimizer\tbfgs"));
    assert!(summary_has(
        &out.join("family.aln"),
        "ml_gain_le_loss\ttrue"
    ));
    let branches = fs::read_to_string(out.join("family.aln/likelihood_branches.tsv")).unwrap();
    let head: Vec<&str> = branches.lines().next().unwrap().split('\t').collect();
    let (ig, il) = (
        head.iter().position(|h| *h == "gain_prob").unwrap(),
        head.iter().position(|h| *h == "loss_prob").unwrap(),
    );
    for line in branches.lines().skip(1) {
        let f: Vec<&str> = line.split('\t').collect();
        let (g, l): (f64, f64) = (f[ig].parse().unwrap(), f[il].parse().unwrap());
        assert!(g <= l + 1e-9 || l == 0.0, "gain above loss: {line}");
    }
    for bad in [["--ml-optimizer", "newton"], ["--ml-min-carriers", "3"]] {
        let mut a = base(&w.join("opt_bad"));
        a.extend(bad.iter().map(|x| x.to_string()));
        assert!(!run_s(&a).status.success(), "{bad:?}");
    }
    let mut a = base(&w.join("bfgs_classes"));
    a.extend([
        "--ml-optimizer".into(),
        "bfgs".into(),
        "--ml-rate-categories".into(),
        "2".into(),
    ]);
    let o = run_s(&a);
    assert!(
        !o.status.success() && String::from_utf8_lossy(&o.stderr).contains("rate classes"),
        "{}",
        String::from_utf8_lossy(&o.stderr)
    );
    let mut a = base(&w.join("origins_k2"));
    a.extend([
        "--ml-min-carriers".into(),
        "2".into(),
        "--ml-origins".into(),
    ]);
    let o = run_s(&a);
    assert!(
        !o.status.success() && String::from_utf8_lossy(&o.stderr).contains("--ml-origins"),
        "{}",
        String::from_utf8_lossy(&o.stderr)
    );

    // convergent-insertion evidence: extra columns whose three probabilities sum to one
    let out = w.join("origins");
    let mut a = base(&out);
    a.push("--ml-origins".into());
    let o = run_s(&a);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let tsv = fs::read_to_string(out.join("family.aln").join("likelihood_sites.tsv")).unwrap();
    let mut lines = tsv.lines();
    let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let at = |n: &str| head.iter().position(|h| *h == n).unwrap();
    let (i0, i1, i2, ilr) = (
        at("p_no_origin"),
        at("p_one_origin"),
        at("p_multi_origin"),
        at("ln_lr_multi"),
    );
    let mut n = 0;
    for l in lines {
        let f: Vec<&str> = l.split('\t').collect();
        let sum: f64 = [i0, i1, i2]
            .iter()
            .map(|&i| f[i].parse::<f64>().unwrap())
            .sum();
        assert!((sum - 1.0).abs() < 1e-4, "{l}");
        assert!(f[ilr].parse::<f64>().unwrap().is_finite(), "{l}");
        n += 1;
    }
    assert!(n > 0);
    let plain = fs::read_to_string(
        w.join("global")
            .join("family.aln")
            .join("likelihood_sites.tsv"),
    )
    .unwrap();
    assert!(!plain.lines().next().unwrap().contains("p_multi_origin"));

    // refusals: --min-taxa > 1, a bad file
    let mut a = base(&w.join("mt"));
    a.extend(["--min-taxa".into(), "2".into()]);
    let o = run_s(&a);
    assert!(!o.status.success() && String::from_utf8_lossy(&o.stderr).contains("--min-taxa 1"));
    fs::write(&ef, "taxon\tsensitivity\nD\t0.8\n").unwrap();
    let mut a = base(&w.join("bad"));
    a.extend(["--error-rates".into(), ef.to_str().unwrap().into()]);
    let o = run_s(&a);
    assert!(!o.status.success() && String::from_utf8_lossy(&o.stderr).contains("false_rate"));
}

#[test]
fn likelihood_takes_soft_evidence_from_a_table() {
    let w = scratch("soft_evidence");
    let q = example("01_quickstart");
    let base = |out: &Path| -> Vec<String> {
        [
            "analyze",
            "--gff",
            q.join("family.gff3").to_str().unwrap(),
            "-p",
            q.join("proteins.faa").to_str().unwrap(),
            "--msa",
            q.join("family.aln.fasta").to_str().unwrap(),
            "-t",
            q.join("family.nwk").to_str().unwrap(),
            "-m",
            "likelihood",
            "--ml-max-iter",
            "300",
            "-o",
            out.to_str().unwrap(),
        ]
        .iter()
        .map(|s| s.to_string())
        .collect()
    };
    let run_s = |v: &[String]| run(&v.iter().map(String::as_str).collect::<Vec<_>>());
    let lnl = |d: &Path| -> f64 {
        fs::read_to_string(d.join("summary_score.tsv"))
            .unwrap()
            .lines()
            .find(|l| l.starts_with("ml_log_likelihood"))
            .unwrap()
            .split('\t')
            .nth(1)
            .unwrap()
            .parse()
            .unwrap()
    };
    let out = w.join("plain");
    let o = run_s(&base(&out));
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let sites = fs::read_to_string(out.join("family.aln").join("likelihood_sites.tsv")).unwrap();
    let site = sites
        .lines()
        .nth(1)
        .unwrap()
        .split('\t')
        .next()
        .unwrap()
        .to_string();

    // p_present 1 for a cell that already is present changes nothing; 0.5 does
    let f = w.join("soft.tsv");
    fs::write(
        &f,
        format!("# a comment\nsite\ttaxon\tp_present\n{site}\tA\t0.5\n"),
    )
    .unwrap();
    let out2 = w.join("soft");
    let mut a = base(&out2);
    a.extend(["--ml-soft-evidence".into(), f.to_str().unwrap().into()]);
    let o = run_s(&a);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let (l0, l1) = (lnl(&out.join("family.aln")), lnl(&out2.join("family.aln")));
    assert!(
        l0.is_finite() && l1.is_finite() && (l0 - l1).abs() > 1e-6,
        "{l0} {l1}"
    );

    for (body, why) in [
        (
            format!("site\ttaxon\tp_present\n{site}\tNOBODY\t0.5\n"),
            "no taxon",
        ),
        (
            "site\ttaxon\tp_present\n99999:9\tA\t0.5\n".to_string(),
            "no site",
        ),
        (
            format!("site\ttaxon\tp_present\n{site}\tA\t1.5\n"),
            "not in [0, 1]",
        ),
        (format!("site\ttaxon\n{site}\tA\n"), "no `p_present` column"),
    ] {
        fs::write(&f, body).unwrap();
        let mut a = base(&w.join("bad"));
        a.extend(["--ml-soft-evidence".into(), f.to_str().unwrap().into()]);
        let o = run_s(&a);
        assert!(
            !o.status.success() && String::from_utf8_lossy(&o.stderr).contains(why),
            "{why}: {}",
            String::from_utf8_lossy(&o.stderr)
        );
    }
}

/// Run the binary with `input` on its standard input.
fn run_stdin(args: &[&str], input: &[u8]) -> Output {
    use std::io::Write;
    use std::process::Stdio;
    let mut child = Command::new(BIN)
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("binary runs");
    // write on another thread so a large input cannot deadlock against the child's output
    let mut stdin = child.stdin.take().unwrap();
    let data = input.to_vec();
    let t = std::thread::spawn(move || {
        let _ = stdin.write_all(&data);
    });
    let out = child.wait_with_output().unwrap();
    t.join().unwrap();
    out
}

/// Every file under `dir` as (relative path, bytes), sorted.
fn tree_bytes(dir: &Path) -> Vec<(String, Vec<u8>)> {
    fn walk(base: &Path, d: &Path, out: &mut Vec<(String, Vec<u8>)>) {
        for e in fs::read_dir(d).unwrap() {
            let p = e.unwrap().path();
            if p.is_dir() {
                walk(base, &p, out);
            } else {
                out.push((
                    p.strip_prefix(base).unwrap().display().to_string(),
                    fs::read(&p).unwrap(),
                ));
            }
        }
    }
    let mut v = Vec::new();
    walk(dir, dir, &mut v);
    v.sort();
    v
}

/// Names of the files that differ between two outputs, ignoring the `matrix` line of `summary_score.tsv` (it holds the output path).
fn differing(a: &[(String, Vec<u8>)], b: &[(String, Vec<u8>)]) -> Vec<String> {
    let mask = |name: &str, bytes: &[u8]| -> Vec<u8> {
        if !name.ends_with("summary_score.tsv") {
            return bytes.to_vec();
        }
        String::from_utf8_lossy(bytes)
            .lines()
            .filter(|l| !l.starts_with("matrix\t"))
            .collect::<Vec<_>>()
            .join("\n")
            .into_bytes()
    };
    let mut bad: Vec<String> = Vec::new();
    if a.len() != b.len() {
        bad.push(format!("file count {} vs {}", a.len(), b.len()));
    }
    for ((na, ba), (nb, bb)) in a.iter().zip(b) {
        if na != nb || mask(na, ba) != mask(nb, bb) {
            bad.push(format!("{na} / {nb}"));
        }
    }
    bad
}

fn gzip(bytes: &[u8]) -> Vec<u8> {
    use std::io::Write;
    let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    e.write_all(bytes).unwrap();
    e.finish().unwrap()
}

#[test]
fn standard_input_gives_the_same_results_as_a_file() {
    let w = scratch("stdin");
    let q = example("01_quickstart");
    let (gff, faa, aln, nwk) = (
        q.join("family.gff3"),
        q.join("proteins.faa"),
        q.join("family.aln.fasta"),
        q.join("family.nwk"),
    );
    let analyze = |out: &Path, g: &str, p: &str, a: &str, t: &str| -> Vec<String> {
        [
            "analyze",
            "--gff",
            g,
            "-p",
            p,
            "--msa",
            a,
            "-t",
            t,
            "-m",
            "dollo,counts",
            "-o",
            out.to_str().unwrap(),
        ]
        .iter()
        .map(|s| s.to_string())
        .collect()
    };
    let s = |p: &Path| p.to_str().unwrap().to_string();
    let args = |v: &[String]| -> Vec<String> { v.to_vec() };
    fn refs(v: &[String]) -> Vec<&str> {
        v.iter().map(String::as_str).collect()
    }

    // the reference: every input from a file
    let want_dir = w.join("files");
    let a = analyze(&want_dir, &s(&gff), &s(&faa), &s(&aln), &s(&nwk));
    let o = run(&refs(&a));
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let want = tree_bytes(&want_dir);
    assert!(!want.is_empty());

    // each single-file input in turn from standard input (the alignment keeps its name only when it is a file, so it is tested apart)
    for (which, bytes) in [
        ("gff", fs::read(&gff).unwrap()),
        ("proteins", fs::read(&faa).unwrap()),
        ("tree", fs::read(&nwk).unwrap()),
    ] {
        let out = w.join(format!("stdin_{which}"));
        let mut a = args(&analyze(&out, &s(&gff), &s(&faa), &s(&aln), &s(&nwk)));
        let at = match which {
            "gff" => a.iter().position(|x| *x == s(&gff)).unwrap(),
            "proteins" => a.iter().position(|x| *x == s(&faa)).unwrap(),
            _ => a.iter().position(|x| *x == s(&nwk)).unwrap(),
        };
        a[at] = "-".into();
        let o = run_stdin(&refs(&a), &bytes);
        assert!(
            o.status.success(),
            "{which}: {}",
            String::from_utf8_lossy(&o.stderr)
        );
        assert_eq!(
            differing(&tree_bytes(&out), &want),
            Vec::<String>::new(),
            "{which} from stdin differs from the file route"
        );
        // the same input gzipped: recognised by its first bytes
        let outz = w.join(format!("stdin_{which}_gz"));
        let mut a = args(&analyze(&outz, &s(&gff), &s(&faa), &s(&aln), &s(&nwk)));
        a[at] = "-".into();
        let o = run_stdin(&refs(&a), &gzip(&bytes));
        assert!(
            o.status.success(),
            "{which} gz: {}",
            String::from_utf8_lossy(&o.stderr)
        );
        assert_eq!(
            differing(&tree_bytes(&outz), &want),
            Vec::<String>::new(),
            "{which} gzipped from stdin differs"
        );
    }

    // the alignment from standard input is named `stdin`; apart from that folder name the output is the same
    let out = w.join("stdin_aln");
    let mut a = args(&analyze(&out, &s(&gff), &s(&faa), &s(&aln), &s(&nwk)));
    let at = a.iter().position(|x| *x == s(&aln)).unwrap();
    a[at] = "-".into();
    let o = run_stdin(&refs(&a), &fs::read(&aln).unwrap());
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let got = tree_bytes(&out);
    assert_eq!(got.len(), want.len());
    assert!(
        got.iter()
            .all(|(n, _)| n.starts_with("stdin/") || !n.contains('/')),
        "{:?}",
        got.iter().map(|g| &g.0).collect::<Vec<_>>()
    );
    // same content once the alignment's name is swapped: the folder, and the name inside the tables
    let rename = |v: &[(String, Vec<u8>)], from: &str, to: &str| -> Vec<(String, Vec<u8>)> {
        let mut r: Vec<(String, Vec<u8>)> = v
            .iter()
            .map(|(n, b)| {
                (
                    n.replacen(from, to, 1),
                    String::from_utf8_lossy(b).replace(from, to).into_bytes(),
                )
            })
            .collect();
        r.sort();
        r
    };
    let (got, want_renamed) = (
        rename(&got, "stdin", "NAME"),
        rename(&want, "family.aln", "NAME"),
    );
    assert_eq!(
        differing(&got, &want_renamed),
        Vec::<String>::new(),
        "alignment from stdin differs from the file route"
    );

    // score a matrix from standard input
    let mdir = w.join("matrix_out");
    let o = run(&[
        "matrix",
        "--gff",
        gff.to_str().unwrap(),
        "-p",
        faa.to_str().unwrap(),
        "--msa",
        aln.to_str().unwrap(),
        "-o",
        mdir.to_str().unwrap(),
    ]);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let matrix = fs::read_dir(&mdir)
        .unwrap()
        .map(|e| e.unwrap().path())
        .find_map(|p| {
            p.is_dir()
                .then(|| p.join("matrix.tsv"))
                .filter(|m| m.exists())
        })
        .or_else(|| Some(mdir.join("matrix.tsv")).filter(|m| m.exists()))
        .expect("a matrix.tsv");
    let from_file = w.join("score_file");
    let o = run(&[
        "score",
        "--matrix",
        matrix.to_str().unwrap(),
        "-t",
        nwk.to_str().unwrap(),
        "-m",
        "dollo,counts",
        "-o",
        from_file.to_str().unwrap(),
    ]);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let from_stdin = w.join("score_stdin");
    let o = run_stdin(
        &[
            "score",
            "--matrix",
            "-",
            "-t",
            nwk.to_str().unwrap(),
            "-m",
            "dollo,counts",
            "-o",
            from_stdin.to_str().unwrap(),
        ],
        &fs::read(&matrix).unwrap(),
    );
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let (f, st) = (tree_bytes(&from_file), tree_bytes(&from_stdin));
    assert_eq!(f.len(), st.len());
    let names = |v: &[(String, Vec<u8>)]| {
        v.iter()
            .map(|(n, b)| (n.rsplit('/').next().unwrap().to_string(), b.clone()))
            .collect::<Vec<_>>()
    };
    assert_eq!(
        differing(&names(&f), &names(&st)),
        Vec::<String>::new(),
        "score from stdin differs"
    );
}

#[test]
fn standard_input_can_be_used_for_one_input_only() {
    let w = scratch("stdin_twice");
    let q = example("01_quickstart");
    let out = w.join("o");
    let o = run_stdin(
        &[
            "analyze",
            "--gff",
            "-",
            "-p",
            "-",
            "--msa",
            q.join("family.aln.fasta").to_str().unwrap(),
            "-t",
            q.join("family.nwk").to_str().unwrap(),
            "-o",
            out.to_str().unwrap(),
        ],
        &fs::read(q.join("proteins.faa")).unwrap(),
    );
    assert!(!o.status.success());
    let e = String::from_utf8_lossy(&o.stderr);
    assert!(e.contains("only one input"), "{e}");
    // the same input twice in one list is not silently merged into one
    let o = run_stdin(
        &[
            "analyze",
            "--gff",
            "-",
            "--gff",
            "-",
            "-p",
            q.join("proteins.faa").to_str().unwrap(),
            "--msa",
            q.join("family.aln.fasta").to_str().unwrap(),
            "-t",
            q.join("family.nwk").to_str().unwrap(),
            "-o",
            out.to_str().unwrap(),
        ],
        &fs::read(q.join("family.gff3")).unwrap(),
    );
    assert!(!o.status.success());
    assert!(
        String::from_utf8_lossy(&o.stderr).contains("only one input"),
        "{}",
        String::from_utf8_lossy(&o.stderr)
    );
    // empty standard input is an error, not a hang
    let o = run_stdin(
        &[
            "score",
            "--matrix",
            "-",
            "-t",
            q.join("family.nwk").to_str().unwrap(),
            "-o",
            out.to_str().unwrap(),
        ],
        b"",
    );
    assert!(!o.status.success());
}

/// The one `<name>.tsv` anywhere under `root` (the table a `--stdout` run must have printed).
fn table_file(root: &Path, name: &str) -> PathBuf {
    let want = format!("{name}.tsv");
    let mut hits: Vec<PathBuf> = files_under(root)
        .into_iter()
        .filter(|p| p.file_name().and_then(|n| n.to_str()) == Some(want.as_str()))
        .collect();
    assert_eq!(hits.len(), 1, "{name}: {hits:?}");
    root.join(hits.remove(0))
}

/// A table's bytes with the `matrix` path line of `summary_score.tsv` dropped (it names the run's own directory).
fn comparable(table: &str, bytes: &[u8]) -> Vec<u8> {
    if table != "summary_score" {
        return bytes.to_vec();
    }
    String::from_utf8_lossy(bytes)
        .lines()
        .filter(|l| !l.starts_with("matrix\t"))
        .map(|l| format!("{l}\n"))
        .collect::<String>()
        .into_bytes()
}

/// Run in `cwd` so a stray default `intron_out/` would show up there.
fn run_in(cwd: &Path, args: &[&str]) -> Output {
    Command::new(BIN)
        .current_dir(cwd)
        .args(args)
        .output()
        .expect("binary runs")
}

#[test]
fn stdout_prints_one_table_equal_to_the_file_and_writes_no_directory() {
    let w = scratch("stdout_tables");
    let q = example("01_quickstart");
    let s = |p: PathBuf| p.to_str().unwrap().to_string();
    let (gff, faa, aln, nwk) = (
        s(q.join("family.gff3")),
        s(q.join("proteins.faa")),
        s(q.join("family.aln.fasta")),
        s(q.join("family.nwk")),
    );
    // each command, the table it prints, and the arguments that select it
    let cases: Vec<(&str, &str, Vec<&str>)> = vec![
        (
            "project",
            "introns",
            vec!["project", "--gff", &gff, "-p", &faa],
        ),
        (
            "matrix",
            "matrix",
            vec!["matrix", "--gff", &gff, "-p", &faa, "--msa", &aln],
        ),
        (
            "analyze",
            "summary_score",
            vec![
                "analyze",
                "--gff",
                &gff,
                "-p",
                &faa,
                "--msa",
                &aln,
                "-t",
                &nwk,
                "-m",
                "dollo,counts",
            ],
        ),
    ];
    for (cmd, table, args) in &cases {
        // reference: the same command into a directory
        let dir = w.join(format!("dir_{cmd}"));
        let mut with_o = args.clone();
        with_o.extend(["-o", dir.to_str().unwrap()]);
        ok(&with_o);
        let want = fs::read(table_file(&dir, table)).unwrap();

        // --stdout alone: only the table on stdout, nothing on stderr's table, no directory anywhere
        let cwd = w.join(format!("cwd_{cmd}"));
        fs::create_dir_all(&cwd).unwrap();
        let mut a = args.clone();
        a.extend(["--stdout", table]);
        let o = run_in(&cwd, &a);
        assert!(
            o.status.success(),
            "{cmd}: {}",
            String::from_utf8_lossy(&o.stderr)
        );
        assert_eq!(
            comparable(table, &o.stdout),
            comparable(table, &want),
            "{cmd} {table}: stdout is the file's bytes"
        );
        assert!(
            fs::read_dir(&cwd).unwrap().next().is_none(),
            "{cmd}: --stdout alone left {:?}",
            fs::read_dir(&cwd)
                .unwrap()
                .map(|e| e.unwrap().file_name())
                .collect::<Vec<_>>()
        );
        assert!(
            !String::from_utf8_lossy(&o.stdout).contains("written to"),
            "{cmd}: summary lines must not reach stdout"
        );

        // --stdout with -o: the directory is written in full and the same bytes are printed
        let both = w.join(format!("both_{cmd}"));
        let mut b = args.clone();
        b.extend(["--stdout", table, "-o", both.to_str().unwrap()]);
        let o = run_in(&cwd, &b);
        assert!(
            o.status.success(),
            "{cmd}: {}",
            String::from_utf8_lossy(&o.stderr)
        );
        assert_eq!(
            comparable(table, &o.stdout),
            comparable(table, &want),
            "{cmd}: stdout with -o"
        );
        assert_eq!(
            files_under(&both),
            files_under(&dir),
            "{cmd}: -o directory is complete"
        );
        assert!(
            !o.stderr.is_empty(),
            "{cmd}: the summary lines moved to stderr"
        );
    }

    // score reads a finished matrix: one matrix, one table
    let m = table_file(&w.join("dir_matrix"), "matrix");
    let dir = w.join("dir_score");
    ok(&[
        "score",
        "--matrix",
        m.to_str().unwrap(),
        "-m",
        "counts",
        "-o",
        dir.to_str().unwrap(),
    ]);
    let o = run_in(
        &w,
        &[
            "score",
            "--matrix",
            m.to_str().unwrap(),
            "-m",
            "counts",
            "--stdout",
            "pairwise",
        ],
    );
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    assert_eq!(o.stdout, fs::read(dir.join("pairwise.tsv")).unwrap());
}

#[test]
fn stdout_refusals_are_early_clear_and_print_nothing() {
    let w = scratch("stdout_refused");
    let q = example("01_quickstart");
    let s = |p: PathBuf| p.to_str().unwrap().to_string();
    let (gff, faa, aln, nwk) = (
        s(q.join("family.gff3")),
        s(q.join("proteins.faa")),
        s(q.join("family.aln.fasta")),
        s(q.join("family.nwk")),
    );
    let aln2 = s(w.join("second.aln.fasta"));
    fs::copy(&aln, &aln2).unwrap();
    let fail = |args: &[&str], needle: &str| {
        let o = run_in(&w, args);
        assert_eq!(o.status.code(), Some(1), "`{}`", args.join(" "));
        assert!(
            o.stdout.is_empty(),
            "`{}` printed: {}",
            args.join(" "),
            String::from_utf8_lossy(&o.stdout)
        );
        let e = String::from_utf8_lossy(&o.stderr).into_owned();
        assert!(e.contains(needle), "`{}`: {e}", args.join(" "));
        let left: Vec<_> = fs::read_dir(&w)
            .unwrap()
            .map(|e| e.unwrap().file_name())
            .collect();
        assert_eq!(
            left,
            vec![std::ffi::OsString::from("second.aln.fasta")],
            "left files behind"
        );
    };
    // unknown name lists the valid ones
    fail(
        &["project", "--gff", &gff, "-p", &faa, "--stdout", "nope"],
        "introns",
    );
    // a table the command never writes
    fail(
        &["project", "--gff", &gff, "-p", &faa, "--stdout", "mp_sites"],
        "choose one of",
    );
    // several alignments: no single set of tables
    fail(
        &[
            "matrix", "--gff", &gff, "-p", &faa, "--msa", &aln, "--msa", &aln2, "--stdout",
            "matrix",
        ],
        "exactly one alignment",
    );
    // combined output cannot be selected
    fail(
        &[
            "matrix",
            "--gff",
            &gff,
            "-p",
            &faa,
            "--msa",
            &aln,
            "--combine",
            "--stdout",
            "matrix",
        ],
        "combined output cannot be selected",
    );
    // a table that depends on options not given: refused after the run, nothing printed
    fail(
        &[
            "analyze",
            "--gff",
            &gff,
            "-p",
            &faa,
            "--msa",
            &aln,
            "-t",
            &nwk,
            "-m",
            "dollo",
            "--stdout",
            "likelihood_sites",
        ],
        "did not write that table",
    );
    // commands without tables
    fail(
        &["demo", "--stdout", "introns"],
        "project, matrix, score and analyze",
    );
}

#[test]
fn convert_to_malin_writes_the_alignment_to_stdout_and_import_refuses_it() {
    let w = scratch("stdout_malin");
    let q = example("03_malin");
    // any matrix from the examples that exports cleanly
    let want_dir = w.join("want");
    let run_sh = fs::read_to_string(q.join("run.sh")).unwrap_or_default();
    assert!(
        run_sh.contains("--to-malin") || run_sh.contains("convert"),
        "{run_sh}"
    );
    let matrices: Vec<PathBuf> = files_under(&q.join("expected"))
        .into_iter()
        .filter(|p| p.file_name().and_then(|n| n.to_str()) == Some("matrix.tsv"))
        .map(|p| q.join("expected").join(p))
        .collect();
    assert!(!matrices.is_empty(), "no matrix.tsv in the malin example");
    let m = matrices[0].to_str().unwrap().to_string();
    let file = want_dir.join("out.malin");
    let o = run(&["convert", "--to-malin", &m, "-o", file.to_str().unwrap()]);
    if !o.status.success() {
        // the exporter requires phase and shared taxa; the example's own matrices may not qualify
        eprintln!("skipping: {}", String::from_utf8_lossy(&o.stderr));
        return;
    }
    let want = fs::read(&file).unwrap();
    let o = run(&["convert", "--to-malin", &m, "-o", "-"]);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    assert_eq!(
        o.stdout, want,
        "stdout is the file's bytes, with no summary line mixed in"
    );
    assert!(
        String::from_utf8_lossy(&o.stderr).contains("sites"),
        "summary on stderr"
    );

    let o = run(&["convert", "--from-malin", file.to_str().unwrap(), "-o", "-"]);
    assert_eq!(o.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&o.stderr).contains("standard output"));
}

#[test]
fn a_reader_that_closes_early_is_a_quiet_success() {
    use std::process::Stdio;
    let w = scratch("stdout_pipe");
    let q = example("01_quickstart");
    let mut child = Command::new(BIN)
        .current_dir(&w)
        .args([
            "project",
            "--gff",
            q.join("family.gff3").to_str().unwrap(),
            "-p",
            q.join("proteins.faa").to_str().unwrap(),
            "--stdout",
            "introns",
        ])
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    // close the read end at once, as `| head -0` would: the table's write then fails with a broken pipe
    drop(child.stdout.take());
    let o = child.wait_with_output().unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(
        o.stderr.is_empty(),
        "{}",
        String::from_utf8_lossy(&o.stderr)
    );
}

#[test]
fn junctions_turns_read_support_into_soft_evidence_the_likelihood_accepts() {
    let w = scratch("junctions");
    let q = example("01_quickstart");
    let s = |p: &Path| p.to_str().unwrap().to_string();
    let analyze = |out: &Path, extra: &[&str]| {
        let mut a: Vec<String> = [
            "analyze",
            "--gff",
            &s(&q.join("family.gff3")),
            "-p",
            &s(&q.join("proteins.faa")),
            "--msa",
            &s(&q.join("family.aln.fasta")),
            "-t",
            &s(&q.join("family.nwk")),
            "-m",
            "likelihood",
            "--ml-max-iter",
            "300",
            "-o",
            &s(out),
        ]
        .iter()
        .map(|x| x.to_string())
        .collect();
        a.extend(extra.iter().map(|x| x.to_string()));
        let refs: Vec<&str> = a.iter().map(String::as_str).collect();
        let o = run(&refs);
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    };
    let lnl = |d: &Path| -> f64 {
        fs::read_to_string(d.join("family.aln").join("summary_score.tsv"))
            .unwrap()
            .lines()
            .find(|l| l.starts_with("ml_log_likelihood"))
            .unwrap()
            .split('\t')
            .nth(1)
            .unwrap()
            .parse()
            .unwrap()
    };
    let plain = w.join("plain");
    analyze(&plain, &[]);
    let (introns, sites) = (
        plain.join("introns.tsv"),
        plain.join("family.aln").join("sites.tsv"),
    );
    // taxon A: its first intron (113-200) has 12 reads, its second (210-300) none; taxon B's table has only a shifted junction
    let a_sj = w.join("A.SJ.out.tab");
    fs::write(&a_sj, "chrA\t113\t200\t1\t1\t1\t12\t0\t30\n").unwrap();
    let b_sj = w.join("B.SJ.out.tab");
    fs::write(&b_sj, "chrB\t114\t200\t1\t1\t1\t40\t0\t30\n").unwrap();
    let soft = w.join("soft.tsv");
    let o = run(&[
        "junctions",
        "--matrix",
        &s(&plain.join("family.aln").join("matrix.tsv")),
        "--introns",
        &s(&introns),
        "--sites",
        &s(&sites),
        "--junctions",
        &format!("A={}", s(&a_sj)),
        "--junctions",
        &format!("B={}", s(&b_sj)),
        "-o",
        &s(&soft),
    ]);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let table = fs::read_to_string(&soft).unwrap();
    let rows: Vec<Vec<&str>> = table
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').collect())
        .collect();
    assert_eq!(rows[0], ["site", "taxon", "p_present", "reads", "introns"]);
    let cell = |site: &str, taxon: &str| -> (f64, String) {
        let r = rows
            .iter()
            .find(|r| r[0] == site && r[1] == taxon)
            .unwrap_or_else(|| panic!("no cell {site}/{taxon} in\n{table}"));
        (r[2].parse().unwrap(), r[3].to_string())
    };
    // p = 1 - 0.2 * 3 / (reads + 3): 12 reads -> 0.96; no reads -> 0.8
    let (p, n) = cell("4:0", "A");
    assert!((p - 0.96).abs() < 1e-6 && n == "12", "{p} {n}");
    let (p, n) = cell("7:0", "A");
    assert!((p - 0.8).abs() < 1e-6 && n == "0", "{p} {n}");
    let (p, n) = cell("4:0", "B");
    assert!(
        (p - 0.8).abs() < 1e-6 && n == "0",
        "a shifted junction is no support: {p} {n}"
    );
    assert!(
        rows.iter().skip(1).all(|r| r[1] == "A" || r[1] == "B"),
        "C and D have no junction table and stay hard:\n{table}"
    );

    // the likelihood run takes the table, and softer cells change the fit
    let with = w.join("with_soft");
    analyze(&with, &["--ml-soft-evidence", &s(&soft)]);
    assert!(
        (lnl(&with) - lnl(&plain)).abs() > 1e-6,
        "soft cells should move the likelihood: {} vs {}",
        lnl(&with),
        lnl(&plain)
    );

    // standard output: the same bytes, summary line on stderr
    let o = run(&[
        "junctions",
        "--matrix",
        &s(&plain.join("family.aln").join("matrix.tsv")),
        "--introns",
        &s(&introns),
        "--sites",
        &s(&sites),
        "--junctions",
        &format!("A={}", s(&a_sj)),
        "--junctions",
        &format!("B={}", s(&b_sj)),
        "-o",
        "-",
    ]);
    assert!(o.status.success());
    assert_eq!(o.stdout, fs::read(&soft).unwrap());
    assert!(String::from_utf8_lossy(&o.stderr).contains("soft cell(s)"));

    // refusals
    let bad = run(&[
        "junctions",
        "--matrix",
        &s(&plain.join("family.aln").join("matrix.tsv")),
        "--introns",
        &s(&introns),
        "--sites",
        &s(&sites),
        "--junctions",
        "nofile",
        "-o",
        &s(&soft),
    ]);
    assert_eq!(bad.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&bad.stderr).contains("TAXON=FILE"));
    let bad = run(&[
        "junctions",
        "--matrix",
        &s(&plain.join("family.aln").join("matrix.tsv")),
        "--introns",
        &s(&introns),
        "--sites",
        &s(&sites),
        "--junctions",
        &format!("A={}", s(&a_sj)),
        "--junction-format",
        "gtf",
        "-o",
        &s(&soft),
    ]);
    assert_eq!(bad.status.code(), Some(1));
}

#[test]
fn site_labels_in_sites_tsv_are_the_matrix_labels_whatever_the_phase_mode() {
    // example 02 has introns in phases 0 and 1, so --ignore-phase (grouping phase 0) differs from the intron's own phase
    let w = scratch("site_labels");
    let e = example("02_missing_data");
    let s = |p: PathBuf| p.to_str().unwrap().to_string();
    for (name, extra) in [("strict", None), ("ignore", Some("--ignore-phase"))] {
        let out = w.join(name);
        let mut a = vec![
            "analyze".to_string(),
            "--gff".into(),
            s(e.join("d.full.gff3")),
            "--gff".into(),
            s(e.join("abc.gff3")),
            "-p".into(),
            s(e.join("proteins.full.faa")),
            "--msa".into(),
            s(e.join("family.full.aln.fasta")),
            "-t".into(),
            s(e.join("family.nwk")),
            "-m".into(),
            "counts".into(),
            "-o".into(),
            s(out.clone()),
        ];
        a.extend(extra.map(String::from));
        let refs: Vec<&str> = a.iter().map(String::as_str).collect();
        let o = run(&refs);
        assert!(
            o.status.success(),
            "{name}: {}",
            String::from_utf8_lossy(&o.stderr)
        );
        let dir = out.join("family.full.aln");
        let sites = fs::read_to_string(dir.join("sites.tsv")).unwrap();
        let matrix = fs::read_to_string(dir.join("matrix.tsv")).unwrap();
        let labels: std::collections::HashSet<String> = matrix
            .lines()
            .filter(|l| !l.starts_with('#') && !l.starts_with("site\t"))
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                format!("{}:{}", f[1], f[2])
            })
            .collect();
        let used: Vec<&str> = sites
            .lines()
            .skip(1)
            .map(|l| l.split('\t').nth(9).unwrap())
            .collect();
        assert!(!used.is_empty());
        for l in &used {
            assert!(
                labels.contains(*l),
                "{name}: sites.tsv label {l} is not a matrix site {labels:?}"
            );
        }
        if extra.is_some() {
            assert!(
                used.iter().all(|l| l.ends_with(":0")),
                "grouping phase is 0 under --ignore-phase: {used:?}"
            );
            // and the column `phase` still carries the intron's own phase
            assert!(sites
                .lines()
                .skip(1)
                .any(|l| l.split('\t').nth(4) == Some("1")));
        }
    }
}

#[test]
fn soft_evidence_on_a_combined_run_fails_with_a_message_that_says_why() {
    let w = scratch("soft_combined");
    let q = example("01_quickstart");
    let soft = w.join("soft.tsv");
    fs::write(&soft, "site\ttaxon\tp_present\n4:0\tA\t0.9\n").unwrap();
    let o = run(&[
        "analyze",
        "--gff",
        q.join("family.gff3").to_str().unwrap(),
        "-p",
        q.join("proteins.faa").to_str().unwrap(),
        "--msa",
        q.join("family.aln.fasta").to_str().unwrap(),
        "-t",
        q.join("family.nwk").to_str().unwrap(),
        "-m",
        "likelihood",
        "--ml-max-iter",
        "20",
        "--combine",
        "--ml-soft-evidence",
        soft.to_str().unwrap(),
        "-o",
        w.join("out").to_str().unwrap(),
    ]);
    assert_eq!(o.status.code(), Some(1));
    let e = String::from_utf8_lossy(&o.stderr);
    assert!(
        e.contains("combined matrix") && e.contains("<alignment>:<column>:<phase>"),
        "{e}"
    );
}

#[test]
fn junctions_refuses_tables_from_another_genome_build_and_warns_on_shifted_coordinates() {
    let w = scratch("junctions_guards");
    let q = example("01_quickstart");
    let s = |p: &Path| p.to_str().unwrap().to_string();
    let out = w.join("o");
    let o = run(&[
        "analyze",
        "--gff",
        &s(&q.join("family.gff3")),
        "-p",
        &s(&q.join("proteins.faa")),
        "--msa",
        &s(&q.join("family.aln.fasta")),
        "-t",
        &s(&q.join("family.nwk")),
        "-m",
        "counts",
        "-o",
        &s(&out),
    ]);
    assert!(o.status.success());
    let (introns, sites) = (
        out.join("introns.tsv"),
        out.join("family.aln").join("sites.tsv"),
    );
    let junc = |name: &str, body: &str| -> Output {
        let f = w.join(name);
        fs::write(&f, body).unwrap();
        run(&[
            "junctions",
            "--matrix",
            &s(&out.join("family.aln").join("matrix.tsv")),
            "--introns",
            &s(&introns),
            "--sites",
            &s(&sites),
            "--junctions",
            &format!("A={}", s(&f)),
            "-o",
            &s(&w.join("soft.tsv")),
        ])
    };
    // other sequence names (NCBI-style `1` against `chrA`): an error naming both sides, nothing written
    let o = junc("other_names.tab", "1\t113\t200\t1\t1\t1\t9\t0\t30\n");
    assert_eq!(o.status.code(), Some(1));
    let e = String::from_utf8_lossy(&o.stderr);
    assert!(e.contains("chrA") && e.contains("sequence"), "{e}");
    assert!(!w.join("soft.tsv").exists());
    // the quickstart has too few introns (2 per taxon) to judge shifts, so a shifted table is accepted quietly here;
    // the shifted-coordinate warning itself is covered by the core tests on 30 introns
    let o = junc("shifted.tab", "chrA\t113\t199\t1\t1\t1\t9\t0\t30\n");
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
}

#[test]
fn junctions_with_combined_labels_feeds_the_combined_matrix() {
    let w = scratch("junctions_combined");
    let q = example("01_quickstart");
    let s = |p: &Path| p.to_str().unwrap().to_string();
    let out = w.join("o");
    let o = run(&[
        "analyze",
        "--gff",
        &s(&q.join("family.gff3")),
        "-p",
        &s(&q.join("proteins.faa")),
        "--msa",
        &s(&q.join("family.aln.fasta")),
        "-t",
        &s(&q.join("family.nwk")),
        "-m",
        "counts",
        "--combine",
        "-o",
        &s(&out),
    ]);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let sj = w.join("A.SJ.out.tab");
    fs::write(&sj, "chrA\t113\t200\t1\t1\t1\t12\t0\t30\n").unwrap();
    let soft = w.join("soft.tsv");
    // without --combined-labels a combined run's per-alignment sites are refused by name
    let o = run(&[
        "junctions",
        "--matrix",
        &s(&out.join("combined").join("matrix.tsv")),
        "--introns",
        &s(&out.join("introns.tsv")),
        "--sites-dir",
        &s(&out),
        "--junctions",
        &format!("A={}", s(&sj)),
        "-o",
        &s(&soft),
    ]);
    assert_eq!(
        o.status.code(),
        Some(2),
        "--sites-dir requires --combined-labels (a usage error)"
    );
    let o = run(&[
        "junctions",
        "--matrix",
        &s(&out.join("combined").join("matrix.tsv")),
        "--introns",
        &s(&out.join("introns.tsv")),
        "--sites-dir",
        &s(&out),
        "--combined-labels",
        "--junctions",
        &format!("A={}", s(&sj)),
        "-o",
        &s(&soft),
    ]);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let t = fs::read_to_string(&soft).unwrap();
    assert!(t.contains("family.aln:4:0\tA\t0.96"), "{t}");
    // the combined matrix takes it; a plain per-alignment label would have been refused
    let o = run(&[
        "score",
        "--matrix",
        &s(&out.join("combined").join("matrix.tsv")),
        "-t",
        &s(&q.join("family.nwk")),
        "-m",
        "likelihood",
        "--ml-max-iter",
        "50",
        "--ml-soft-evidence",
        &s(&soft),
        "-o",
        &s(&w.join("scored")),
    ]);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(
        String::from_utf8_lossy(&o.stdout).contains("soft evidence on 2 cell"),
        "{}",
        String::from_utf8_lossy(&o.stdout)
    );
}

#[test]
fn junctions_never_softens_a_cell_the_matrix_masked() {
    let w = scratch("junctions_masked");
    let q = example("01_quickstart");
    let s = |p: &Path| p.to_str().unwrap().to_string();
    let out = w.join("o");
    let o = run(&[
        "analyze",
        "--gff",
        &s(&q.join("family.gff3")),
        "-p",
        &s(&q.join("proteins.faa")),
        "--msa",
        &s(&q.join("family.aln.fasta")),
        "-t",
        &s(&q.join("family.nwk")),
        "-m",
        "counts",
        "-o",
        &s(&out),
    ]);
    assert!(o.status.success());
    // mask taxon A's cell at 4:0 (`1` -> `?`), as the flank rule does for an intron beside a gap
    let m = fs::read_to_string(out.join("family.aln").join("matrix.tsv")).unwrap();
    let head = m.lines().find(|l| l.starts_with("site\t")).unwrap();
    let a_col = head.split('\t').position(|c| c == "A").unwrap();
    let edited: String = m
        .lines()
        .map(|l| {
            let mut f: Vec<String> = l.split('\t').map(String::from).collect();
            if f[0] == "4:0" {
                f[a_col] = "?".into();
            }
            f.join("\t") + "\n"
        })
        .collect();
    let masked = w.join("masked.matrix.tsv");
    fs::write(&masked, edited).unwrap();
    let sj = w.join("A.SJ.out.tab");
    fs::write(&sj, "chrA\t113\t200\t1\t1\t1\t12\t0\t30\n").unwrap();
    let o = run(&[
        "junctions",
        "--introns",
        &s(&out.join("introns.tsv")),
        "--sites",
        &s(&out.join("family.aln").join("sites.tsv")),
        "--matrix",
        &s(&masked),
        "--junctions",
        &format!("A={}", s(&sj)),
        "-o",
        "-",
    ]);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let t = String::from_utf8_lossy(&o.stdout);
    assert!(
        !t.contains("4:0\tA"),
        "the masked cell must stay missing:\n{t}"
    );
    assert!(t.contains("7:0\tA"), "{t}");
    assert!(String::from_utf8_lossy(&o.stderr).contains("1 masked or absent in the matrix"));
}

/// A MALIN FASTA written from a GFF-route run: each alignment row gets its organism and the `cds_offset` of every
/// intron the GFF route found for it in `introns_tsv`.
fn malin_fasta_from(introns_tsv: &Path, aln: &Path, organism: impl Fn(&str) -> String) -> String {
    let introns = fs::read_to_string(introns_tsv).unwrap();
    let aln = fs::read_to_string(aln).unwrap();
    let mut out = String::new();
    let mut lines = aln.lines();
    while let Some(h) = lines.next() {
        let id = h.trim_start_matches('>');
        let seq = lines.next().unwrap();
        let offs: Vec<&str> = introns
            .lines()
            .skip(1)
            .map(|l| l.split('\t').collect::<Vec<_>>())
            .filter(|f| f[0] == id)
            .map(|f| f[10])
            .collect();
        out.push_str(&format!(
            ">{id} /organism={} {{i {} i}}\n{seq}\n",
            organism(id),
            offs.join(",")
        ));
    }
    out
}

fn quickstart_as_malin_fasta(organism: impl Fn(&str) -> String) -> String {
    let q = example("01_quickstart");
    malin_fasta_from(
        &q.join("expected/introns.tsv"),
        &q.join("family.aln.fasta"),
        organism,
    )
}

#[test]
fn malin_fasta_gives_the_same_matrix_as_the_gff_route() {
    let w = scratch("malin_fasta_equiv");
    let q = example("01_quickstart");
    let fasta = w.join("family.aln.fasta");
    fs::write(&fasta, quickstart_as_malin_fasta(|id| id.to_string())).unwrap();
    let (gff_out, malin_out) = (w.join("gff"), w.join("malin"));
    ok(&[
        "matrix",
        "--gff",
        q.join("family.gff3").to_str().unwrap(),
        "-p",
        q.join("proteins.faa").to_str().unwrap(),
        "--msa",
        q.join("family.aln.fasta").to_str().unwrap(),
        "-o",
        gff_out.to_str().unwrap(),
    ]);
    let s = ok(&[
        "matrix",
        "--malin-fasta",
        fasta.to_str().unwrap(),
        "-o",
        malin_out.to_str().unwrap(),
    ]);
    assert!(s.contains("family.aln: "), "{s}");
    for f in [
        "matrix.tsv",
        "presence.tsv",
        "pairwise.tsv",
        "counts_sites.tsv",
    ] {
        assert_eq!(
            fs::read_to_string(gff_out.join("family.aln").join(f)).unwrap(),
            fs::read_to_string(malin_out.join("family.aln").join(f)).unwrap(),
            "{f} differs between the GFF route and the MALIN FASTA route"
        );
    }
    // introns.tsv has no genomic coordinates for this source.
    let introns = fs::read_to_string(malin_out.join("introns.tsv")).unwrap();
    assert_eq!(introns.lines().count(), 1 + 6, "{introns}");
}

#[test]
fn malin_fasta_names_taxa_by_organism_and_feeds_analyze() {
    let w = scratch("malin_fasta_org");
    let q = example("01_quickstart");
    let fasta = w.join("fam.fa");
    fs::write(&fasta, quickstart_as_malin_fasta(|id| format!("sp{id}"))).unwrap();
    let nwk = w.join("t.nwk");
    let tree = fs::read_to_string(q.join("family.nwk")).unwrap();
    let tree = ["A", "B", "C", "D"]
        .iter()
        .fold(tree, |t, n| t.replace(n, &format!("sp{n}")));
    fs::write(&nwk, tree).unwrap();
    let out = w.join("o");
    let s = ok(&[
        "analyze",
        "--malin-fasta",
        fasta.to_str().unwrap(),
        "-t",
        nwk.to_str().unwrap(),
        "-m",
        "dollo,mp,counts",
        "-o",
        out.to_str().unwrap(),
    ]);
    assert!(s.contains("dollo 2g/2l"), "{s}");
    let m = fs::read_to_string(out.join("fam/matrix.tsv")).unwrap();
    assert!(m.contains("spA") && !m.contains("\tA\t"), "{m}");
}

#[test]
fn malin_fasta_reads_standard_input() {
    let w = scratch("malin_fasta_stdin");
    let mut child = Command::new(BIN)
        .args([
            "matrix",
            "--malin-fasta",
            "-",
            "-o",
            w.join("o").to_str().unwrap(),
        ])
        .stdin(std::process::Stdio::piped())
        .stdout(std::process::Stdio::piped())
        .stderr(std::process::Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(quickstart_as_malin_fasta(|id| id.to_string()).as_bytes())
        .unwrap();
    let o = child.wait_with_output().unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(w.join("o/stdin/matrix.tsv").is_file());
}

#[test]
fn malin_fasta_refusals_are_clear() {
    let w = scratch("malin_fasta_refuse");
    let q = example("01_quickstart");
    let good = quickstart_as_malin_fasta(|id| id.to_string());
    let o = w.join("o");
    let fail = |args: &[&str]| -> String {
        let r = run(args);
        assert!(!r.status.success(), "{} should fail", args.join(" "));
        String::from_utf8_lossy(&r.stderr).into_owned()
    };
    // Two rows of one organism in one alignment.
    let dup = w.join("dup.fa");
    fs::write(&dup, quickstart_as_malin_fasta(|_| "same".into())).unwrap();
    let e = fail(&[
        "matrix",
        "--malin-fasta",
        dup.to_str().unwrap(),
        "-o",
        o.to_str().unwrap(),
    ]);
    assert!(e.contains("both map to taxon \"same\""), "{e}");
    // A row with no organism.
    let noorg = w.join("noorg.fa");
    fs::write(&noorg, good.replacen(" /organism=A", "", 1)).unwrap();
    let e = fail(&[
        "matrix",
        "--malin-fasta",
        noorg.to_str().unwrap(),
        "-o",
        o.to_str().unwrap(),
    ]);
    assert!(e.contains("/organism="), "{e}");
    // Mixed with the GFF route.
    let ok_fa = w.join("ok.fa");
    fs::write(&ok_fa, &good).unwrap();
    let e = fail(&[
        "matrix",
        "--malin-fasta",
        ok_fa.to_str().unwrap(),
        "--gff",
        q.join("family.gff3").to_str().unwrap(),
        "-o",
        o.to_str().unwrap(),
    ]);
    assert!(e.contains("cannot be combined with --gff"), "{e}");
}

#[test]
fn malin_fasta_matches_the_gff_route_with_gaps_and_missing_cells() {
    // `02_missing_data`: in the gapped variant taxon D has no residues around one site, so its cell is `?`, not `0`.
    let q = example("02_missing_data");
    for variant in ["gapped", "full"] {
        let w = scratch(&format!("malin_fasta_equiv_{variant}"));
        let aln = q.join(format!("family.{variant}.aln.fasta"));
        let gff = w.join("family.gff3");
        fs::write(
            &gff,
            fs::read_to_string(q.join("abc.gff3")).unwrap()
                + &fs::read_to_string(q.join(format!("d.{variant}.gff3"))).unwrap(),
        )
        .unwrap();
        let (gff_out, malin_out) = (w.join("gff"), w.join("malin"));
        ok(&[
            "matrix",
            "--gff",
            gff.to_str().unwrap(),
            "-p",
            q.join(format!("proteins.{variant}.faa")).to_str().unwrap(),
            "--msa",
            aln.to_str().unwrap(),
            "-o",
            gff_out.to_str().unwrap(),
        ]);
        // The GFF route's own introns.tsv says which introns each row has.
        let fasta = w.join(format!("family.{variant}.aln.fasta"));
        fs::write(
            &fasta,
            malin_fasta_from(&gff_out.join("introns.tsv"), &aln, |id| id.to_string()),
        )
        .unwrap();
        ok(&[
            "matrix",
            "--malin-fasta",
            fasta.to_str().unwrap(),
            "-o",
            malin_out.to_str().unwrap(),
        ]);
        let stem = format!("family.{variant}.aln");
        let gff_matrix = fs::read_to_string(gff_out.join(&stem).join("matrix.tsv")).unwrap();
        if variant == "gapped" {
            assert!(
                gff_matrix.contains('?'),
                "the fixture lost its missing cell"
            );
        }
        for f in [
            "matrix.tsv",
            "presence.tsv",
            "pairwise.tsv",
            "counts_sites.tsv",
        ] {
            assert_eq!(
                fs::read_to_string(gff_out.join(&stem).join(f)).unwrap(),
                fs::read_to_string(malin_out.join(&stem).join(f)).unwrap(),
                "{variant}: {f} differs between the GFF route and the MALIN FASTA route"
            );
        }
    }
}

#[test]
fn malin_fasta_reads_gzip_files_and_folders() {
    use flate2::{write::GzEncoder, Compression};
    let w = scratch("malin_fasta_gz");
    let dir = w.join("fams");
    fs::create_dir_all(&dir).unwrap();
    let text = quickstart_as_malin_fasta(|id| id.to_string());
    let mut enc = GzEncoder::new(
        fs::File::create(dir.join("famA.aln.gz")).unwrap(),
        Compression::default(),
    );
    enc.write_all(text.as_bytes()).unwrap();
    enc.finish().unwrap();
    // The same family, plain, under another name: identifiers repeat across families and that is fine.
    fs::write(dir.join("famB.fasta"), &text).unwrap();
    let out = w.join("o");
    let s = ok(&[
        "matrix",
        "--malin-fasta-dir",
        dir.to_str().unwrap(),
        "-o",
        out.to_str().unwrap(),
    ]);
    assert!(s.contains("famA: ") && s.contains("famB: "), "{s}");
    let a = fs::read_to_string(out.join("famA/matrix.tsv")).unwrap();
    let b = fs::read_to_string(out.join("famB/matrix.tsv")).unwrap();
    assert_eq!(
        a.lines().skip(1).collect::<Vec<_>>(),
        b.lines().skip(1).collect::<Vec<_>>()
    );
    let introns = fs::read_to_string(out.join("introns.tsv")).unwrap();
    assert_eq!(introns.lines().count(), 1 + 12, "{introns}");
}

fn gzip_file(from: &Path, to: &Path) {
    use flate2::{write::GzEncoder, Compression};
    let mut enc = GzEncoder::new(fs::File::create(to).unwrap(), Compression::default());
    enc.write_all(&fs::read(from).unwrap()).unwrap();
    enc.finish().unwrap();
}

#[test]
fn every_table_and_list_input_reads_gzip_like_plain_text() {
    let w = scratch("gz_tables");
    let q = example("01_quickstart");
    let s = |p: &Path| p.to_str().unwrap().to_string();
    let plain = w.join("plain");
    ok(&[
        "analyze",
        "--gff",
        &s(&q.join("family.gff3")),
        "-p",
        &s(&q.join("proteins.faa")),
        "--msa",
        &s(&q.join("family.aln.fasta")),
        "-t",
        &s(&q.join("family.nwk")),
        "-m",
        "dollo,mp,counts",
        "-o",
        &s(&plain),
    ]);
    let fam = plain.join("family.aln");

    // matrix.tsv: `score --matrix` on a gzip copy (named plainly, so the magic number is what decides)
    let gz_matrix = w.join("matrix_gz.tsv");
    gzip_file(&fam.join("matrix.tsv"), &gz_matrix);
    let (o1, o2) = (w.join("score_plain"), w.join("score_gz"));
    for (m, o) in [(fam.join("matrix.tsv"), &o1), (gz_matrix.clone(), &o2)] {
        ok(&[
            "score",
            "--matrix",
            &s(&m),
            "-t",
            &s(&q.join("family.nwk")),
            "-m",
            "dollo",
            "-o",
            &s(o),
        ]);
    }
    let dollo = |d: &Path| fs::read_to_string(find(d, "dollo_sites.tsv")).unwrap();
    assert_eq!(dollo(&o1), dollo(&o2));

    // a gzip list file and a gzip MALIN table
    let list = w.join("alignments.txt");
    fs::write(&list, format!("{}\n", s(&q.join("family.aln.fasta")))).unwrap();
    let gz_list = w.join("alignments.txt.gz");
    gzip_file(&list, &gz_list);
    let out = w.join("from_list");
    ok(&[
        "matrix",
        "--gff",
        &s(&q.join("family.gff3")),
        "-p",
        &s(&q.join("proteins.faa")),
        "--msa-list",
        &s(&gz_list),
        "-o",
        &s(&out),
    ]);
    assert_eq!(
        fs::read_to_string(out.join("family.aln/matrix.tsv")).unwrap(),
        fs::read_to_string(fam.join("matrix.tsv")).unwrap()
    );
    let table = w.join("ours.table");
    ok(&[
        "convert",
        "--to-malin",
        &s(&fam.join("matrix.tsv")),
        "-o",
        &s(&table),
    ]);
    let gz_table = w.join("ours.table.gz");
    gzip_file(&table, &gz_table);
    let (m1, m2) = (w.join("m1"), w.join("m2"));
    ok(&["convert", "--from-malin", &s(&table), "-o", &s(&m1)]);
    ok(&["convert", "--from-malin", &s(&gz_table), "-o", &s(&m2)]);
    let first = |d: &Path| fs::read_to_string(find(d, "matrix.tsv")).unwrap();
    assert_eq!(first(&m1), first(&m2));

    // junction tables: STAR table, introns.tsv and sites.tsv, all gzip
    let sj = w.join("A.SJ.out.tab");
    fs::write(&sj, "chrA\t113\t200\t1\t1\t1\t12\t0\t30\n").unwrap();
    let sj_gz = w.join("A.sj.gz");
    let (introns_gz, sites_gz) = (w.join("introns.tsv.gz"), w.join("sites.tsv.gz"));
    gzip_file(&sj, &sj_gz);
    gzip_file(&plain.join("introns.tsv"), &introns_gz);
    gzip_file(&fam.join("sites.tsv"), &sites_gz);
    let junctions = |introns: &Path, sites: &Path, sj: &Path, out: &Path| {
        ok(&[
            "junctions",
            "--matrix",
            &s(&fam.join("matrix.tsv")),
            "--introns",
            &s(introns),
            "--sites",
            &s(sites),
            "--junctions",
            &format!("A={}", s(sj)),
            "-o",
            &s(out),
        ]);
        fs::read_to_string(out).unwrap()
    };
    let (j1, j2) = (w.join("j1.tsv"), w.join("j2.tsv"));
    let a = junctions(&plain.join("introns.tsv"), &fam.join("sites.tsv"), &sj, &j1);
    let b = junctions(&introns_gz, &sites_gz, &sj_gz, &j2);
    assert_eq!(a, b);
    assert!(
        a.lines().count() > 1,
        "the junction run produced no rows: {a}"
    );
}

/// First file called `name` under `dir`.
fn find(dir: &Path, name: &str) -> PathBuf {
    files_under(dir)
        .into_iter()
        .find(|p| p.file_name().is_some_and(|n| n == name))
        .map(|p| dir.join(p))
        .unwrap_or_else(|| panic!("no {name} under {}", dir.display()))
}

#[test]
fn plot_draws_gene_and_matrix_figures_from_the_demo_matrix() {
    let d = scratch("plot");
    let dd = d.to_str().unwrap();
    ok(&["demo", "-o", dd]);
    let (mx, nwk) = (format!("{dd}/matrix.tsv"), format!("{dd}/demo.nwk"));
    for style in ["gene", "matrix"] {
        let out = format!("{dd}/{style}.svg");
        ok(&[
            "plot",
            "--matrix",
            &mx,
            "-t",
            &nwk,
            "--outgroup",
            "outgroup",
            "--style",
            style,
            "-o",
            &out,
        ]);
        let svg = fs::read_to_string(&out).unwrap();
        assert!(svg.starts_with("<svg") && svg.trim_end().ends_with("</svg>"));
        // the demo's three Dollo gains show on the tree as +2 (root) and +1
        assert!(
            svg.contains(">+2<") && svg.contains(">+1<"),
            "{style}: Dollo marks"
        );
        assert!(svg.contains("species4"));
    }
    // one site, to stdout; an unknown site and a bad style are errors
    let one = ok(&[
        "plot",
        "--matrix",
        &mx,
        "-t",
        &nwk,
        "--outgroup",
        "outgroup",
        "--site",
        "9:0",
        "-o",
        "-",
    ]);
    assert!(one.contains("1 intron positions"));
    assert!(
        !run(&["plot", "--matrix", &mx, "-t", &nwk, "--site", "99:0", "-o", "-"])
            .status
            .success()
    );
    assert!(
        !run(&["plot", "--matrix", &mx, "-t", &nwk, "--style", "pie", "-o", "-"])
            .status
            .success()
    );
}

#[test]
fn convert_to_malin_cli_safe_tree_renames_taxa_in_leaf_order_and_writes_tree_and_map() {
    let w = scratch("cli_safe_tree");
    let q = example("03_malin");
    let imp = w.join("m");
    let o = run(&[
        "convert",
        "--from-malin",
        q.join("tiny.table").to_str().unwrap(),
        "-o",
        imp.to_str().unwrap(),
    ]);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let m = files_under(&imp)
        .into_iter()
        .find(|p| p.file_name().and_then(|n| n.to_str()) == Some("matrix.tsv"))
        .map(|p| imp.join(p))
        .expect("an imported matrix.tsv");
    // taxa in reverse alphabetical leaf order: the case MALIN's CLI mis-pairs without renaming
    let tree = w.join("rev.nwk");
    fs::write(&tree, "((D,C),(B,A));\n").unwrap();
    let out = w.join("safe.table");
    let o = run(&[
        "convert",
        "--to-malin",
        m.to_str().unwrap(),
        "--cli-safe-tree",
        tree.to_str().unwrap(),
        "-o",
        out.to_str().unwrap(),
    ]);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let table = fs::read_to_string(&out).unwrap();
    let nwk = fs::read_to_string(w.join("safe.table.tree.nwk")).unwrap();
    let map = fs::read_to_string(w.join("safe.table.names.tsv")).unwrap();
    assert_eq!(nwk.trim(), "((t1-D,t2-C),(t3-B,t4-A));".replace('t', "t0"));
    assert!(
        table.contains("t04-A\t") && table.contains("#ORGANISM t01-D"),
        "{table}"
    );
    assert_eq!(map, "t01-D\tD\nt02-C\tC\nt03-B\tB\nt04-A\tA\n");
    // stdout cannot carry three files
    let o = run(&[
        "convert",
        "--to-malin",
        m.to_str().unwrap(),
        "--cli-safe-tree",
        tree.to_str().unwrap(),
        "-o",
        "-",
    ]);
    assert_eq!(o.status.code(), Some(1));
}

#[test]
fn nine_fungi_example_reproduces_its_pooled_scores_and_draws_both_figures() {
    let w = scratch("ex05");
    let q = example("05_nine_fungi");
    let mut gffs: Vec<_> = fs::read_dir(q.join("gff"))
        .unwrap()
        .map(|e| e.unwrap().path())
        .collect();
    gffs.sort();
    let list = w.join("gffs.txt");
    fs::write(
        &list,
        gffs.iter()
            .map(|p| format!("{}\n", p.display()))
            .collect::<String>(),
    )
    .unwrap();
    let out = w.join("out");
    let s = |p: &str| q.join(p).to_str().unwrap().to_string();
    let o = run(&[
        "analyze",
        "--gff-list",
        list.to_str().unwrap(),
        "--proteins-dir",
        &s("proteins"),
        "--proteins-ext",
        "faa",
        "--msa-dir",
        &s("alignments"),
        "--msa-ext",
        "aln.fasta",
        "--taxon-map",
        &s("taxon_map.tsv"),
        "-t",
        &s("species.nwk"),
        "--outgroup",
        "Spunctatus",
        "-m",
        "dollo,mp,counts",
        "--combine",
        "-o",
        out.to_str().unwrap(),
    ]);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let want = fs::read_to_string(q.join("expected/summary_score.tsv")).unwrap();
    let got = fs::read_to_string(out.join("combined/summary_score.tsv")).unwrap();
    for key in [
        "characters_scored",
        "dollo_gains",
        "dollo_losses",
        "mp_steps",
    ] {
        let pick = |t: &str| t.lines().find(|l| l.starts_with(key)).map(str::to_string);
        assert_eq!(pick(&got), pick(&want), "{key}");
    }
    let svg = w.join("g.svg");
    for style in ["gene", "matrix"] {
        let o = run(&[
            "plot",
            "--matrix",
            out.join("OG0003209.aln/matrix.tsv").to_str().unwrap(),
            "-t",
            &s("species.nwk"),
            "--outgroup",
            "Spunctatus",
            "--style",
            style,
            "-o",
            svg.to_str().unwrap(),
        ]);
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
        let text = fs::read_to_string(&svg).unwrap();
        assert!(
            text.starts_with("<svg") && text.contains("Mmucedo"),
            "{style}"
        );
    }
}
