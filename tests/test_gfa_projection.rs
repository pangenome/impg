use std::path::PathBuf;
use std::process::Command;

use impg::commands::genotype::{GraphContributionModel, GraphFeatureIdMode};
use impg::projection::converter::{
    project_gaf_to_gfa, GfaProjectionConfig, GfaProjectionOutputFormat,
};

fn impg_binary() -> Option<PathBuf> {
    // The binary cargo built for this test run
    Some(PathBuf::from(env!("CARGO_BIN_EXE_impg")))
}

fn tiny_graph() -> &'static str {
    "\
H\tVN:Z:1.0
S\t1\tA
S\t2\tC
S\t3\tG
S\t4\tT
P\th1\t1+,2+,4+\t*
P\th2\t1+,3+,4+\t*
"
}

#[test]
fn gfa_gaf_projection_writes_expected_counts_metadata_and_repeated_visit_debug() {
    let dir = tempfile::tempdir().unwrap();
    let graph = dir.path().join("locus.gfa");
    let gaf = dir.path().join("reads.gaf");
    let projection = dir.path().join("sample.gfa.proj");
    std::fs::write(&graph, tiny_graph()).unwrap();
    std::fs::write(
        &gaf,
        "\
read_repeat\t3\t0\t3\t+\t>1>2>1\t3\t0\t3\t3\t3\t60
read_alt\t3\t0\t3\t+\t>1>3>4\t3\t0\t3\t3\t3\t60
",
    )
    .unwrap();

    let summary = project_gaf_to_gfa(&GfaProjectionConfig {
        gfa_path: &graph,
        gaf_path: &gaf,
        output_path: &projection,
        output_format: GfaProjectionOutputFormat::ProjectionBundle,
        feature_id_mode: GraphFeatureIdMode::SegmentName,
        contribution_model: GraphContributionModel::Raw,
        read_contributions_path: None,
        weight_queries: false,
        len_scale: false,
    })
    .unwrap();

    assert_eq!(summary.feature_space, "gfa-segment");
    assert_eq!(summary.feature_id_mode, "segment-name");
    assert_eq!(summary.contribution_model, "raw");
    assert_eq!(summary.nonzero_features, 4);
    assert_eq!(summary.retained_records, 2);
    assert!(summary.graph_id.starts_with("gfa-fnv1a64:"));

    let pack = std::fs::read_to_string(projection.join("sample.pack.tsv")).unwrap();
    assert!(pack.contains("#feature_space\tgfa-segment"), "{pack}");
    assert!(
        pack.contains(&format!("#graph_id\t{}", summary.graph_id)),
        "{pack}"
    );
    assert!(pack.contains("#feature_id_mode\tsegment-name"), "{pack}");
    assert!(pack.contains("#graph_contribution_model\traw"), "{pack}");
    assert!(pack.contains("1\t3\n"), "{pack}");
    assert!(pack.contains("2\t1\n"), "{pack}");
    assert!(pack.contains("3\t1\n"), "{pack}");
    assert!(pack.contains("4\t1\n"), "{pack}");

    let debug = std::fs::read_to_string(projection.join("read-contributions.tsv")).unwrap();
    assert!(
        debug.contains(
            "read_repeat\t1\t3\t1\t+\t1\t2\t1\trepeated visit 2 to segment in read; counted again"
        ),
        "{debug}"
    );

    let manifest = std::fs::read_to_string(projection.join("manifest.json")).unwrap();
    assert!(
        manifest.contains("\"projection_method\": \"gaf-to-gfa\""),
        "{manifest}"
    );
    assert!(
        manifest.contains(&format!("\"graph_id\": \"{}\"", summary.graph_id)),
        "{manifest}"
    );
}

#[test]
fn gfa_gaf_projection_rejects_unknown_gaf_segments() {
    let dir = tempfile::tempdir().unwrap();
    let graph = dir.path().join("locus.gfa");
    let gaf = dir.path().join("reads.gaf");
    let pack = dir.path().join("sample.pack.tsv");
    std::fs::write(&graph, tiny_graph()).unwrap();
    std::fs::write(
        &gaf,
        "read_bad\t3\t0\t3\t+\t>1>missing>4\t3\t0\t3\t3\t3\t60\n",
    )
    .unwrap();

    let err = project_gaf_to_gfa(&GfaProjectionConfig {
        gfa_path: &graph,
        gaf_path: &gaf,
        output_path: &pack,
        output_format: GfaProjectionOutputFormat::PackTsv,
        feature_id_mode: GraphFeatureIdMode::SegmentName,
        contribution_model: GraphContributionModel::Raw,
        read_contributions_path: None,
        weight_queries: false,
        len_scale: false,
    })
    .unwrap_err();

    assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);
    assert!(
        err.to_string()
            .contains("GAF line 1 references unknown GFA segment 'missing'"),
        "{err}"
    );
}

#[test]
fn project_cli_bundle_can_feed_graph_genotype_without_pack_feature_space_override() {
    let Some(bin) = impg_binary() else {
        eprintln!("SKIP: impg binary not built");
        return;
    };
    let dir = tempfile::tempdir().unwrap();
    let graph = dir.path().join("locus.gfa");
    let gaf = dir.path().join("reads.gaf");
    let projection = dir.path().join("sample.gfa.proj");
    std::fs::write(&graph, tiny_graph()).unwrap();
    std::fs::write(
        &gaf,
        "\
@HD\tVN:Z:1.0
read_h1\t3\t0\t3\t+\t>1>2>4\t3\t0\t3\t3\t3\t60
read_h2\t3\t0\t3\t+\t1+,3+,4+\t3\t0\t3\t3\t3\t60
",
    )
    .unwrap();
    let report = dir.path().join("report.tsv");

    let project_output = Command::new(&bin)
        .args([
            "project",
            "--gfa",
            graph.to_str().unwrap(),
            "--gaf",
            gaf.to_str().unwrap(),
            "-O",
            projection.to_str().unwrap(),
            "--graph-feature-id-mode",
            "segment-name",
        ])
        .output()
        .expect("failed to run impg project");
    assert!(
        project_output.status.success(),
        "impg project failed: {}",
        String::from_utf8_lossy(&project_output.stderr)
    );

    let genotype_output = Command::new(&bin)
        .args([
            "genotype",
            "-a",
            graph.to_str().unwrap(),
            "--proj",
            projection.to_str().unwrap(),
            "--graph-feature-id-mode",
            "segment-name",
            "--ploidy",
            "2",
            "--top-n",
            "1",
            // COSIGT's mask needs a path over 100 bp
            "--node-mask",
            "none",
            "--emit-report",
            report.to_str().unwrap(),
        ])
        .output()
        .expect("failed to run impg genotype -a GFA --proj");
    assert!(
        genotype_output.status.success(),
        "impg genotype -a GFA --proj failed: {}",
        String::from_utf8_lossy(&genotype_output.stderr)
    );
    let stdout = String::from_utf8_lossy(&genotype_output.stdout);
    assert!(stdout.contains("#feature_space\tgfa-segment"), "{stdout}");
    assert!(
        stdout
            .lines()
            .any(|line| line.starts_with("1\t0\t.\t.\t.\tcos\t2\t") && line.contains("\th1,h2\t")),
        "{stdout}"
    );
    let report = std::fs::read_to_string(report).unwrap();
    assert!(report.contains("\t>3>4\t0\t1.000000000\n"), "{report}");
}

/// The rows are written as they are made: a failed run must not leave a
/// truncated table under the final name.
#[test]
fn gfa_gaf_projection_failure_leaves_no_read_contributions_file() {
    let dir = tempfile::tempdir().unwrap();
    let graph = dir.path().join("locus.gfa");
    let gaf = dir.path().join("reads.gaf");
    let debug = dir.path().join("contributions.tsv");
    std::fs::write(&graph, tiny_graph()).unwrap();
    std::fs::write(
        &gaf,
        "read_ok\t3\t0\t3\t+\t>1>2>4\t3\t0\t3\t3\t3\t60\nread_bad\t3\t0\t3\t+\t>1>9>4\t3\t0\t3\t3\t3\t60\n",
    )
    .unwrap();
    let err = project_gaf_to_gfa(&GfaProjectionConfig {
        gfa_path: &graph,
        gaf_path: &gaf,
        output_path: &dir.path().join("pack.tsv"),
        output_format: GfaProjectionOutputFormat::PackTsv,
        feature_id_mode: GraphFeatureIdMode::SegmentName,
        contribution_model: GraphContributionModel::Raw,
        read_contributions_path: Some(&debug),
        weight_queries: false,
        len_scale: false,
    })
    .err()
    .unwrap();
    assert!(err.to_string().contains("unknown GFA segment '9'"), "{err}");
    assert!(!debug.exists(), "a failed run left {}", debug.display());
    let leftovers: Vec<_> = std::fs::read_dir(dir.path())
        .unwrap()
        .filter_map(|e| e.ok())
        .filter(|e| e.file_name().to_string_lossy().starts_with(".read-contributions."))
        .collect();
    assert!(leftovers.is_empty(), "temporary tables left: {leftovers:?}");
}

/// The temporary table had the fixed name `<table>.tmp`: with the GAF named
/// `reads.tsv.tmp` and the table `reads.tsv`, it truncated the input, renamed
/// it and the run ended with success and zero records.
#[test]
fn gfa_gaf_projection_never_truncates_its_input() {
    let dir = tempfile::tempdir().unwrap();
    let graph = dir.path().join("locus.gfa");
    let gaf = dir.path().join("reads.tsv.tmp");
    let debug = dir.path().join("reads.tsv");
    let reads = "read_ok\t3\t0\t3\t+\t>1>2>4\t3\t0\t3\t3\t3\t60\nread_alt\t3\t0\t3\t+\t>1>3>4\t3\t0\t3\t3\t3\t60\n";
    std::fs::write(&graph, tiny_graph()).unwrap();
    std::fs::write(&gaf, reads).unwrap();
    let config = |table: &std::path::Path| {
        project_gaf_to_gfa(&GfaProjectionConfig {
            gfa_path: &graph,
            gaf_path: &gaf,
            output_path: &dir.path().join("pack.tsv"),
            output_format: GfaProjectionOutputFormat::PackTsv,
            feature_id_mode: GraphFeatureIdMode::SegmentName,
            contribution_model: GraphContributionModel::Raw,
            read_contributions_path: Some(table),
            weight_queries: false,
            len_scale: false,
        })
    };
    let summary = config(&debug).unwrap();
    assert_eq!(summary.retained_records, 2);
    assert_eq!(std::fs::read_to_string(&gaf).unwrap(), reads, "the input GAF changed");
    // A table that is an input of the run is refused
    let err = config(&gaf).err().unwrap();
    assert!(err.to_string().contains("is an input of this run"), "{err}");
    assert_eq!(std::fs::read_to_string(&gaf).unwrap(), reads, "the input GAF changed");
}

#[test]
fn gfa_gaf_projection_weight_queries_divides_bases_by_records_per_query_key() {
    let dir = tempfile::tempdir().unwrap();
    let graph = dir.path().join("locus.gfa");
    let gaf = dir.path().join("reads.gaf");
    let pack = dir.path().join("sample.pack.tsv");
    std::fs::write(&graph, tiny_graph()).unwrap();
    // a giraffe '@' header; read_x 0-3 has two records (weight 1/2 each), read_y 0-2 one record over 1 and 2 only
    std::fs::write(
        &gaf,
        "@HD\tVN:1.5\nread_x\t3\t0\t3\t+\t>1>2>4\t3\t0\t3\t3\t3\t60\nread_x\t3\t0\t3\t+\t>1>3>4\t3\t0\t3\t3\t3\t60\nread_y\t2\t0\t2\t+\t>1>2>4\t3\t0\t2\t2\t2\t60\n",
    )
    .unwrap();
    project_gaf_to_gfa(&GfaProjectionConfig {
        gfa_path: &graph,
        gaf_path: &gaf,
        output_path: &pack,
        output_format: GfaProjectionOutputFormat::PackTsv,
        feature_id_mode: GraphFeatureIdMode::SegmentName,
        contribution_model: GraphContributionModel::LengthNormalized,
        read_contributions_path: None,
        weight_queries: true,
        len_scale: false,
    })
    .unwrap();
    let text = std::fs::read_to_string(&pack).unwrap();
    assert!(text.contains("#node_id\tcount\tweighted_bp\n1\t3\t2\n2\t2\t1.5\n3\t1\t0.5\n4\t2\t1\n"), "{text}");
    // gafpack -w and gafpack -w -l -c
    let out = dir.path().join("gafpack.tsv");
    for (format, len_scale, expected) in [
        (GfaProjectionOutputFormat::Gafpack, false, format!("#sample\tnode.1\tnode.2\tnode.3\tnode.4\n{}\t2\t1.5\t0.5\t1\n", gaf.display())),
        (GfaProjectionOutputFormat::GafpackColumn, true, format!("##sample: {}\n#coverage\n2\n1.5\n0.5\n1\n", gaf.display())),
    ] {
        project_gaf_to_gfa(&GfaProjectionConfig {
            gfa_path: &graph,
            gaf_path: &gaf,
            output_path: &out,
            output_format: format,
            feature_id_mode: GraphFeatureIdMode::SegmentName,
            contribution_model: GraphContributionModel::Raw,
            read_contributions_path: None,
            weight_queries: true,
            len_scale,
        })
        .unwrap();
        assert_eq!(std::fs::read_to_string(&out).unwrap(), expected);
    }
}
