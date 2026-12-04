use std::io::Write;
use trivoroboost::graph::delaunay_graph;
use trivoroboost::io::{self, Query, Region};
use trivoroboost::raster::{cell_areas, label_grid};
use trivoroboost::rng::Rng;
use trivoroboost::{
    Criterion, Options, Policy, Symmetry, agglomerate, build_contacts, contacts_from_dense,
    voronoi_bin,
};

fn random_points(n: usize, side: u32, seed: u32) -> (Vec<u32>, Vec<u32>) {
    let mut rng = Rng::new(seed);
    let mut keys = std::collections::BTreeSet::new();
    while keys.len() < n {
        keys.insert((
            rng.below(side as usize) as u32,
            rng.below(side as usize) as u32,
        ));
    }
    keys.into_iter().unzip()
}

fn write(name: &str, content: &str) -> String {
    let path =
        std::env::temp_dir().join(format!("trivoroboost-test-{}-{name}", std::process::id()));
    std::fs::File::create(&path)
        .unwrap()
        .write_all(content.as_bytes())
        .unwrap();
    path.to_string_lossy().into_owned()
}

#[test]
fn rng_matches_the_javascript_stream() {
    // First values of mulberry32 seeded with 7, from the JavaScript implementation.
    let mut rng = Rng::new(7);
    let got: Vec<f64> = (0..3).map(|_| rng.uniform()).collect();
    assert_eq!(
        got,
        [
            0.011_704_753_153_026_104,
            0.061_958_257_574_588_06,
            0.976_907_632_779_33
        ]
    );
}

#[test]
fn graph_is_symmetric_and_connected_even_when_degenerate() {
    let cases = [
        random_points(500, 60, 3),
        (vec![0, 0, 0, 0], vec![3, 0, 2, 1]),
        (vec![5, 9], vec![1, 1]),
        (vec![4], vec![4]),
        (vec![], vec![]),
    ];
    for (row, col) in cases {
        let n = row.len();
        let g = delaunay_graph(&row, &col);
        let edges: std::collections::HashSet<(u32, u32)> = (0..n)
            .flat_map(|u| {
                g.targets[g.offsets[u] as usize..g.offsets[u + 1] as usize]
                    .iter()
                    .map(move |&v| (u as u32, v))
            })
            .collect();
        assert_eq!(edges.len(), g.targets.len(), "no duplicate edges");
        assert!(
            edges.iter().all(|&(u, v)| edges.contains(&(v, u))),
            "symmetric"
        );
        let mut seen = vec![false; n];
        let mut stack: Vec<u32> = (0..n.min(1) as u32).collect();
        while let Some(u) = stack.pop() {
            if !std::mem::replace(&mut seen[u as usize], true) {
                stack.extend(
                    &g.targets[g.offsets[u as usize] as usize..g.offsets[u as usize + 1] as usize],
                );
            }
        }
        assert!(seen.iter().all(|&s| s), "connected");
    }
}

#[test]
fn agglomeration_conserves_counts_and_meets_the_criterion() {
    let (row, col) = random_points(3000, 120, 5);
    let mut rng = Rng::new(9);
    let counts: Vec<Vec<f64>> = (0..2)
        .map(|_| row.iter().map(|_| (rng.uniform() * 5.0).floor()).collect())
        .collect();
    let graph = delaunay_graph(&row, &col);
    for policy in [
        Policy::Random,
        Policy::Distance,
        Policy::Nearest,
        Policy::Weakest,
    ] {
        let bins = agglomerate(
            &graph,
            &row,
            &col,
            &counts,
            &Options {
                threshold: 15.0,
                criterion: Criterion::Count,
                policy,
            },
            2,
        );
        assert!(bins.n_bins > 1 && bins.n_bins < row.len());
        for (sums, c) in bins.sums.iter().zip(&counts) {
            assert_eq!(sums.iter().sum::<f64>(), c.iter().sum::<f64>());
            assert!(sums.iter().all(|&v| v >= 15.0));
        }
        assert_eq!(bins.size.iter().sum::<u32>() as usize, row.len());
        // Every bin is one connected piece of the graph.
        let mut root: Vec<usize> = (0..row.len()).collect();
        fn find(root: &mut [usize], mut i: usize) -> usize {
            while root[i] != i {
                root[i] = root[root[i]];
                i = root[i];
            }
            i
        }
        for u in 0..row.len() {
            for &v in &graph.targets[graph.offsets[u] as usize..graph.offsets[u + 1] as usize] {
                if bins.label[u] == bins.label[v as usize] {
                    let (a, b) = (find(&mut root, u), find(&mut root, v as usize));
                    root[a] = b;
                }
            }
        }
        let pieces: std::collections::HashSet<usize> =
            (0..row.len()).map(|i| find(&mut root, i)).collect();
        assert_eq!(pieces.len(), bins.n_bins);
    }
    let se = agglomerate(
        &graph,
        &row,
        &col,
        &counts,
        &Options {
            threshold: 0.5,
            criterion: Criterion::Se,
            policy: Policy::Random,
        },
        0,
    );
    assert!(
        (0..se.n_bins).all(|b| (1.0 / se.sums[0][b] + 1.0 / se.sums[1][b]).sqrt()
            / std::f64::consts::LN_2
            <= 0.5)
    );
}

#[test]
fn label_grid_matches_brute_force() {
    let (row, col) = random_points(60, 37, 11);
    for grid in [[37, 37], [74, 111]] {
        let labels = label_grid(&row, &col, [37, 37], grid, false);
        let cell = |v: u32, g: usize| ((f64::from(v) + 0.5) * g as f64 / 37.0) as i64;
        let d = |i: usize, y: i64, x: i64| {
            (cell(row[i], grid[0]) - y).pow(2) + (cell(col[i], grid[1]) - x).pow(2)
        };
        for y in 0..grid[0] {
            for x in 0..grid[1] {
                let best = (0..row.len())
                    .map(|i| d(i, y as i64, x as i64))
                    .min()
                    .unwrap();
                assert_eq!(
                    d(labels[y * grid[1] + x] as usize, y as i64, x as i64),
                    best
                );
            }
        }
        assert!(
            (cell_areas(&labels, row.len(), [37, 37], grid, false)
                .iter()
                .sum::<f64>()
                - 37.0 * 37.0)
                .abs()
                < 1e-9
        );
    }
    assert!(
        label_grid(&[], &[], [4, 4], [4, 4], false)
            .iter()
            .all(|&l| l == -1)
    );
}

#[test]
fn text_formats_and_symmetry() {
    let dense = io::read(
        &write("dense", "# comment\n0 2 0\n2,0;5\r\n0\t5 1e0\n"),
        &Query::default(),
    )
    .unwrap();
    let c = build_contacts(vec![dense], Symmetry::Auto).unwrap();
    assert!(c.symmetric);
    assert_eq!(
        (c.row, c.col, &c.counts[0]),
        (vec![0, 1, 2], vec![1, 2, 2], &vec![2.0, 5.0, 1.0])
    );
    let lopsided = io::read(
        &write("lopsided", "0 2 0\n1 0 5\n0 5 1\n"),
        &Query::default(),
    )
    .unwrap();
    assert!(
        !build_contacts(vec![lopsided], Symmetry::Auto)
            .unwrap()
            .symmetric
    );

    let coo = io::read(
        &write("coo", "row,col,value\n0,1,3\n0,1,2\n4,2,7\n1,1,1\n"),
        &Query::default(),
    )
    .unwrap();
    let c = build_contacts(vec![coo], Symmetry::No).unwrap();
    assert_eq!((c.shape, &c.counts[0]), ([5, 3], &vec![5.0, 1.0, 7.0]));
    let graal = io::read(
        &write("graal", "10\t10\t3\n0\t3\t4\n2\t9\t1\n5\t5\t2\n"),
        &Query::default(),
    )
    .unwrap();
    assert_eq!(graal.shape, [10, 10]);
    let pair = build_contacts(
        vec![
            io::read(
                &write("pair", "0 1 3 0\n1 2 0 4\n2 3 1 1\n0 3 1 1\n0 3 1 1\n"),
                &Query::default(),
            )
            .unwrap(),
        ],
        Symmetry::Auto,
    )
    .unwrap();
    assert_eq!(pair.totals, [6.0, 7.0]);

    let bg2 = write(
        "bg2",
        "1\t0\t100\t1\t0\t100\t4\n1\t0\t100\t1\t200\t300\t2\n1\t100\t200\t2\t0\t100\t9\n",
    );
    assert_eq!(
        io::read(&bg2, &Query::default()).unwrap().shape,
        [3, 7],
        "with numeric chromosome names the format must be named"
    );
    let query = Query {
        format: Some("bg2".into()),
        region: Some("1".parse().unwrap()),
        ..Query::default()
    };
    let c = build_contacts(vec![io::read(&bg2, &query).unwrap()], Symmetry::Auto).unwrap();
    assert_eq!(
        (c.shape, c.totals[0], c.axes.unwrap()[0].step),
        ([3, 3], 6.0, 100)
    );
}

#[test]
fn regions_parse() {
    assert_eq!(
        "chr2L:1,000,001-2,000,000".parse::<Region>().unwrap(),
        Region {
            chrom: "chr2L".into(),
            start: 1_000_000,
            end: Some(2_000_000)
        }
    );
    assert_eq!(
        "HLA:DRB1".parse::<Region>().unwrap(),
        Region {
            chrom: "HLA:DRB1".into(),
            start: 0,
            end: None
        }
    );
    assert!("chr1:500-100".parse::<Region>().is_err());
}

#[test]
fn ensemble_conserves_mass_and_is_reproducible() {
    let mut rng = Rng::new(1);
    let n = 80;
    let mut a = vec![0.0; n * n];
    let mut b = vec![0.0; n * n];
    for i in 0..n {
        for j in i..n {
            let lam = 20.0 / (1.0 + (j - i) as f64);
            a[i * n + j] = (rng.uniform() * 2.0 * lam).floor();
            b[i * n + j] = (rng.uniform() * 2.0 * lam).floor();
        }
    }
    let c = contacts_from_dense(&[&a, &b], [n, n], Symmetry::Auto).unwrap();
    assert!(c.symmetric);
    let (geometry, first) = voronoi_bin(&c, &Options::default(), 6, 3);
    let (_, second) = voronoi_bin(&c, &Options::default(), 6, 3);
    assert_eq!(first.log_ratio, second.log_ratio);
    let image = first.raster(&geometry, &first.density[0]);
    let upper: f64 = (0..n)
        .flat_map(|y| (y..n).map(move |x| (y, x)))
        .map(|(y, x)| f64::from(image[y * n + x]))
        .sum();
    assert!((upper - c.totals[0]).abs() < 1e-3 * c.totals[0]);
    assert!(first.log_ratio.iter().all(|v| v.is_finite()) && first.sd.iter().any(|&v| v > 0.0));
}
