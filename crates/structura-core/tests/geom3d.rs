use structura_core::geom3d::{embed_3d, minimize, write_pdb, write_xyz, Model3D};
use structura_core::io::layout::compute_2d_coords;
use structura_core::io::smiles::parse_smiles;
use structura_core::{element, BondOrder};

fn build(smi: &str) -> Model3D {
    let mut m = parse_smiles(smi).unwrap();
    compute_2d_coords(&mut m);
    embed_3d(&m, 42)
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn len(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}
fn dist(m: &Model3D, i: usize, j: usize) -> f64 {
    len(sub(m.atoms[i].pos, m.atoms[j].pos))
}
fn angle(m: &Model3D, i: usize, j: usize, k: usize) -> f64 {
    let u = sub(m.atoms[i].pos, m.atoms[j].pos);
    let v = sub(m.atoms[k].pos, m.atoms[j].pos);
    (dot(u, v) / (len(u) * len(v))).clamp(-1.0, 1.0).acos().to_degrees()
}
fn dihedral(m: &Model3D, a: usize, b: usize, c: usize, d: usize) -> f64 {
    let b1 = sub(m.atoms[b].pos, m.atoms[a].pos);
    let b2 = sub(m.atoms[c].pos, m.atoms[b].pos);
    let b3 = sub(m.atoms[d].pos, m.atoms[c].pos);
    let n1 = cross(b1, b2);
    let n2 = cross(b2, b3);
    let x = dot(n1, n2);
    let y = dot(cross(n1, n2), b2) / len(b2);
    y.atan2(x).to_degrees()
}
fn nbrs(m: &Model3D, i: usize) -> Vec<usize> {
    m.bonds.iter().filter(|b| b.a == i || b.b == i).map(|b| if b.a == i { b.b } else { b.a }).collect()
}
fn finite(m: &Model3D) -> bool {
    m.atoms.iter().all(|a| a.pos.iter().all(|v| v.is_finite())) && m.energy.is_finite()
}
/// Max distance to the best-fit plane (via covariance smallest eigenvector, power iteration).
fn plane_dev(m: &Model3D, ids: &[usize]) -> f64 {
    let n = ids.len() as f64;
    let mut c = [0.0; 3];
    for &i in ids {
        for k in 0..3 {
            c[k] += m.atoms[i].pos[k] / n;
        }
    }
    let mut cov = [[0.0; 3]; 3];
    for &i in ids {
        let d = sub(m.atoms[i].pos, c);
        for a in 0..3 {
            for b in 0..3 {
                cov[a][b] += d[a] * d[b];
            }
        }
    }
    // smallest eigenvector = largest eigenvector of (tr*I - cov)
    let tr = cov[0][0] + cov[1][1] + cov[2][2];
    let mut v = [0.3, 0.5, 0.8];
    for _ in 0..500 {
        let mut w = [0.0; 3];
        for a in 0..3 {
            for b in 0..3 {
                let mab = if a == b { tr - cov[a][b] } else { -cov[a][b] };
                w[a] += mab * v[b];
            }
        }
        let l = len(w);
        v = [w[0] / l, w[1] / l, w[2] / l];
    }
    ids.iter().map(|&i| dot(sub(m.atoms[i].pos, c), v).abs()).fold(0.0, f64::max)
}
fn ideal(z1: u8, z2: u8, o: BondOrder) -> f64 {
    let r = element(z1).covalent_radius + element(z2).covalent_radius;
    match o {
        BondOrder::Single => r,
        BondOrder::Double => r - 0.19,
        BondOrder::Triple => r - 0.30,
        BondOrder::Aromatic => r - 0.13,
    }
}
fn topo_dists(m: &Model3D) -> Vec<Vec<usize>> {
    let n = m.atoms.len();
    let adj: Vec<Vec<usize>> = (0..n).map(|i| nbrs(m, i)).collect();
    (0..n)
        .map(|s| {
            let mut d = vec![usize::MAX; n];
            d[s] = 0;
            let mut q = std::collections::VecDeque::from([s]);
            while let Some(x) = q.pop_front() {
                for &y in &adj[x] {
                    if d[y] == usize::MAX {
                        d[y] = d[x] + 1;
                        q.push_back(y);
                    }
                }
            }
            d
        })
        .collect()
}
fn check_sane(m: &Model3D, name: &str) {
    assert!(finite(m), "{name}: non finite");
    for b in &m.bonds {
        let d = dist(m, b.a, b.b);
        let id = ideal(m.atoms[b.a].z, m.atoms[b.b].z, b.order);
        assert!((d - id).abs() / id < 0.15, "{name}: bond {}-{} len {d:.3} ideal {id:.3}", b.a, b.b);
    }
    let td = topo_dists(m);
    for i in 0..m.atoms.len() {
        for j in i + 1..m.atoms.len() {
            if td[i][j] >= 3 {
                let hh = m.atoms[i].z == 1 && m.atoms[j].z == 1;
                let lim = if hh { 1.5 } else { 1.6 };
                assert!(dist(m, i, j) > lim, "{name}: atoms {i},{j} too close: {:.3}", dist(m, i, j));
            }
        }
    }
}

#[test]
fn methane() {
    let m = build("C");
    assert_eq!(m.atoms.len(), 5);
    for h in 1..5 {
        assert!((dist(&m, 0, h) - 1.09).abs() < 0.05, "CH {}", dist(&m, 0, h));
        for k in h + 1..5 {
            let a = angle(&m, h, 0, k);
            assert!((a - 109.5).abs() < 3.0, "HCH {a}");
        }
    }
}

#[test]
fn ethylene_planar() {
    let m = build("C=C");
    assert_eq!(m.atoms.len(), 6);
    let hs0: Vec<usize> = nbrs(&m, 0).into_iter().filter(|&x| x != 1).collect();
    let hs1: Vec<usize> = nbrs(&m, 1).into_iter().filter(|&x| x != 0).collect();
    for &a in &hs0 {
        for &b in &hs1 {
            let d = dihedral(&m, a, 0, 1, b).abs();
            assert!(d < 10.0 || d > 170.0, "dihedral {d}");
        }
    }
}

#[test]
fn benzene_planar() {
    let m = build("c1ccccc1");
    assert_eq!(m.atoms.len(), 12);
    let all: Vec<usize> = (0..12).collect();
    assert!(plane_dev(&m, &all) < 0.1, "dev {}", plane_dev(&m, &all));
    for b in &m.bonds {
        if m.atoms[b.a].z == 6 && m.atoms[b.b].z == 6 {
            assert!((dist(&m, b.a, b.b) - 1.39).abs() < 0.05, "CC {}", dist(&m, b.a, b.b));
        }
    }
    check_sane(&m, "benzene");
}

#[test]
fn cyclohexane_not_planar() {
    let m = build("C1CCCCC1");
    assert_eq!(m.atoms.len(), 18);
    let ring: Vec<usize> = (0..6).collect();
    assert!(plane_dev(&m, &ring) > 0.2, "dev {}", plane_dev(&m, &ring));
    check_sane(&m, "cyclohexane");
}

#[test]
fn water_and_co2() {
    let w = build("O");
    let a = angle(&w, 1, 0, 2);
    assert!((104.0..=110.0).contains(&a), "water {a}");
    let c = build("O=C=O");
    assert!(angle(&c, 0, 1, 2) > 170.0);
}

#[test]
fn misc_robust() {
    assert!(embed_3d(&structura_core::Molecule::new("e"), 1).atoms.is_empty());
    for smi in ["[Na+].[Cl-]", "*C", "C#C", "[NH4+]", "CC(=O)[O-]", "C1CC1", "N#N", "[Fe]", "CC=CC", "O.O.O", "c1ccc2ccccc2c1", "CC(=O)NC"] {
        let m = build(smi);
        assert!(finite(&m), "{smi}");
        check_sane(&m, smi);
    }
    // no 2D coordinates at all
    let m = parse_smiles("CCO").unwrap();
    assert!(finite(&embed_3d(&m, 3)));
    // dummy with zero coords, no layout
    let m = parse_smiles("CCCCCCCC(=O)O.[Na+]").unwrap();
    let e = embed_3d(&m, 3);
    check_sane(&e, "unlaid");
}

#[test]
fn alkyne_linear_and_trans() {
    let m = build("CC#CC");
    assert!(angle(&m, 0, 1, 2) > 170.0);
    let m = build("C/C=C/C");
    let d = dihedral(&m, 0, 1, 2, 3).abs();
    assert!(d < 15.0 || d > 165.0);
}

#[test]
fn glucose_and_atp() {
    let g = build("OCC1OC(O)C(O)C(O)C1O");
    assert_eq!(g.atoms.len(), 24);
    check_sane(&g, "glucose");
    let atp = "Nc1ncnc2c1ncn2C1OC(COP(=O)(O)OP(=O)(O)OP(=O)(O)O)C(O)C1O";
    let a = build(atp);
    assert_eq!(a.atoms.len(), 47);
    check_sane(&a, "atp");
    let mut m = parse_smiles(atp).unwrap();
    compute_2d_coords(&mut m);
    let t = std::time::Instant::now();
    let b = embed_3d(&m, 42);
    let el = t.elapsed();
    println!("ATP embed: {:?} ({} atoms, E={:.1}, R={:.1})", el, b.atoms.len(), b.energy, b.radius());
    assert_eq!(a, b, "deterministic");
    assert_ne!(embed_3d(&m, 43).atoms[3].pos, b.atoms[3].pos);
}

#[test]
fn big_molecule_and_cholesterol() {
    let chol = build("CC(C)CCCC(C)C1CCC2C1(CCC3C2CC=C4C3(CCC(C4)O)C)C");
    check_sane(&chol, "cholesterol");
    let smi = format!("C{}", "C(C)(C)CCC(=O)N".repeat(1).repeat(1)) + &"CCC(O)C(=O)NCc1ccccc1".repeat(12);
    let mut m = parse_smiles(&smi).unwrap();
    compute_2d_coords(&mut m);
    let t = std::time::Instant::now();
    let b = embed_3d(&m, 1);
    println!("big: {} atoms in {:?}", b.atoms.len(), t.elapsed());
    assert!(b.atoms.len() > 300);
    assert!(finite(&b));
    check_sane(&b, "big");
}

#[test]
fn minimize_and_writers() {
    let mut m = build("CCO");
    minimize(&mut m, 100);
    assert!(finite(&m));
    let x = write_xyz(&m);
    assert!(x.starts_with("9\n"));
    assert!(write_pdb(&m).contains("CONECT"));
}

#[test]
#[cfg_attr(debug_assertions, ignore = "slow in debug; run with --release")]
fn catalog_embeds() {
    let cat = structura_core::library::catalog();
    let mut fails = Vec::new();
    let t = std::time::Instant::now();
    for e in cat {
        let Some(mut m) = e.molecule() else { continue };
        if !m.has_coords() {
            compute_2d_coords(&mut m);
        }
        let r = std::panic::catch_unwind(|| embed_3d(&m, 7));
        let Ok(md) = r else {
            fails.push(format!("{}: panic", e.name));
            continue;
        };
        let mut bad = !finite(&md);
        if !bad {
            for b in &md.bonds {
                let d = dist(&md, b.a, b.b);
                let id = ideal(md.atoms[b.a].z, md.atoms[b.b].z, b.order);
                if (d - id).abs() / id >= 0.15 {
                    bad = true;
                    fails.push(format!("{}: bond {}-{} {d:.2} vs {id:.2}", e.name, b.a, b.b));
                    break;
                }
            }
        } else {
            fails.push(format!("{}: non-finite", e.name));
        }
    }
    println!("catalog: {} molecules, {} failures, {:?}", cat.len(), fails.len(), t.elapsed());
    for f in &fails {
        println!("  FAIL {f}");
    }
    assert!(fails.len() * 50 <= cat.len(), "too many failures: {}", fails.len());
}
