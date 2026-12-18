//! Change only the in-plane origin of the 1BNA sections. Link to the stock crate.
use shtdna::io::read_structure;
use shtdna::sht::helical::{HelicalSettings, analyze_helical, analyze_helical_with_axis};
use shtdna::sht::tube::RasterSettings;
fn main() {
    let path = "../PDB/dataset/hard_dataset/structures/1BNA.cif";
    let d = read_structure(
        &std::fs::read_to_string(path).unwrap(),
        path,
        Some(["A".into(), "B".into()]),
    )
    .unwrap();
    println!(
        "slices,cell_A,shift,raw_twist,centered_twist,projected_winding,sigma,k2_slices,changed_counts,changed_area,minimum_relative_gap,gap_slice,first_gap,last_gap"
    );
    for (n, cell) in [(32, 0.5), (100, 0.125), (100, 0.0625)] {
        let settings = HelicalSettings {
            requested_slices: n,
            raster: RasterSettings {
                cell_size: cell,
                ..Default::default()
            },
            ..Default::default()
        };
        let p = analyze_helical(&d, &settings).unwrap();
        let (u, v) = p.transverse_frame;
        let [x, y] = [0, 1]
            .map(|k| p.slices.iter().map(|s| s.centroid[k]).sum::<f64>() / p.slices.len() as f64);
        for (label, dx, dy) in [
            ("original", 0., 0.),
            ("mean_at_origin", -x, -y),
            ("offset_100A", 100., 0.),
        ] {
            let mut moved = d.clone();
            for nt in &mut moved.nucleotides {
                for j in 0..3 {
                    nt.coordinate[j] += dx * u[j] + dy * v[j];
                }
            }
            let q = analyze_helical_with_axis(&moved, &settings, Some(p.axis)).unwrap();
            assert_eq!(p.slices.len(), q.slices.len());
            let changes = p
                .slices
                .iter()
                .zip(&q.slices)
                .filter(|(s, t)| s.components.len() != t.components.len())
                .count();
            let k2 = q.slices.iter().filter(|s| s.components.len() == 2).count();
            let area = p
                .slices
                .iter()
                .zip(&q.slices)
                .filter(|(s, t)| s.aggregate.area != t.aggregate.area)
                .count();
            let gaps: Vec<_> = q
                .slices
                .iter()
                .map(|s| {
                    let [xx, yy, xy] = s.aggregate.central_second_moments().unwrap();
                    (xx - yy).hypot(2. * xy) / (xx + yy)
                })
                .collect();
            let (i, g) = gaps
                .iter()
                .enumerate()
                .min_by(|a, b| a.1.total_cmp(b.1))
                .unwrap();
            println!(
                "{n},{cell},{label},{:.9},{:.9},{:.9},{:.9},{k2},{changes},{area},{g:.5e},{i},{:.5e},{:.5e}",
                q.twist_turns_raw,
                q.twist_turns,
                q.axis_winding_turns,
                q.sigma_axis_winding,
                gaps[0],
                gaps.last().unwrap()
            );
        }
    }
}
