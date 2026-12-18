//! Re-read all curated chain pairs. Run from shtdna-core after prepare.py.
use shtdna::io::read_structure;
use shtdna::sht::helical::{HelicalSettings, analyze_helical};
use shtdna::sht::tube::RasterSettings;
use shtdna::sht::twist::unwrap;
use std::fs;

fn measure(path: &str, chains: [&str; 2]) -> Result<(), String> {
    let text = fs::read_to_string(path).map_err(|e| e.to_string())?;
    let duplex = read_structure(&text, path, Some(chains.map(str::to_owned)))?;
    for (n, d) in [(32, 0.5), (64, 0.5), (128, 0.5), (32, 0.25)] {
        let settings = HelicalSettings {
            requested_slices: n,
            raster: RasterSettings {
                cell_size: d,
                ..Default::default()
            },
            ..Default::default()
        };
        let p = analyze_helical(&duplex, &settings)?;
        let counts: Vec<usize> = p.slices.iter().map(|s| s.components.len()).collect();
        let k_max = counts.iter().max().unwrap();
        let kept = counts.len();
        assert_eq!(counts.iter().sum::<usize>(), p.lineage.nodes.len());
        let k_mean = p.lineage.nodes.len() as f64 / kept as f64;
        let multipass = counts.iter().filter(|&&k| k > 2).count();
        let literal = if kept == n && counts.iter().all(|&k| k == 2) {
            let phi: Vec<f64> = p
                .slices
                .iter()
                .map(|s| {
                    let [a, b] = [0, 1].map(|i| s.components[i].centroid().unwrap());
                    (a[1] + b[1]).atan2(a[0] + b[0])
                })
                .collect();
            let u = unwrap(&phi);
            format!("{:.9}", (u[n - 1] - u[0]) / std::f64::consts::TAU)
        } else {
            String::new()
        };
        println!(
            "{},{},{},{n},{d},{kept},{k_max},{k_mean},{multipass},{},{:.9},{:.9},{:.9},{:.9},{literal}",
            p.entry_id,
            chains[0],
            chains[1],
            p.lineage.nodes.len(),
            p.twist_turns_raw,
            p.twist_turns,
            p.axis_winding_turns,
            p.relaxed_twist_turns
        );
    }
    Ok(())
}
fn main() {
    println!(
        "entry,chain_a,chain_b,slices,cell_A,kept,max_k,mean_k,multipass_slices,nodes,raw_twist,centered_twist,axis_winding,relaxed_twist,unmasked_pair_winding_if_all_k2"
    );
    let manifest = fs::read_to_string("target/tmp/verification/curated.tsv").unwrap();
    for row in manifest.lines() {
        let fields: Vec<_> = row.split('\t').collect();
        let path = format!("../PDB/dataset/hard_dataset/structures/{}.cif", fields[0]);
        if let Err(e) = measure(&path, [fields[1], fields[2]]) {
            eprintln!("{row}\t{e}");
        }
    }
}
