//! Reproducible observables for the analytic DNA-shape families.

use shtdna::geom::vec3::{V3, dot, norm, normalize, sub};
use shtdna::io::{Duplex, Nucleotide};
use shtdna::sht::geometry::{
    SuperhelixHandedness, a_dna, b_dna, centerline, kinked_duplex, mirror_x, superhelix,
    superhelix_with_local_handedness, z_dna,
};
use shtdna::sht::helical::{
    HelicalAxisChoice, HelicalSettings, RawAxisSearchSettings, analyze_helical,
};
use shtdna::sht::tube::RasterSettings;
use shtdna::sht::writhe::edge_vector_writhe;
use std::fs;
use std::path::Path;

fn duplex(entry: &str, shape: [Vec<V3>; 2]) -> Duplex {
    let mut nucleotides = Vec::with_capacity(shape[0].len() * 2);
    for (strand_index, strand) in shape.iter().enumerate() {
        for (residue_id, coordinate) in strand.iter().copied().enumerate() {
            nucleotides.push(Nucleotide {
                chain_id: if strand_index == 0 { "A" } else { "B" }.into(),
                strand_index,
                residue_id: residue_id as i64,
                insertion_code: None,
                component_id: "DNA".into(),
                coordinate,
                b_factor: None,
            });
        }
    }
    Duplex {
        entry_id: entry.into(),
        chain_ids: ["A".into(), "B".into()],
        nucleotides,
    }
}

fn profile(
    duplex: &Duplex,
    cell_size: f64,
) -> Result<shtdna::sht::helical::HelicalProfile, String> {
    profile_axis(duplex, cell_size, HelicalAxisChoice::Pca)
}

fn profile_axis(
    duplex: &Duplex,
    cell_size: f64,
    axis: HelicalAxisChoice,
) -> Result<shtdna::sht::helical::HelicalProfile, String> {
    analyze_helical(
        duplex,
        &HelicalSettings {
            requested_slices: 64,
            axis,
            // Fixture-report budget only; production defaults remain untouched.
            raw_axis_search: RawAxisSearchSettings {
                candidate_directions: 4,
                refinement_rounds: 0,
                refinement_directions: 4,
                evaluation_slices: 4,
                initial_step: 0.20,
            },
            raster: RasterSettings {
                cell_size,
                ..Default::default()
            },
            ..Default::default()
        },
    )
}

fn interior_metrics(profile: &shtdna::sht::helical::HelicalProfile) -> (f64, f64, usize) {
    let lo = profile.slices.len() / 4;
    let hi = profile.slices.len() - lo;
    let interior = &profile.slices[lo..hi];
    let multipass = interior
        .iter()
        .filter(|slice| slice.components.len() >= 3)
        .count() as f64
        / interior.len() as f64;
    let mean_k = interior
        .iter()
        .map(|slice| slice.components.len() as f64)
        .sum::<f64>()
        / interior.len() as f64;
    let max_k = interior
        .iter()
        .map(|slice| slice.components.len())
        .max()
        .unwrap_or(0);
    (multipass, mean_k, max_k)
}

fn raw_moment_observables(profile: &shtdna::sht::helical::HelicalProfile) -> (f64, f64, f64, f64) {
    let lo = profile.slices.len() / 4;
    let hi = profile.slices.len() - lo;
    let interior = &profile.slices[lo..hi];
    let count = interior.len() as f64;
    let area = interior
        .iter()
        .map(|slice| slice.aggregate.area)
        .sum::<f64>()
        / count;
    let centroid_radius = interior
        .iter()
        .map(|slice| slice.centroid[0].hypot(slice.centroid[1]))
        .sum::<f64>()
        / count;
    let anisotropy = interior
        .iter()
        .map(|slice| {
            ((slice.aggregate.qxx - slice.aggregate.qyy).powi(2)
                + 4.0 * slice.aggregate.qxy.powi(2))
            .sqrt()
        })
        .sum::<f64>()
        / count;
    let theta = interior.iter().map(|slice| slice.theta).sum::<f64>() / count;
    (area, centroid_radius, anisotropy, theta)
}

fn curvature(centerline: &[V3]) -> (f64, f64) {
    let values: Vec<f64> = centerline
        .windows(3)
        .filter_map(|window| {
            let first = normalize(sub(window[1], window[0]))?;
            let second = normalize(sub(window[2], window[1]))?;
            let ds = 0.5 * (norm(sub(window[1], window[0])) + norm(sub(window[2], window[1])));
            Some(dot(first, second).clamp(-1.0, 1.0).acos() / ds)
        })
        .collect();
    if values.is_empty() {
        return (0.0, 0.0);
    }
    let mean = values.iter().sum::<f64>() / values.len() as f64;
    let max = values.iter().copied().fold(0.0, f64::max);
    (mean, max)
}

fn shape_row(entry: &str, shape: [Vec<V3>; 2]) -> Result<String, String> {
    let original = duplex(entry, shape.clone());
    let coarse = profile(&original, 0.25)?;
    let fine = profile(&original, 0.125)?;
    let raw = profile_axis(&original, 0.25, HelicalAxisChoice::RawAnisotropy)?;
    let (coarse_multipass, coarse_mean_k, coarse_max_k) = interior_metrics(&coarse);
    let (fine_multipass, fine_mean_k, fine_max_k) = interior_metrics(&fine);
    let (fine_area, fine_centroid_radius, fine_anisotropy, fine_theta) =
        raw_moment_observables(&fine);
    let axis = centerline(&shape)?;
    let (curvature_mean, curvature_max) = curvature(&axis);
    let edge_writhe = edge_vector_writhe(&shape[0])?;
    let mirrored_edge_writhe = edge_vector_writhe(&mirror_x(&shape)[0])?;
    let centerline_writhe = edge_vector_writhe(&axis)?;
    let mirrored_centerline_writhe = edge_vector_writhe(&centerline(&mirror_x(&shape))?)?;
    let raw_axis_angle = dot(coarse.axis, raw.axis)
        .abs()
        .clamp(-1.0, 1.0)
        .acos()
        .to_degrees();
    Ok(format!(
        "{entry},{},{:.6},{:.6},{},{:.6},{:.6},{},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6}",
        shape[0].len(),
        coarse_multipass,
        coarse_mean_k,
        coarse_max_k,
        fine_multipass,
        fine_mean_k,
        fine_max_k,
        fine_area,
        fine_centroid_radius,
        fine_anisotropy,
        fine_theta,
        coarse.twist_turns,
        fine.twist_turns,
        coarse.axis_winding_turns,
        fine.axis_winding_turns,
        curvature_mean,
        curvature_max,
        edge_writhe,
        mirrored_edge_writhe,
        centerline_writhe,
        mirrored_centerline_writhe,
        raw_axis_angle,
        raw.twist_turns,
        interior_metrics(&raw).1,
        (fine.twist_turns - coarse.twist_turns).abs(),
        (fine_mean_k - coarse_mean_k).abs(),
        (fine_multipass - coarse_multipass).abs(),
    ))
}

fn main() -> Result<(), String> {
    let rows = [
        shape_row("B_DNA", b_dna(64)?)?,
        shape_row("A_DNA", a_dna(64)?)?,
        shape_row("Z_DNA", z_dna(64)?)?,
        shape_row("PLECTONEME", superhelix(65, 2.5, 9.0, 3.0, 4.0, 10.5, 1.0)?)?,
        shape_row(
            "WRAPPED",
            superhelix_with_local_handedness(
                65,
                1.5,
                18.0,
                16.0,
                7.0,
                10.5,
                SuperhelixHandedness {
                    superhelix: -1.0,
                    local: 1.0,
                },
            )?,
        )?,
        shape_row("KINKED", kinked_duplex(72, 0.9, 0.4, 0.6)?)?,
    ];
    let header = "fixture,points,coarse_multipass_fraction,coarse_mean_k,coarse_max_k,fine_multipass_fraction,fine_mean_k,fine_max_k,fine_area_mean,fine_centroid_radius_mean,fine_raw_anisotropy_mean,fine_theta_mean,coarse_twist_turns,fine_twist_turns,coarse_axis_winding_turns,fine_axis_winding_turns,centerline_curvature_mean,centerline_curvature_max,edge_writhe_turns,mirrored_edge_writhe_turns,centerline_writhe_turns,mirrored_centerline_writhe_turns,raw_axis_angle_deg,raw_fine_twist_turns,raw_fine_mean_k,twist_refinement_abs_diff,mean_k_refinement_abs_diff,multipass_refinement_abs_diff\n";
    let output = format!("{header}{}\n", rows.join("\n"));
    let path = Path::new("results/geometric-shape-observables.csv");
    if let Some(parent) = path.parent() {
        fs::create_dir_all(parent).map_err(|error| error.to_string())?;
    }
    fs::write(path, output).map_err(|error| error.to_string())?;
    println!("wrote {}", path.display());
    Ok(())
}
