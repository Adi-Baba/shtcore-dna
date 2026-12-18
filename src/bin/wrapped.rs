//! Frozen real wrapped-DNA validation run.
//!
//! This binary is intentionally a small research runner, not a replacement
//! for the single-structure `analyze` CLI.  It records the prespecified
//! multipass, lineage, axis-stability, and differential-writhe measurements
//! for ten local nucleosome structures.

use shtdna::geom::axis::pca_axis;
use shtdna::geom::vec3::{V3, add, dot, mean, norm, normalize, scale, sub};
use shtdna::io::{Duplex, Nucleotide, read_structure};
use shtdna::sht::bootstrap::{BootstrapInterval, BootstrapSettings, fraction_ci, max_ci, mean_ci};
use shtdna::sht::frame::transverse_frame;
use shtdna::sht::geometry::{parallel_transport_phase_slope, signed_axis_pitch};
use shtdna::sht::helical::{HelicalSettings, analyze_helical};
use shtdna::sht::lineage::ComponentEventKind;
use shtdna::sht::tube::RasterSettings;
use shtdna::sht::writhe::{
    ClosureEnsembleSettings, WritheSettings, closed_edge_vector_writhe, differential_writhe,
    edge_vector_writhe, geodesic_differential_window_deltas, geodesic_differential_writhe,
    hermite_closed_edge_vector_writhe, indicatrix_homotopy, indicatrix_homotopy_block_deltas,
    indicatrix_homotopy_residue_deltas, indicatrix_homotopy_schedule,
    planar_axis_closed_edge_vector_writhe, tangent_closed_edge_vector_writhe,
    tangent_closure_ensemble_differential_writhe, tangent_indicatrix_writhe_with_reference,
};
use std::fs;
use std::path::Path;

const CASES: [(&str, &str, &str); 10] = [
    ("1AOI", "A", "B"),
    ("1KX3", "A", "B"),
    ("3AN2", "I", "J"),
    ("2PYO", "A", "B"),
    ("1KX5", "A", "B"),
    ("1F66", "A", "B"),
    ("1KX4", "A", "B"),
    ("1P34", "A", "B"),
    ("1P3B", "A", "B"),
    ("5GSU", "I", "J"),
];

#[derive(Clone, Copy, Debug)]
struct Metrics {
    multipass_fraction: f64,
    mean_k: f64,
    max_k: usize,
    births: usize,
    deaths: usize,
    merges: usize,
    splits: usize,
    isolated: usize,
}

fn main() {
    if let Err(error) = run() {
        eprintln!("error: {error}");
        std::process::exit(2);
    }
}

fn run() -> Result<(), String> {
    let mut rows = Vec::new();
    let mut orientation_rows = Vec::new();
    let mut control_sensitivity_rows = Vec::new();
    let mut closure_rows = Vec::new();
    let mut closure_ensemble_rows = Vec::new();
    let mut indicatrix_rows = Vec::new();
    let mut indicatrix_homotopy_rows = Vec::new();
    let mut indicatrix_path_rows = Vec::new();
    let mut reference_sensitivity_rows = Vec::new();
    let mut hermite_closure_rows = Vec::new();
    let mut planar_closure_rows = Vec::new();
    let mut centerline_homotopy_rows = Vec::new();
    let mut centerline_homotopy_values = Vec::new();
    let mut geodesic_closure_rows = Vec::new();
    let mut geodesic_centerline_values = Vec::new();
    let mut geodesic_refinement_rows = Vec::new();
    let mut geodesic_refinement_values: [Vec<f64>; 4] =
        [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
    let mut geodesic_window_rows = Vec::new();
    let mut geodesic_window_means = Vec::new();
    let mut transported_control_rows = Vec::new();
    let mut transported_open_values = Vec::new();
    let mut transported_centerline_values = Vec::new();
    let mut paper_proxy_rows = Vec::new();
    let mut paper_proxy_values = Vec::new();
    let mut control_morph_rows = Vec::new();
    let mut control_morph_crossings = Vec::new();
    let mut control_morph_midpoint_rows = Vec::new();
    let mut uncertainty_rows = Vec::new();
    let mut delta_values = Vec::new();
    let mut tangent_delta_values = Vec::new();
    let mut homotopy_delta_values = Vec::new();
    let mut axis_values = Vec::new();
    let bootstrap_settings = BootstrapSettings::default();
    let linear_schedule: Vec<f64> = (0..=80).map(|i| i as f64 / 80.0).collect();
    let quadratic_schedule: Vec<f64> = linear_schedule
        .iter()
        .map(|fraction| fraction * fraction)
        .collect();
    let smooth_schedule: Vec<f64> = linear_schedule
        .iter()
        .map(|fraction| fraction * fraction * (3.0 - 2.0 * fraction))
        .collect();
    for &(entry, chain_a, chain_b) in &CASES {
        let path = format!("../PDB/dataset/hard_dataset/structures/{entry}.cif");
        let contents = fs::read_to_string(&path).map_err(|e| format!("{path}: {e}"))?;
        let duplex = read_structure(
            &contents,
            &path,
            Some([chain_a.to_owned(), chain_b.to_owned()]),
        )?;
        let coarse = profile(&duplex, 0.25)?;
        let fine = profile(&duplex, 0.125)?;
        let coarse_metrics = metrics(&coarse);
        let fine_metrics = metrics(&fine);
        let axis_angle_deg = axis_angle(coarse.axis, fine.axis)?;
        let strands = strands(&duplex);
        let n = strands[0].len().min(strands[1].len());
        if n < 4 {
            return Err(format!("{entry}: fewer than four matched residues"));
        }
        let wrapped = strands[0][..n].to_vec();
        let partner_source = strands[1][..n].to_vec();
        let direct_pair_distance = pair_distance(&wrapped, &partner_source);
        let reversed_pair_distance = pair_distance(
            &wrapped,
            &partner_source.iter().rev().copied().collect::<Vec<_>>(),
        );
        let partner = align_partner(&strands[0][..n], &strands[1][..n]);
        let partner_reversed = reversed_pair_distance < direct_pair_distance;
        let control_pair = straight_control(&strands[0][..n], &partner)?;
        let control = &control_pair[0];
        let transported_phase_slope =
            parallel_transport_phase_slope(&[wrapped.clone(), partner.clone()])?;
        let transported_control_pair =
            straight_control_with_slope(&wrapped, &partner, transported_phase_slope)?;
        let transported_control = &transported_control_pair[0];
        let observed_phase_control_pair =
            straight_control_observed_phase(&strands[0][..n], &partner)?;
        let observed_phase_control = &observed_phase_control_pair[0];
        let mut morph_fields = vec![entry.to_owned()];
        let mut morph_values = Vec::new();
        for fraction in [0.0, 0.25, 0.5, 0.75, 1.0] {
            let mixed_control: Vec<V3> = control
                .iter()
                .zip(observed_phase_control)
                .map(|(nominal, observed)| {
                    [
                        nominal[0] + fraction * (observed[0] - nominal[0]),
                        nominal[1] + fraction * (observed[1] - nominal[1]),
                        nominal[2] + fraction * (observed[2] - nominal[2]),
                    ]
                })
                .collect();
            let delta = edge_vector_writhe(&wrapped)? - edge_vector_writhe(&mixed_control)?;
            if (fraction - 0.5).abs() < f64::EPSILON {
                let midpoint_writhe =
                    differential_writhe(&wrapped, &mixed_control, WritheSettings::default())?;
                control_morph_midpoint_rows.push(format!(
                    "{entry},{:.6},{:.6},{:.6},{:.6}",
                    midpoint_writhe.wrapped.edge_turns,
                    midpoint_writhe.control.edge_turns,
                    midpoint_writhe.edge_delta_turns,
                    midpoint_writhe.abs_delta_disagreement,
                ));
            }
            morph_fields.push(format!("{fraction:.2}"));
            morph_fields.push(format!("{delta:.6}"));
            morph_values.push((fraction, delta));
        }
        if let Some(crossing) = zero_crossing(&morph_values) {
            control_morph_crossings.push(crossing);
        }
        control_morph_rows.push(morph_fields.join(","));
        let control_duplex = control_duplex(entry, control_pair.clone());
        let control_coarse = profile(&control_duplex, 0.25)?;
        let control_fine = profile(&control_duplex, 0.125)?;
        let control_coarse_metrics = metrics(&control_coarse);
        let control_fine_metrics = metrics(&control_fine);
        let paper_axis_winding_delta = fine.axis_winding_turns - control_fine.axis_winding_turns;
        paper_proxy_values.push(paper_axis_winding_delta);
        paper_proxy_rows.push(format!(
            "{entry},{:.6},{:.6},{paper_axis_winding_delta:.6}",
            fine.axis_winding_turns, control_fine.axis_winding_turns,
        ));
        let writhe8 = differential_writhe(&wrapped, control, WritheSettings::default())?;
        let writhe4 =
            differential_writhe(&wrapped, control, WritheSettings { simpson_panels: 32 })?;
        let axis_window_interval = mean_ci(
            &residue_window_axis_stability(&wrapped, &partner, fine.axis)?,
            bootstrap_settings,
        )?;
        let mirrored_wrapped = mirror(&wrapped);
        let mirrored_control = mirror(control);
        let mirrored = differential_writhe(
            &mirrored_wrapped,
            &mirrored_control,
            WritheSettings::default(),
        )?;
        let strand_a_edge_turns = edge_vector_writhe(&wrapped)?;
        let strand_b_edge_turns = edge_vector_writhe(&partner_source)?;
        let centerline: Vec<V3> = wrapped
            .iter()
            .zip(&partner)
            .map(|(a, b)| scale(add(*a, *b), 0.5))
            .collect();
        let control_centerline: Vec<V3> = control
            .iter()
            .zip(&control_pair[1])
            .map(|(a, b)| scale(add(*a, *b), 0.5))
            .collect();
        let transported_control_centerline: Vec<V3> = transported_control
            .iter()
            .zip(&transported_control_pair[1])
            .map(|(a, b)| scale(add(*a, *b), 0.5))
            .collect();
        let centerline_edge_turns = edge_vector_writhe(&centerline)?;
        let transported_open_delta =
            edge_vector_writhe(&wrapped)? - edge_vector_writhe(transported_control)?;
        let transported_centerline_delta =
            edge_vector_writhe(&centerline)? - edge_vector_writhe(&transported_control_centerline)?;
        transported_open_values.push(transported_open_delta);
        transported_centerline_values.push(transported_centerline_delta);
        transported_control_rows.push(format!(
            "{entry},{transported_phase_slope:.8},{:.6},{transported_open_delta:.6},{centerline_edge_turns:.6},{transported_centerline_delta:.6}",
            writhe8.edge_delta_turns,
        ));
        let centerline_pitch_turns_per_angstrom = signed_axis_pitch(&centerline)?;
        let local_phase_slope_turns_per_residue = local_phase_slope(&wrapped, &partner)?;
        let observed_phase_control_edge_turns = edge_vector_writhe(observed_phase_control)?;
        let closed_wrapped_turns = closed_edge_vector_writhe(&wrapped)?;
        let closed_control_turns = closed_edge_vector_writhe(control)?;
        let tangent_extension = 2.0 * polyline_length(&wrapped);
        let tangent_wrapped_turns = tangent_closed_edge_vector_writhe(&wrapped, tangent_extension)?;
        let tangent_control_turns = tangent_closed_edge_vector_writhe(control, tangent_extension)?;
        let tangent_delta_1x =
            tangent_closed_edge_vector_writhe(&wrapped, tangent_extension * 0.5)?
                - tangent_closed_edge_vector_writhe(control, tangent_extension * 0.5)?;
        let tangent_delta_4x =
            tangent_closed_edge_vector_writhe(&wrapped, tangent_extension * 2.0)?
                - tangent_closed_edge_vector_writhe(control, tangent_extension * 2.0)?;
        let closure_ensemble = tangent_closure_ensemble_differential_writhe(
            &wrapped,
            control,
            ClosureEnsembleSettings {
                samples: 256,
                seed: 20_261_118,
                extension_min: tangent_extension * 0.5,
                extension_max: tangent_extension * 2.0,
                confidence: 0.95,
            },
        )?;
        closure_ensemble_rows.push(format!(
            "{entry},256,{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6}",
            tangent_extension * 0.5,
            tangent_extension * 2.0,
            closure_ensemble.mean_turns,
            closure_ensemble.lower_turns,
            closure_ensemble.upper_turns,
            closure_ensemble.minimum_turns,
            closure_ensemble.maximum_turns,
        ));
        let centerline_tangent_extension = 2.0 * polyline_length(&centerline);
        let centerline_tangent_delta_1x =
            tangent_closed_edge_vector_writhe(&centerline, centerline_tangent_extension * 0.5)?
                - tangent_closed_edge_vector_writhe(
                    &control_centerline,
                    centerline_tangent_extension * 0.5,
                )?;
        let centerline_tangent_delta_2x =
            tangent_closed_edge_vector_writhe(&centerline, centerline_tangent_extension)?
                - tangent_closed_edge_vector_writhe(
                    &control_centerline,
                    centerline_tangent_extension,
                )?;
        let centerline_tangent_delta_4x =
            tangent_closed_edge_vector_writhe(&centerline, centerline_tangent_extension * 2.0)?
                - tangent_closed_edge_vector_writhe(
                    &control_centerline,
                    centerline_tangent_extension * 2.0,
                )?;
        let strand_chord = norm(sub(*wrapped.last().unwrap(), wrapped[0]));
        let centerline_chord = norm(sub(*centerline.last().unwrap(), centerline[0]));
        let mut hermite_fields = vec![entry.to_owned()];
        for scale_factor in [0.5, 1.0, 2.0] {
            let strand_delta =
                hermite_closed_edge_vector_writhe(&wrapped, strand_chord * scale_factor, 16)?
                    - hermite_closed_edge_vector_writhe(control, strand_chord * scale_factor, 16)?;
            let centerline_delta = hermite_closed_edge_vector_writhe(
                &centerline,
                centerline_chord * scale_factor,
                16,
            )? - hermite_closed_edge_vector_writhe(
                &control_centerline,
                centerline_chord * scale_factor,
                16,
            )?;
            hermite_fields.push(format!("{strand_delta:.6}"));
            hermite_fields.push(format!("{centerline_delta:.6}"));
        }
        hermite_closure_rows.push(hermite_fields.join(","));
        let closure_axis = oriented_axis(&centerline)?;
        let entry_radial = sub(wrapped[0], centerline[0]);
        let lateral_offset = 5.0 * pair_distance(&wrapped, &partner) / n as f64;
        for margin_factor in [1.0, 3.0, 10.0] {
            let axial_margin = centerline_chord * margin_factor;
            let strand_delta = planar_axis_closed_edge_vector_writhe(
                &wrapped,
                closure_axis,
                entry_radial,
                axial_margin,
                lateral_offset,
            )? - planar_axis_closed_edge_vector_writhe(
                control,
                closure_axis,
                entry_radial,
                axial_margin,
                lateral_offset,
            )?;
            let centerline_delta = planar_axis_closed_edge_vector_writhe(
                &centerline,
                closure_axis,
                entry_radial,
                axial_margin,
                lateral_offset,
            )? - planar_axis_closed_edge_vector_writhe(
                &control_centerline,
                closure_axis,
                entry_radial,
                axial_margin,
                lateral_offset,
            )?;
            planar_closure_rows.push(format!(
                "{entry},{margin_factor:.1},{lateral_offset:.6},{strand_delta:.6},{centerline_delta:.6}"
            ));
        }
        let indicatrix_reference = normalize(sub(
            *centerline.last().ok_or("empty centerline")?,
            centerline[0],
        ))
        .ok_or("degenerate centerline reference")?;
        let axis_reference = oriented_axis(&centerline)?;
        let indicatrix_wrapped_turns =
            tangent_indicatrix_writhe_with_reference(&wrapped, indicatrix_reference)?;
        let indicatrix_control_turns =
            tangent_indicatrix_writhe_with_reference(control, indicatrix_reference)?;
        let indicatrix_centerline_turns =
            tangent_indicatrix_writhe_with_reference(&centerline, indicatrix_reference)?;
        let indicatrix_delta_turns = indicatrix_wrapped_turns - indicatrix_control_turns;
        let homotopy20 = indicatrix_homotopy(&wrapped, control, indicatrix_reference, 20)?;
        let homotopy40 = indicatrix_homotopy(&wrapped, control, indicatrix_reference, 40)?;
        let homotopy80 = indicatrix_homotopy(&wrapped, control, indicatrix_reference, 80)?;
        let quadratic_homotopy = indicatrix_homotopy_schedule(
            &wrapped,
            control,
            indicatrix_reference,
            &quadratic_schedule,
        )?;
        let smooth_homotopy = indicatrix_homotopy_schedule(
            &wrapped,
            control,
            indicatrix_reference,
            &smooth_schedule,
        )?;
        let axis_reference_homotopy = indicatrix_homotopy(&wrapped, control, axis_reference, 40)?;
        let axis_reference_centerline_homotopy =
            indicatrix_homotopy(&centerline, &control_centerline, axis_reference, 40)?;
        let centerline_block_values = indicatrix_homotopy_block_deltas(
            &centerline,
            &control_centerline,
            axis_reference,
            40,
            0.5,
        )?;
        let centerline_block_interval = mean_ci(&centerline_block_values, bootstrap_settings)?;
        centerline_homotopy_values.push(axis_reference_centerline_homotopy.continuous_delta_turns);
        centerline_homotopy_rows.push(format!(
            "{entry},{:.6},{},{:.6},{:.6},{:.6},{:.6}",
            axis_reference_centerline_homotopy.continuous_delta_turns,
            axis_reference_centerline_homotopy.final_branch_k,
            centerline_block_interval.estimate,
            centerline_block_interval.lower,
            centerline_block_interval.upper,
            axis_reference_centerline_homotopy.max_step_jump_turns,
        ));
        for (refinement_index, subdivisions) in [4_usize, 8, 16, 32].into_iter().enumerate() {
            let geodesic_strand_delta =
                geodesic_differential_writhe(&wrapped, control, subdivisions)?;
            let geodesic_centerline_delta =
                geodesic_differential_writhe(&centerline, &control_centerline, subdivisions)?;
            geodesic_refinement_values[refinement_index].push(geodesic_centerline_delta);
            geodesic_refinement_rows.push(format!(
                "{entry},{subdivisions},{geodesic_strand_delta:.6},{geodesic_centerline_delta:.6}"
            ));
            if subdivisions == 16 {
                geodesic_centerline_values.push(geodesic_centerline_delta);
                geodesic_closure_rows.push(format!(
                    "{entry},{geodesic_strand_delta:.6},{geodesic_centerline_delta:.6},16"
                ));
            }
        }
        let geodesic_window_values =
            geodesic_differential_window_deltas(&centerline, &control_centerline, 0.5, 16)?;
        let geodesic_window_interval = mean_ci(&geodesic_window_values, bootstrap_settings)?;
        geodesic_window_means.push(geodesic_window_interval.estimate);
        let geodesic_window_max = geodesic_window_values
            .iter()
            .map(|value| value.abs())
            .fold(0.0, f64::max);
        geodesic_window_rows.push(format!(
            "{entry},0.50,{},{:.6},{:.6},{:.6},{:.6},{:.6}",
            geodesic_window_values.len(),
            geodesic_centerline_values
                .last()
                .copied()
                .unwrap_or_default(),
            geodesic_window_interval.estimate,
            geodesic_window_interval.lower,
            geodesic_window_interval.upper,
            geodesic_window_max,
        ));
        reference_sensitivity_rows.push(format!(
            "{entry},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{},{:.6}",
            indicatrix_reference[0],
            indicatrix_reference[1],
            indicatrix_reference[2],
            axis_reference[0],
            axis_reference[1],
            axis_reference[2],
            homotopy40.continuous_delta_turns,
            axis_reference_homotopy.continuous_delta_turns,
            axis_reference_homotopy.final_branch_k,
            axis_reference_centerline_homotopy.continuous_delta_turns,
        ));
        tangent_delta_values.push(tangent_wrapped_turns - tangent_control_turns);
        homotopy_delta_values.push(homotopy40.continuous_delta_turns);
        control_sensitivity_rows.push(format!(
            "{entry},{:.6},{:.6},{:.6},{:.6},{:.6}",
            writhe8.control.edge_turns,
            observed_phase_control_edge_turns,
            writhe8.edge_delta_turns,
            strand_a_edge_turns - observed_phase_control_edge_turns,
            centerline_edge_turns,
        ));
        closure_rows.push(format!(
            "{entry},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6}",
            writhe8.edge_delta_turns,
            closed_wrapped_turns,
            closed_control_turns,
            closed_wrapped_turns - closed_control_turns,
            tangent_extension,
            tangent_wrapped_turns,
            tangent_control_turns,
            tangent_wrapped_turns - tangent_control_turns,
            tangent_delta_1x,
            tangent_delta_4x,
            centerline_tangent_delta_2x,
            centerline_tangent_delta_1x,
            centerline_tangent_delta_4x,
            indicatrix_wrapped_turns,
            indicatrix_control_turns,
            indicatrix_wrapped_turns - indicatrix_control_turns,
            indicatrix_centerline_turns,
            centerline_edge_turns,
        ));
        indicatrix_rows.push(format!(
            "{entry},{indicatrix_delta_turns:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6}",
            indicatrix_delta_turns - 4.0,
            indicatrix_delta_turns - 2.0,
            indicatrix_delta_turns,
            indicatrix_delta_turns + 2.0,
            indicatrix_delta_turns + 4.0,
            tangent_wrapped_turns - tangent_control_turns,
            centerline_edge_turns,
        ));
        indicatrix_homotopy_rows.push(format!(
            "{entry},20,{:.6},{},{:.6},40,{:.6},{},{:.6},80,{:.6},{},{:.6},{indicatrix_delta_turns:.6}",
            homotopy20.continuous_delta_turns,
            homotopy20.final_branch_k,
            homotopy20.max_step_jump_turns,
            homotopy40.continuous_delta_turns,
            homotopy40.final_branch_k,
            homotopy40.max_step_jump_turns,
            homotopy80.continuous_delta_turns,
            homotopy80.final_branch_k,
            homotopy80.max_step_jump_turns,
        ));
        indicatrix_path_rows.push(format!(
            "{entry},{:.6},{},{:.6},{},{:.6},{},{:.6}",
            homotopy80.continuous_delta_turns,
            homotopy80.final_branch_k,
            quadratic_homotopy.continuous_delta_turns,
            quadratic_homotopy.final_branch_k,
            smooth_homotopy.continuous_delta_turns,
            smooth_homotopy.final_branch_k,
            homotopy80.max_step_jump_turns,
        ));
        orientation_rows.push(format!(
            "{entry},{},{},{},{},{:.6},{:.6},{},{:.6},{:.6},{:.6},{:.6},{:.6},{:.8},{:.8}",
            duplex.chain_ids[0],
            duplex.chain_ids[1],
            n,
            partner_reversed,
            direct_pair_distance,
            reversed_pair_distance,
            if strand_a_edge_turns.signum() == strand_b_edge_turns.signum() {
                "same"
            } else {
                "opposite"
            },
            strand_a_edge_turns,
            strand_b_edge_turns,
            (strand_a_edge_turns - strand_b_edge_turns).abs(),
            centerline_edge_turns,
            (strand_a_edge_turns - centerline_edge_turns).abs(),
            centerline_pitch_turns_per_angstrom,
            local_phase_slope_turns_per_residue,
        ));
        let uncertainty = uncertainty_row(
            entry,
            &fine,
            &wrapped,
            control,
            (
                writhe8.simpson_delta_turns,
                homotopy40.continuous_delta_turns,
                indicatrix_reference,
            ),
            (
                axis_angle_deg,
                axis_window_interval.lower,
                axis_window_interval.upper,
            ),
            bootstrap_settings,
        )?;
        uncertainty_rows.push(uncertainty);
        delta_values.push(writhe8.simpson_delta_turns);
        axis_values.push(axis_angle_deg);
        rows.push(format!(
            "{entry},{},{},{:.6},{:.6},{:.6},{},{},{},{},{},{},{:.6},{:.6},{:.6},{:.6},{},{},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6}",
            duplex.chain_ids[0],
            duplex.chain_ids[1],
            coarse_metrics.multipass_fraction,
            fine_metrics.multipass_fraction,
            fine_metrics.mean_k,
            fine_metrics.max_k,
            fine_metrics.births,
            fine_metrics.deaths,
            fine_metrics.merges,
            fine_metrics.splits,
            fine_metrics.isolated,
            axis_angle_deg,
            control_coarse_metrics.multipass_fraction,
            control_fine_metrics.multipass_fraction,
            control_fine_metrics.mean_k,
            control_fine_metrics.max_k,
            writhe8.wrapped.exact_fallback_pairs,
            writhe8.control.exact_fallback_pairs,
            writhe8.wrapped.edge_turns,
            writhe8.control.edge_turns,
            writhe8.edge_delta_turns,
            writhe8.simpson_delta_turns,
            writhe8.abs_delta_disagreement,
            (writhe8.simpson_delta_turns - writhe4.simpson_delta_turns).abs(),
            (writhe8.simpson_delta_turns + mirrored.simpson_delta_turns).abs(),
            mirrored.simpson_delta_turns,
        ));
    }
    let header = "entry,chain_a,chain_b,coarse_multipass_fraction,fine_multipass_fraction,fine_mean_k,fine_max_k,births,deaths,merges,splits,isolated,axis_angle_deg,control_coarse_multipass_fraction,control_fine_multipass_fraction,control_fine_mean_k,control_fine_max_k,wrapped_exact_fallback_pairs,control_exact_fallback_pairs,wrapped_edge_turns,control_edge_turns,edge_delta_turns,simpson_delta_turns,edge_simpson_abs_diff,simpson_refinement_abs_diff,mirror_antisymmetry_abs_diff,mirrored_simpson_delta_turns\n";
    let output = format!("{header}{}\n", rows.join("\n"));
    let path = Path::new("results/wrapped-nucleosome-validation.csv");
    if let Some(parent) = path.parent() {
        fs::create_dir_all(parent).map_err(|e| e.to_string())?;
    }
    fs::write(path, output).map_err(|e| e.to_string())?;
    let orientation_header = "entry,chain_a,chain_b,matched_residues,partner_reversed,direct_pair_distance,reversed_pair_distance,strand_sign_relation,chain_a_edge_turns,chain_b_edge_turns,abs_strand_writhe_difference,centerline_edge_turns,abs_chain_a_centerline_difference,centerline_pitch_turns_per_angstrom,local_phase_slope_turns_per_residue\n";
    let orientation_output = format!("{orientation_header}{}\n", orientation_rows.join("\n"));
    let orientation_path = Path::new("results/wrapped-nucleosome-orientation.csv");
    fs::write(orientation_path, orientation_output).map_err(|e| e.to_string())?;
    let control_sensitivity_header = "entry,nominal_control_edge_turns,observed_phase_control_edge_turns,nominal_delta_turns,observed_phase_delta_turns,centerline_edge_turns\n";
    let control_sensitivity_output = format!(
        "{control_sensitivity_header}{}\n",
        control_sensitivity_rows.join("\n")
    );
    let control_sensitivity_path = Path::new("results/wrapped-nucleosome-control-sensitivity.csv");
    fs::write(control_sensitivity_path, control_sensitivity_output).map_err(|e| e.to_string())?;
    let transported_control_header = "entry,transported_local_phase_slope_turns_per_residue,nominal_open_delta_turns,transported_open_delta_turns,nominal_centerline_delta_turns,transported_centerline_delta_turns\n";
    let transported_control_output = format!(
        "{transported_control_header}{}\n",
        transported_control_rows.join("\n")
    );
    let transported_control_path = Path::new("results/wrapped-nucleosome-transported-control.csv");
    fs::write(transported_control_path, transported_control_output).map_err(|e| e.to_string())?;
    let transported_open_interval = mean_ci(&transported_open_values, bootstrap_settings)?;
    let transported_centerline_interval =
        mean_ci(&transported_centerline_values, bootstrap_settings)?;
    let transported_summary_path =
        Path::new("results/wrapped-nucleosome-transported-control-summary.csv");
    fs::write(
        transported_summary_path,
        format!(
            "estimand,n,mean_turns,ci_low,ci_high\ntransported_open_delta,{},{:.6},{:.6},{:.6}\ntransported_centerline_delta,{},{:.6},{:.6},{:.6}\n",
            transported_open_values.len(),
            transported_open_interval.estimate,
            transported_open_interval.lower,
            transported_open_interval.upper,
            transported_centerline_values.len(),
            transported_centerline_interval.estimate,
            transported_centerline_interval.lower,
            transported_centerline_interval.upper,
        ),
    )
    .map_err(|e| e.to_string())?;
    let paper_proxy_header = "entry,wrapped_sht_axis_winding_turns,control_sht_axis_winding_turns,sht_axis_winding_delta_turns\n";
    let paper_proxy_output = format!("{paper_proxy_header}{}\n", paper_proxy_rows.join("\n"));
    let paper_proxy_path = Path::new("results/wrapped-nucleosome-paper-sht-winding.csv");
    fs::write(paper_proxy_path, paper_proxy_output).map_err(|e| e.to_string())?;
    let paper_proxy_interval = mean_ci(&paper_proxy_values, bootstrap_settings)?;
    let paper_proxy_summary_path =
        Path::new("results/wrapped-nucleosome-paper-sht-winding-summary.csv");
    fs::write(
        paper_proxy_summary_path,
        format!(
            "estimand,n,mean_turns,ci_low,ci_high\npaper_sht_axis_winding_delta,{},{:.6},{:.6},{:.6}\n",
            paper_proxy_values.len(),
            paper_proxy_interval.estimate,
            paper_proxy_interval.lower,
            paper_proxy_interval.upper,
        ),
    )
    .map_err(|e| e.to_string())?;
    let closure_header = "entry,open_delta_turns,closed_wrapped_turns,closed_control_turns,closed_delta_turns,tangent_extension_2x,tangent_wrapped_turns_2x,tangent_control_turns_2x,tangent_delta_turns_2x,tangent_delta_turns_1x,tangent_delta_turns_4x,centerline_tangent_delta_turns_2x,centerline_tangent_delta_turns_1x,centerline_tangent_delta_turns_4x,indicatrix_wrapped_turns,indicatrix_control_turns,indicatrix_delta_turns,indicatrix_centerline_turns,centerline_edge_turns\n";
    let closure_output = format!("{closure_header}{}\n", closure_rows.join("\n"));
    let closure_path = Path::new("results/wrapped-nucleosome-closure-sensitivity.csv");
    fs::write(closure_path, closure_output).map_err(|e| e.to_string())?;
    let closure_ensemble_header = "entry,samples,extension_min_angstrom,extension_max_angstrom,mean_delta_turns,ci_low_delta_turns,ci_high_delta_turns,min_delta_turns,max_delta_turns\n";
    let closure_ensemble_output = format!(
        "{closure_ensemble_header}{}\n",
        closure_ensemble_rows.join("\n")
    );
    let closure_ensemble_path = Path::new("results/wrapped-nucleosome-closure-ensemble.csv");
    fs::write(closure_ensemble_path, closure_ensemble_output).map_err(|e| e.to_string())?;
    let indicatrix_header = "entry,raw_indicatrix_delta_turns,branch_minus2_turns,branch_minus1_turns,branch_zero_turns,branch_plus1_turns,branch_plus2_turns,tangent_delta_2x_turns,centerline_edge_turns\n";
    let indicatrix_output = format!("{indicatrix_header}{}\n", indicatrix_rows.join("\n"));
    let indicatrix_path = Path::new("results/wrapped-nucleosome-indicatrix-branches.csv");
    fs::write(indicatrix_path, indicatrix_output).map_err(|e| e.to_string())?;
    let homotopy_header = "entry,steps_20,delta_20_turns,branch_20,max_jump_20_turns,steps_40,delta_40_turns,branch_40,max_jump_40_turns,steps_80,delta_80_turns,branch_80,max_jump_80_turns,raw_final_delta_turns\n";
    let homotopy_output = format!("{homotopy_header}{}\n", indicatrix_homotopy_rows.join("\n"));
    let homotopy_path = Path::new("results/wrapped-nucleosome-indicatrix-homotopy.csv");
    fs::write(homotopy_path, homotopy_output).map_err(|e| e.to_string())?;
    let path_header = "entry,linear_delta_turns,linear_branch_k,quadratic_delta_turns,quadratic_branch_k,smoothstep_delta_turns,smoothstep_branch_k,linear_max_jump_turns\n";
    let path_output = format!("{path_header}{}\n", indicatrix_path_rows.join("\n"));
    let path_sensitivity_path =
        Path::new("results/wrapped-nucleosome-indicatrix-path-sensitivity.csv");
    fs::write(path_sensitivity_path, path_output).map_err(|e| e.to_string())?;
    let reference_header = "entry,endpoint_reference_x,endpoint_reference_y,endpoint_reference_z,axis_reference_x,axis_reference_y,axis_reference_z,endpoint_homotopy_delta_turns,axis_homotopy_delta_turns,axis_homotopy_branch,axis_centerline_homotopy_delta_turns\n";
    let reference_output = format!(
        "{reference_header}{}\n",
        reference_sensitivity_rows.join("\n")
    );
    let reference_path = Path::new("results/wrapped-nucleosome-reference-sensitivity.csv");
    fs::write(reference_path, reference_output).map_err(|e| e.to_string())?;
    let hermite_header = "entry,hermite_0p5_strand_delta_turns,hermite_0p5_centerline_delta_turns,hermite_1p0_strand_delta_turns,hermite_1p0_centerline_delta_turns,hermite_2p0_strand_delta_turns,hermite_2p0_centerline_delta_turns\n";
    let hermite_output = format!("{hermite_header}{}\n", hermite_closure_rows.join("\n"));
    let hermite_path = Path::new("results/wrapped-nucleosome-hermite-closure.csv");
    fs::write(hermite_path, hermite_output).map_err(|e| e.to_string())?;
    let planar_header = "entry,axial_margin_factor,lateral_offset_angstrom,planar_strand_delta_turns,planar_centerline_delta_turns\n";
    let planar_output = format!("{planar_header}{}\n", planar_closure_rows.join("\n"));
    let planar_path = Path::new("results/wrapped-nucleosome-planar-closure.csv");
    fs::write(planar_path, planar_output).map_err(|e| e.to_string())?;
    let morph_header = "entry,fraction_0,delta_0,fraction_25,delta_25,fraction_50,delta_50,fraction_75,delta_75,fraction_100,delta_100\n";
    let morph_output = format!("{morph_header}{}\n", control_morph_rows.join("\n"));
    let morph_path = Path::new("results/wrapped-nucleosome-control-morph.csv");
    fs::write(morph_path, morph_output).map_err(|e| e.to_string())?;
    let morph_interval = if control_morph_crossings.is_empty() {
        None
    } else {
        Some(mean_ci(&control_morph_crossings, bootstrap_settings)?)
    };
    let morph_summary = match morph_interval {
        Some(interval) => format!(
            "estimand,n,mean_fraction,ci_low,ci_high\ncontrol_morph_zero_crossing,{},{:.6},{:.6},{:.6}\n",
            control_morph_crossings.len(),
            interval.estimate,
            interval.lower,
            interval.upper,
        ),
        None => {
            "estimand,n,mean_fraction,ci_low,ci_high\ncontrol_morph_zero_crossing,0,,,\n".into()
        }
    };
    let morph_summary_path = Path::new("results/wrapped-nucleosome-control-morph-uncertainty.csv");
    fs::write(morph_summary_path, morph_summary).map_err(|e| e.to_string())?;
    let midpoint_header =
        "entry,wrapped_edge_turns,control_edge_turns,edge_delta_turns,edge_simpson_abs_diff\n";
    let midpoint_output = format!(
        "{midpoint_header}{}\n",
        control_morph_midpoint_rows.join("\n")
    );
    let midpoint_path = Path::new("results/wrapped-nucleosome-control-morph-midpoint.csv");
    fs::write(midpoint_path, midpoint_output).map_err(|e| e.to_string())?;
    let centerline_homotopy_header = "entry,centerline_homotopy_delta_turns,branch_k,block_mean,block_ci_low,block_ci_high,max_step_jump_turns\n";
    let centerline_homotopy_output = format!(
        "{centerline_homotopy_header}{}\n",
        centerline_homotopy_rows.join("\n")
    );
    let centerline_homotopy_path = Path::new("results/wrapped-nucleosome-centerline-homotopy.csv");
    fs::write(centerline_homotopy_path, centerline_homotopy_output).map_err(|e| e.to_string())?;
    let centerline_summary = mean_ci(&centerline_homotopy_values, bootstrap_settings)?;
    let centerline_summary_output = format!(
        "estimand,n,mean_turns,ci_low,ci_high\ncenterline_homotopy_40,{},{:.6},{:.6},{:.6}\n",
        centerline_homotopy_values.len(),
        centerline_summary.estimate,
        centerline_summary.lower,
        centerline_summary.upper,
    );
    let centerline_summary_path =
        Path::new("results/wrapped-nucleosome-centerline-homotopy-summary.csv");
    fs::write(centerline_summary_path, centerline_summary_output).map_err(|e| e.to_string())?;
    let geodesic_header =
        "entry,strand_geodesic_delta_turns,centerline_geodesic_delta_turns,subdivisions\n";
    let geodesic_output = format!("{geodesic_header}{}\n", geodesic_closure_rows.join("\n"));
    let geodesic_path = Path::new("results/wrapped-nucleosome-geodesic-closure.csv");
    fs::write(geodesic_path, geodesic_output).map_err(|e| e.to_string())?;
    let geodesic_summary = mean_ci(&geodesic_centerline_values, bootstrap_settings)?;
    let geodesic_summary_output = format!(
        "estimand,n,mean_turns,ci_low,ci_high\ncenterline_geodesic_closure_16,{},{:.6},{:.6},{:.6}\n",
        geodesic_centerline_values.len(),
        geodesic_summary.estimate,
        geodesic_summary.lower,
        geodesic_summary.upper,
    );
    let geodesic_summary_path =
        Path::new("results/wrapped-nucleosome-geodesic-closure-summary.csv");
    fs::write(geodesic_summary_path, geodesic_summary_output).map_err(|e| e.to_string())?;
    let geodesic_refinement_header =
        "entry,subdivisions,strand_geodesic_delta_turns,centerline_geodesic_delta_turns\n";
    let geodesic_refinement_output = format!(
        "{geodesic_refinement_header}{}\n",
        geodesic_refinement_rows.join("\n")
    );
    let geodesic_refinement_path =
        Path::new("results/wrapped-nucleosome-geodesic-closure-refinement.csv");
    fs::write(geodesic_refinement_path, geodesic_refinement_output).map_err(|e| e.to_string())?;
    let geodesic_refinement_summary = [4_usize, 8, 16, 32]
        .into_iter()
        .zip(geodesic_refinement_values)
        .map(|(subdivisions, values)| {
            let interval = mean_ci(&values, bootstrap_settings)?;
            Ok::<String, String>(format!(
                "{subdivisions},{},{:.6},{:.6},{:.6}",
                values.len(),
                interval.estimate,
                interval.lower,
                interval.upper
            ))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let geodesic_refinement_summary_path =
        Path::new("results/wrapped-nucleosome-geodesic-closure-refinement-summary.csv");
    fs::write(
        geodesic_refinement_summary_path,
        format!(
            "subdivisions,n,mean_centerline_turns,ci_low,ci_high\n{}\n",
            geodesic_refinement_summary.join("\n")
        ),
    )
    .map_err(|e| e.to_string())?;
    let geodesic_window_header = "entry,window_fraction,window_count,full_centerline_turns,window_mean,window_ci_low,window_ci_high,window_max_abs\n";
    let geodesic_window_output = format!(
        "{geodesic_window_header}{}\n",
        geodesic_window_rows.join("\n")
    );
    let geodesic_window_path = Path::new("results/wrapped-nucleosome-geodesic-window.csv");
    fs::write(geodesic_window_path, geodesic_window_output).map_err(|e| e.to_string())?;
    let geodesic_window_summary = mean_ci(&geodesic_window_means, bootstrap_settings)?;
    let geodesic_window_summary_path =
        Path::new("results/wrapped-nucleosome-geodesic-window-summary.csv");
    fs::write(
        geodesic_window_summary_path,
        format!(
            "estimand,n,mean_turns,ci_low,ci_high\ncenterline_geodesic_window_mean_50,{},{:.6},{:.6},{:.6}\n",
            geodesic_window_means.len(),
            geodesic_window_summary.estimate,
            geodesic_window_summary.lower,
            geodesic_window_summary.upper,
        ),
    )
    .map_err(|e| e.to_string())?;
    let convention_summary = [
        ("open_edge_delta", &delta_values),
        ("tangent_extension_2x_delta", &tangent_delta_values),
        ("indicatrix_homotopy_40_delta", &homotopy_delta_values),
    ]
    .into_iter()
    .map(|(name, values)| {
        let interval = mean_ci(values, bootstrap_settings)?;
        Ok::<String, String>(format!(
            "{name},{},{:.6},{:.6},{:.6}",
            values.len(),
            interval.estimate,
            interval.lower,
            interval.upper
        ))
    })
    .collect::<Result<Vec<_>, _>>()?;
    let convention_header = "estimand,n,mean_turns,ci_low,ci_high\n";
    let convention_output = format!("{convention_header}{}\n", convention_summary.join("\n"));
    let convention_path = Path::new("results/wrapped-nucleosome-writhe-convention-summary.csv");
    fs::write(convention_path, convention_output).map_err(|e| e.to_string())?;
    let uncertainty_header = "entry,delta_wr_full,delta_wr_window_mean,delta_wr_ci_low,delta_wr_ci_high,multipass_point,multipass_ci_low,multipass_ci_high,mean_k_point,mean_k_ci_low,mean_k_ci_high,max_k_point,max_k_ci_low,max_k_ci_high,birth_rate_point,birth_rate_ci_low,birth_rate_ci_high,death_rate_point,death_rate_ci_low,death_rate_ci_high,merge_rate_point,merge_rate_ci_low,merge_rate_ci_high,split_rate_point,split_rate_ci_low,split_rate_ci_high,axis_angle_point,axis_angle_ci_low,axis_angle_ci_high,homotopy_delta_point,homotopy_ci_low,homotopy_ci_high,homotopy_block_fraction,homotopy_block_mean,homotopy_block_ci_low,homotopy_block_ci_high\n";
    let aggregate_delta = mean_ci(&delta_values, bootstrap_settings)?;
    let aggregate_axis = mean_ci(&axis_values, bootstrap_settings)?;
    let mut aggregate_fields = vec![
        "ALL_STRUCTURES".to_owned(),
        format_interval_value(aggregate_delta.estimate),
        String::new(),
        format_interval_value(aggregate_delta.lower),
        format_interval_value(aggregate_delta.upper),
    ];
    aggregate_fields.extend((0..21).map(|_| String::new()));
    aggregate_fields.extend([
        format_interval_value(aggregate_axis.estimate),
        format_interval_value(aggregate_axis.lower),
        format_interval_value(aggregate_axis.upper),
    ]);
    aggregate_fields.extend([String::new(), String::new(), String::new()]);
    let aggregate = format!("{}\n", aggregate_fields.join(","));
    let uncertainty_output = format!(
        "{uncertainty_header}{}\n{}",
        uncertainty_rows.join("\n"),
        aggregate
    );
    let uncertainty_path = Path::new("results/wrapped-nucleosome-uncertainty.csv");
    fs::write(uncertainty_path, uncertainty_output).map_err(|e| e.to_string())?;
    println!("wrote {}", path.display());
    println!("wrote {}", orientation_path.display());
    println!("wrote {}", control_sensitivity_path.display());
    println!("wrote {}", closure_path.display());
    println!("wrote {}", closure_ensemble_path.display());
    println!("wrote {}", indicatrix_path.display());
    println!("wrote {}", homotopy_path.display());
    println!("wrote {}", path_sensitivity_path.display());
    println!("wrote {}", convention_path.display());
    println!("wrote {}", uncertainty_path.display());
    Ok(())
}

fn profile(
    duplex: &Duplex,
    cell_size: f64,
) -> Result<shtdna::sht::helical::HelicalProfile, String> {
    analyze_helical(
        duplex,
        &HelicalSettings {
            requested_slices: 48,
            raster: RasterSettings {
                cell_size,
                ..Default::default()
            },
            ..Default::default()
        },
    )
}

fn metrics(profile: &shtdna::sht::helical::HelicalProfile) -> Metrics {
    let lo = profile.slices.len() / 4;
    let hi = profile.slices.len() - profile.slices.len() / 4;
    let interior = &profile.slices[lo..hi.max(lo + 1)];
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
    let count = |kind| {
        profile
            .lineage
            .events
            .iter()
            .filter(|event| event.kind == kind)
            .count()
    };
    Metrics {
        multipass_fraction: multipass,
        mean_k,
        max_k,
        births: count(shtdna::sht::lineage::ComponentEventKind::Birth),
        deaths: count(shtdna::sht::lineage::ComponentEventKind::Death),
        merges: count(shtdna::sht::lineage::ComponentEventKind::Merge),
        splits: count(shtdna::sht::lineage::ComponentEventKind::Split),
        isolated: count(shtdna::sht::lineage::ComponentEventKind::Isolated),
    }
}

fn uncertainty_row(
    entry: &str,
    profile: &shtdna::sht::helical::HelicalProfile,
    wrapped: &[V3],
    control: &[V3],
    point_estimates: (f64, f64, V3),
    axis_summary: (f64, f64, f64),
    settings: BootstrapSettings,
) -> Result<String, String> {
    let (delta_wr_point, homotopy_delta_point, indicatrix_reference) = point_estimates;
    let (axis_angle, axis_lower, axis_upper) = axis_summary;
    let lo = profile.slices.len() / 4;
    let hi = profile.slices.len() - profile.slices.len() / 4;
    let interior = &profile.slices[lo..hi.max(lo + 1)];
    let multipass_events: Vec<bool> = interior
        .iter()
        .map(|slice| slice.components.len() >= 3)
        .collect();
    let k_values: Vec<f64> = interior
        .iter()
        .map(|slice| slice.components.len() as f64)
        .collect();
    let multipass = fraction_ci(&multipass_events, settings)?;
    let mean_k = mean_ci(&k_values, settings)?;
    let max_k = max_ci(&k_values, settings)?;
    let birth_rate = event_rate_ci(profile, ComponentEventKind::Birth, settings)?;
    let death_rate = event_rate_ci(profile, ComponentEventKind::Death, settings)?;
    let merge_rate = event_rate_ci(profile, ComponentEventKind::Merge, settings)?;
    let split_rate = event_rate_ci(profile, ComponentEventKind::Split, settings)?;
    let window_values = residue_window_deltas(wrapped, control)?;
    let delta_interval = mean_ci(&window_values, settings)?;
    let homotopy_residue_values =
        indicatrix_homotopy_residue_deltas(wrapped, control, indicatrix_reference, 40)?;
    let homotopy_interval = mean_ci(&homotopy_residue_values, settings)?;
    let homotopy_block_values =
        indicatrix_homotopy_block_deltas(wrapped, control, indicatrix_reference, 40, 0.5)?;
    let homotopy_block_interval = mean_ci(&homotopy_block_values, settings)?;
    let fields = [
        entry.to_owned(),
        format_interval_value(delta_wr_point),
        format_interval_value(delta_interval.estimate),
        format_interval_value(delta_interval.lower),
        format_interval_value(delta_interval.upper),
        format_interval_value(multipass.estimate),
        format_interval_value(multipass.lower),
        format_interval_value(multipass.upper),
        format_interval_value(mean_k.estimate),
        format_interval_value(mean_k.lower),
        format_interval_value(mean_k.upper),
        format_interval_value(max_k.estimate),
        format_interval_value(max_k.lower),
        format_interval_value(max_k.upper),
        format_interval_value(birth_rate.estimate),
        format_interval_value(birth_rate.lower),
        format_interval_value(birth_rate.upper),
        format_interval_value(death_rate.estimate),
        format_interval_value(death_rate.lower),
        format_interval_value(death_rate.upper),
        format_interval_value(merge_rate.estimate),
        format_interval_value(merge_rate.lower),
        format_interval_value(merge_rate.upper),
        format_interval_value(split_rate.estimate),
        format_interval_value(split_rate.lower),
        format_interval_value(split_rate.upper),
        format_interval_value(axis_angle),
        format_interval_value(axis_lower),
        format_interval_value(axis_upper),
        format_interval_value(homotopy_delta_point),
        format_interval_value(homotopy_interval.lower),
        format_interval_value(homotopy_interval.upper),
        "0.5".to_owned(),
        format_interval_value(homotopy_block_interval.estimate),
        format_interval_value(homotopy_block_interval.lower),
        format_interval_value(homotopy_block_interval.upper),
    ];
    Ok(fields.join(","))
}

fn event_rate_ci(
    profile: &shtdna::sht::helical::HelicalProfile,
    kind: ComponentEventKind,
    settings: BootstrapSettings,
) -> Result<BootstrapInterval, String> {
    let lo = profile.slices.len() / 4;
    let hi = profile.slices.len() - profile.slices.len() / 4;
    let mut nodes_per_slice = vec![0.0; profile.slices.len()];
    let mut events_per_slice = vec![0.0; profile.slices.len()];
    for node in &profile.lineage.nodes {
        if node.slice_index < nodes_per_slice.len() {
            nodes_per_slice[node.slice_index] += 1.0;
        }
    }
    for event in &profile.lineage.events {
        if event.kind == kind
            && profile
                .lineage
                .node(event.node)
                .is_some_and(|node| node.slice_index < events_per_slice.len())
        {
            let slice = profile
                .lineage
                .node(event.node)
                .expect("checked above")
                .slice_index;
            events_per_slice[slice] += 1.0;
        }
    }
    let rates: Vec<f64> = (lo..hi.max(lo + 1))
        .map(|slice| {
            if nodes_per_slice[slice] > 0.0 {
                events_per_slice[slice] / nodes_per_slice[slice]
            } else {
                0.0
            }
        })
        .collect();
    mean_ci(&rates, settings)
}

fn residue_window_deltas(wrapped: &[V3], control: &[V3]) -> Result<Vec<f64>, String> {
    let length = wrapped.len().min(control.len());
    if length < 4 {
        return Err("writhe window needs at least four matched residues".into());
    }
    let window = (length / 3).max(4).min(length);
    let step = (window / 2).max(1);
    let mut values = Vec::new();
    let mut start = 0;
    while start + window <= length {
        let end = start + window;
        values.push(
            edge_vector_writhe(&wrapped[start..end])? - edge_vector_writhe(&control[start..end])?,
        );
        start += step;
    }
    if values.is_empty() {
        values.push(
            edge_vector_writhe(&wrapped[..length])? - edge_vector_writhe(&control[..length])?,
        );
    }
    Ok(values)
}

fn residue_window_axis_stability(
    first: &[V3],
    second: &[V3],
    reference_axis: V3,
) -> Result<Vec<f64>, String> {
    let length = first.len().min(second.len());
    if length < 4 {
        return Err("axis-stability window needs at least four matched residues".into());
    }
    let window = (length / 3).max(4).min(length);
    let step = (window / 2).max(1);
    let mut values = Vec::new();
    let mut start = 0;
    while start + window <= length {
        let end = start + window;
        let mut points = Vec::with_capacity(window * 2);
        points.extend_from_slice(&first[start..end]);
        points.extend_from_slice(&second[start..end]);
        values.push(axis_angle(pca_axis(&points)?, reference_axis)?);
        start += step;
    }
    if values.is_empty() {
        let mut points = Vec::with_capacity(length * 2);
        points.extend_from_slice(&first[..length]);
        points.extend_from_slice(&second[..length]);
        values.push(axis_angle(pca_axis(&points)?, reference_axis)?);
    }
    Ok(values)
}

fn format_interval_value(value: f64) -> String {
    format!("{value:.6}")
}

fn zero_crossing(values: &[(f64, f64)]) -> Option<f64> {
    for pair in values.windows(2) {
        let (x0, y0) = pair[0];
        let (x1, y1) = pair[1];
        if y0 == 0.0 {
            return Some(x0);
        }
        if y0.signum() != y1.signum() {
            let denominator = y1 - y0;
            if denominator != 0.0 {
                return Some(x0 - y0 * (x1 - x0) / denominator);
            }
        }
    }
    values.last().and_then(|(x, y)| (*y == 0.0).then_some(*x))
}

fn strands(duplex: &Duplex) -> [Vec<V3>; 2] {
    let mut out = [Vec::new(), Vec::new()];
    for nucleotide in &duplex.nucleotides {
        if nucleotide.strand_index < 2 {
            out[nucleotide.strand_index].push(nucleotide.coordinate);
        }
    }
    out
}

fn straight_control(first: &[V3], second: &[V3]) -> Result<[Vec<V3>; 2], String> {
    straight_control_with_phase(first, second, false)
}

fn straight_control_observed_phase(first: &[V3], second: &[V3]) -> Result<[Vec<V3>; 2], String> {
    straight_control_with_phase(first, second, true)
}

fn straight_control_with_phase(
    first: &[V3],
    second: &[V3],
    observed_phase: bool,
) -> Result<[Vec<V3>; 2], String> {
    if first.len() != second.len() || first.len() < 4 {
        return Err("matched control needs equal strands with at least four points".into());
    }
    let midpoints: Vec<V3> = first
        .iter()
        .zip(second)
        .map(|(a, b)| scale(add(*a, *b), 0.5))
        .collect();
    // PCA returns an unoriented line.  The straight control must follow the
    // deposited residue direction, otherwise an arbitrary axis sign can make
    // its local helix opposite-handed to the wrapped strand and manufacture a
    // branch-sized differential writhe.
    let axis = oriented_axis(&midpoints)?;
    let frame = transverse_frame(axis)?;
    let phases: Vec<f64> = first
        .iter()
        .zip(second)
        .map(|(a, b)| scale(sub(*a, *b), 0.5))
        .map(|radial| dot(radial, frame.1).atan2(dot(radial, frame.0)))
        .collect();
    let unwrapped = unwrap(&phases);
    let observed_slope = median(
        &unwrapped
            .windows(2)
            .map(|window| window[1] - window[0])
            .collect::<Vec<_>>(),
    )
    .ok_or("no phase increments")?;
    let slope = if observed_phase {
        observed_slope
    } else {
        observed_slope.signum() * 2.0 * std::f64::consts::PI / 10.5
    };
    straight_control_with_slope(first, second, slope / (2.0 * std::f64::consts::PI))
}

fn straight_control_with_slope(
    first: &[V3],
    second: &[V3],
    slope_turns_per_residue: f64,
) -> Result<[Vec<V3>; 2], String> {
    if first.len() != second.len() || first.len() < 4 {
        return Err("matched control needs equal strands with at least four points".into());
    }
    if !slope_turns_per_residue.is_finite() {
        return Err("matched control phase slope must be finite".into());
    }
    let midpoints: Vec<V3> = first
        .iter()
        .zip(second)
        .map(|(a, b)| scale(add(*a, *b), 0.5))
        .collect();
    // PCA returns an unoriented line.  The straight control must follow the
    // deposited residue direction, otherwise an arbitrary axis sign can make
    // its local helix opposite-handed to the wrapped strand and manufacture a
    // branch-sized differential writhe.
    let axis = oriented_axis(&midpoints)?;
    let origin = mean(&midpoints).ok_or("empty midpoint list")?;
    let frame = transverse_frame(axis)?;
    let radii: Vec<f64> = first
        .iter()
        .zip(second)
        .map(|(a, b)| scale(sub(*a, *b), 0.5))
        .map(|radial| dot(radial, radial).sqrt())
        .collect();
    let radius = median(&radii).ok_or("no radius estimate")?;
    let phases: Vec<f64> = first
        .iter()
        .zip(second)
        .map(|(a, b)| scale(sub(*a, *b), 0.5))
        .map(|radial| dot(radial, frame.1).atan2(dot(radial, frame.0)))
        .collect();
    let unwrapped = unwrap(&phases);
    let slope = slope_turns_per_residue * 2.0 * std::f64::consts::PI;
    let first_phase = unwrapped[0];
    let mut heights = vec![0.0; first.len()];
    for index in 1..heights.len() {
        heights[index] = heights[index - 1] + norm(sub(midpoints[index], midpoints[index - 1]));
    }
    let control_first: Vec<V3> = first
        .iter()
        .enumerate()
        .map(|(index, _)| {
            let center = add(
                origin,
                scale(axis, heights[index] - heights[heights.len() / 2]),
            );
            let phase = first_phase + slope * index as f64;
            add(
                center,
                add(
                    scale(frame.0, radius * phase.cos()),
                    scale(frame.1, radius * phase.sin()),
                ),
            )
        })
        .collect();
    let control_second: Vec<V3> = first
        .iter()
        .enumerate()
        .map(|(index, _)| {
            let center = add(
                origin,
                scale(axis, heights[index] - heights[heights.len() / 2]),
            );
            let phase = first_phase + slope * index as f64;
            add(
                center,
                add(
                    scale(frame.0, -radius * phase.cos()),
                    scale(frame.1, -radius * phase.sin()),
                ),
            )
        })
        .collect();
    Ok([control_first, control_second])
}

fn oriented_axis(points: &[V3]) -> Result<V3, String> {
    if points.len() < 2 {
        return Err("axis orientation needs at least two midpoint samples".into());
    }
    let mut axis = pca_axis(points)?;
    let progression = sub(points[points.len() - 1], points[0]);
    if dot(axis, progression) < 0.0 {
        axis = scale(axis, -1.0);
    }
    Ok(axis)
}

fn local_phase_slope(first: &[V3], second: &[V3]) -> Result<f64, String> {
    if first.len() != second.len() || first.len() < 4 {
        return Err("local phase needs equal strands with at least four points".into());
    }
    let midpoints: Vec<V3> = first
        .iter()
        .zip(second)
        .map(|(a, b)| scale(add(*a, *b), 0.5))
        .collect();
    let axis = oriented_axis(&midpoints)?;
    let frame = transverse_frame(axis)?;
    let phases: Vec<f64> = first
        .iter()
        .zip(second)
        .map(|(a, b)| {
            let radial = scale(sub(*a, *b), 0.5);
            let relative = sub(radial, scale(axis, dot(radial, axis)));
            dot(relative, frame.1).atan2(dot(relative, frame.0))
        })
        .collect();
    let unwrapped = unwrap(&phases);
    let increments: Vec<f64> = unwrapped
        .windows(2)
        .map(|window| window[1] - window[0])
        .collect();
    let slope = median(&increments).ok_or("local phase has no increments")?;
    Ok(slope / (2.0 * std::f64::consts::PI))
}

fn align_partner(first: &[V3], second: &[V3]) -> Vec<V3> {
    let direct = pair_distance(first, second);
    let reversed_points: Vec<V3> = second.iter().rev().copied().collect();
    let reversed = pair_distance(first, &reversed_points);
    if reversed < direct {
        reversed_points
    } else {
        second.to_vec()
    }
}

fn pair_distance(first: &[V3], second: &[V3]) -> f64 {
    first
        .iter()
        .zip(second)
        .map(|(a, b)| norm(sub(*a, *b)))
        .sum()
}

fn control_duplex(entry: &str, strands: [Vec<V3>; 2]) -> Duplex {
    let mut nucleotides = Vec::with_capacity(strands[0].len() + strands[1].len());
    for (strand_index, strand) in strands.into_iter().enumerate() {
        for (residue_id, coordinate) in strand.into_iter().enumerate() {
            nucleotides.push(Nucleotide {
                chain_id: if strand_index == 0 { "C0" } else { "C1" }.into(),
                strand_index,
                residue_id: residue_id as i64 + 1,
                insertion_code: None,
                component_id: "DNA".into(),
                coordinate,
                b_factor: None,
            });
        }
    }
    Duplex {
        entry_id: format!("{entry}_control"),
        chain_ids: ["C0".into(), "C1".into()],
        nucleotides,
    }
}

fn unwrap(values: &[f64]) -> Vec<f64> {
    let mut out = values.to_vec();
    for index in 1..out.len() {
        while out[index] - out[index - 1] > std::f64::consts::PI {
            out[index] -= 2.0 * std::f64::consts::PI;
        }
        while out[index] - out[index - 1] < -std::f64::consts::PI {
            out[index] += 2.0 * std::f64::consts::PI;
        }
    }
    out
}

fn median(values: &[f64]) -> Option<f64> {
    if values.is_empty() || values.iter().any(|value| !value.is_finite()) {
        return None;
    }
    let mut sorted = values.to_vec();
    sorted.sort_by(f64::total_cmp);
    Some(sorted[sorted.len() / 2])
}

fn mirror(points: &[V3]) -> Vec<V3> {
    points
        .iter()
        .map(|point| [-point[0], point[1], point[2]])
        .collect()
}

fn polyline_length(points: &[V3]) -> f64 {
    points
        .windows(2)
        .map(|pair| norm(sub(pair[1], pair[0])))
        .sum()
}

fn axis_angle(a: V3, b: V3) -> Result<f64, String> {
    let a = normalize(a).ok_or("non-normalizable coarse axis")?;
    let b = normalize(b).ok_or("non-normalizable fine axis")?;
    Ok(dot(a, b).abs().clamp(-1.0, 1.0).acos().to_degrees())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn control_axis_sign_follows_residue_progression() {
        let points = [[2.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]];
        let axis = oriented_axis(&points).unwrap();
        let progression = sub(points[2], points[0]);
        assert!(dot(axis, progression) > 0.0);
    }

    #[test]
    fn local_phase_slope_reverses_under_coordinate_mirror() {
        let first: Vec<V3> = (0..48)
            .map(|index| {
                let phase = index as f64 * 2.0 * std::f64::consts::PI / 10.5;
                [phase.cos(), phase.sin(), index as f64 * 3.4]
            })
            .collect();
        let second: Vec<V3> = first
            .iter()
            .map(|point| [-point[0], -point[1], point[2]])
            .collect();
        let mirrored_first: Vec<V3> = first
            .iter()
            .map(|point| [-point[0], point[1], point[2]])
            .collect();
        let mirrored_second: Vec<V3> = second
            .iter()
            .map(|point| [-point[0], point[1], point[2]])
            .collect();
        let right = local_phase_slope(&first, &second).unwrap();
        let left = local_phase_slope(&mirrored_first, &mirrored_second).unwrap();
        assert!(right.abs() > 0.01);
        assert!((right + left).abs() < 1e-10, "right={right} left={left}");
    }
}
