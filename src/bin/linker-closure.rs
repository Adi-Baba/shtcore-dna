//! Closure audit for a linker-containing nucleosome (7XX6, 169-mer DNA).
//!
//! This is deliberately separate from the frozen ten-core panel: linker DNA
//! supplies deposited entry/exit context, so its endpoint behaviour can be
//! studied without changing the panel estimand or any production default.

use shtdna::geom::axis::pca_axis;
use shtdna::geom::vec3::{V3, add, dot, mean, norm, scale, sub};
use shtdna::io::{Duplex, read_structure};
use shtdna::sht::bootstrap::{BootstrapSettings, mean_ci};
use shtdna::sht::frame::transverse_frame;
use shtdna::sht::geometry::signed_axis_pitch;
use shtdna::sht::helical::{HelicalSettings, analyze_helical};
use shtdna::sht::tube::RasterSettings;
use shtdna::sht::twist::unwrap;
use shtdna::sht::writhe::{
    WritheSettings, closed_edge_vector_writhe, differential_writhe, edge_vector_writhe,
    planar_axis_closed_edge_vector_writhe, tangent_closed_edge_vector_writhe,
};
use std::fs;
use std::path::Path;

fn main() {
    if let Err(error) = run() {
        eprintln!("error: {error}");
        std::process::exit(2);
    }
}

fn run() -> Result<(), String> {
    let path = "../PDB/dataset/hard_dataset/structures/7XX6.cif";
    let contents = fs::read_to_string(path).map_err(|error| format!("{path}: {error}"))?;
    let duplex = read_structure(&contents, path, Some(["I".into(), "S".into()]))?;
    let strands = strands(&duplex);
    let n = strands[0].len().min(strands[1].len());
    if n < 8 {
        return Err("7XX6 needs at least eight matched DNA residues".into());
    }
    let first = strands[0][..n].to_vec();
    let second_source = strands[1][..n].to_vec();
    let partner = align_partner(&first, &second_source);
    let control_pair = straight_control(&first, &partner)?;
    let control = &control_pair[0];
    let wrapped_centerline = midpoint(&first, &partner);
    let control_centerline = midpoint(control, &control_pair[1]);
    let writhe = differential_writhe(&first, control, WritheSettings::default())?;
    let centerline_open =
        edge_vector_writhe(&wrapped_centerline)? - edge_vector_writhe(&control_centerline)?;
    let centerline_pitch = signed_axis_pitch(&wrapped_centerline)?;
    let strand_extension = 2.0 * polyline_length(&first);
    let centerline_extension = 2.0 * polyline_length(&wrapped_centerline);
    let strand_tangent_1x = tangent_delta(control, &first, strand_extension * 0.5)?;
    let strand_tangent_2x = tangent_delta(control, &first, strand_extension)?;
    let strand_tangent_4x = tangent_delta(control, &first, strand_extension * 2.0)?;
    let centerline_tangent_1x = tangent_delta(
        &control_centerline,
        &wrapped_centerline,
        centerline_extension * 0.5,
    )?;
    let centerline_tangent_2x = tangent_delta(
        &control_centerline,
        &wrapped_centerline,
        centerline_extension,
    )?;
    let centerline_tangent_4x = tangent_delta(
        &control_centerline,
        &wrapped_centerline,
        centerline_extension * 2.0,
    )?;
    let closed_delta = closed_edge_vector_writhe(&first)? - closed_edge_vector_writhe(control)?;
    let closure_axis = oriented_axis(&wrapped_centerline)?;
    let entry_radial = sub(first[0], wrapped_centerline[0]);
    let core_chord = norm(sub(*first.last().unwrap(), first[0]));
    let aligned_separation = pair_distance(&first, &partner) / n as f64;
    let planar_source_strand =
        planar_delta(&first, control, closure_axis, entry_radial, 350.0, 500.0)?;
    let planar_source_centerline = planar_delta(
        &wrapped_centerline,
        &control_centerline,
        closure_axis,
        entry_radial,
        350.0,
        500.0,
    )?;
    let planar_relative_strand = planar_delta(
        &first,
        control,
        closure_axis,
        entry_radial,
        3.0 * core_chord,
        5.0 * aligned_separation,
    )?;
    let planar_relative_centerline = planar_delta(
        &wrapped_centerline,
        &control_centerline,
        closure_axis,
        entry_radial,
        3.0 * core_chord,
        5.0 * aligned_separation,
    )?;
    // 7XX6 is a 169-mer with the expected 11-bp terminal tails around a
    // 147-bp core.  Use the deposited tail lengths as a scale diagnostic for
    // the core-only curve; this is still not a closed-topology convention.
    let tail = 11usize;
    let core_end = n - tail;
    let core_first = first[tail..core_end].to_vec();
    let core_partner = partner[tail..core_end].to_vec();
    let core_control_pair = straight_control(&core_first, &core_partner)?;
    let core_observed_control_pair = straight_control_observed_phase(&core_first, &core_partner)?;
    let core_control = &core_control_pair[0];
    let left_tail_length = polyline_length(&first[..=tail]);
    let right_tail_length = polyline_length(&first[core_end - 1..]);
    let tail_handle = 0.5 * (left_tail_length + right_tail_length);
    let core_open = differential_writhe(&core_first, core_control, WritheSettings::default())?;
    let core_observed_open = differential_writhe(
        &core_first,
        &core_observed_control_pair[0],
        WritheSettings::default(),
    )?;
    let core_tangent_delta = tangent_delta(core_control, &core_first, tail_handle)?;
    let mut core_window_rows = Vec::new();
    let mut control_sensitivity_rows = Vec::new();
    let mut phase_sweep_rows = Vec::new();
    let mut phase_crossings = Vec::new();
    for trim in 8..=14 {
        let end = n - trim;
        let window_first = first[trim..end].to_vec();
        let window_partner = partner[trim..end].to_vec();
        let window_control_pair = straight_control(&window_first, &window_partner)?;
        let window_observed_control_pair =
            straight_control_observed_phase(&window_first, &window_partner)?;
        let window_control = &window_control_pair[0];
        let window_partner_control = &window_control_pair[1];
        let window_centerline = midpoint(&window_first, &window_partner);
        let window_control_centerline = midpoint(window_control, &window_control_pair[1]);
        let left_length = polyline_length(&first[..=trim]);
        let right_length = polyline_length(&first[end - 1..]);
        let handle = 0.5 * (left_length + right_length);
        let window_writhe =
            differential_writhe(&window_first, window_control, WritheSettings::default())?;
        let window_observed_writhe = differential_writhe(
            &window_first,
            &window_observed_control_pair[0],
            WritheSettings::default(),
        )?;
        let partner_writhe = differential_writhe(
            &window_partner,
            window_partner_control,
            WritheSettings::default(),
        )?;
        let mirrored_first = mirror_points(&window_first);
        let mirrored_control = mirror_points(window_control);
        let mirror_writhe = differential_writhe(
            &mirrored_first,
            &mirrored_control,
            WritheSettings::default(),
        )?;
        let reversed_first: Vec<V3> = window_first.iter().copied().rev().collect();
        let reversed_control: Vec<V3> = window_control.iter().copied().rev().collect();
        let reversed_writhe = differential_writhe(
            &reversed_first,
            &reversed_control,
            WritheSettings::default(),
        )?;
        core_window_rows.push(format!(
            "7XX6,{trim},{},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6}",
            window_first.len(),
            window_writhe.simpson_delta_turns,
            edge_vector_writhe(&window_centerline)?
                - edge_vector_writhe(&window_control_centerline)?,
            handle,
            tangent_delta(window_control, &window_first, handle)?,
            partner_writhe.simpson_delta_turns,
            mirror_writhe.simpson_delta_turns,
            reversed_writhe.simpson_delta_turns,
        ));
        control_sensitivity_rows.push(format!(
            "7XX6,{trim},{},{:.6},{:.6},{:.6},{:.6}",
            window_first.len(),
            window_writhe.control.simpson_turns,
            window_observed_writhe.control.simpson_turns,
            window_writhe.simpson_delta_turns,
            window_observed_writhe.simpson_delta_turns,
        ));
        let (nominal_slope, observed_slope) = control_phase_slopes(&window_first, &window_partner)?;
        let mut sweep_values = Vec::new();
        for fraction in [0.0, 0.25, 0.5, 0.75, 1.0] {
            let slope = nominal_slope + fraction * (observed_slope - nominal_slope);
            let phase_control = straight_control_at_slope(&window_first, &window_partner, slope)?;
            let phase_writhe =
                differential_writhe(&window_first, &phase_control[0], WritheSettings::default())?;
            phase_sweep_rows.push(format!(
                "7XX6,{trim},{fraction:.2},{slope:.8},{:.6},{:.6}",
                phase_writhe.control.simpson_turns, phase_writhe.simpson_delta_turns,
            ));
            sweep_values.push((fraction, phase_writhe.simpson_delta_turns));
        }
        if let Some(crossing) = zero_crossing(&sweep_values) {
            phase_crossings.push(crossing);
        }
    }
    let profile = analyze_helical(
        &duplex,
        &HelicalSettings {
            requested_slices: 120,
            raster: RasterSettings {
                cell_size: 0.125,
                ..Default::default()
            },
            ..Default::default()
        },
    )?;
    let interior = &profile.slices[profile.slices.len() / 4..profile.slices.len() * 3 / 4];
    let mean_k = interior
        .iter()
        .map(|slice| slice.components.len() as f64)
        .sum::<f64>()
        / interior.len() as f64;
    let multipass = interior
        .iter()
        .filter(|slice| slice.components.len() >= 3)
        .count() as f64
        / interior.len() as f64;
    let header = "entry,chain_a,chain_b,matched_residues,partner_reversed,open_strand_delta,open_centerline_delta,centerline_pitch_turns_per_angstrom,strand_tangent_delta_1x,strand_tangent_delta_2x,strand_tangent_delta_4x,centerline_tangent_delta_1x,centerline_tangent_delta_2x,centerline_tangent_delta_4x,closed_strand_delta,planar_source_strand_delta,planar_source_centerline_delta,planar_relative_strand_delta,planar_relative_centerline_delta,core_start_tail_bp,core_length_bp,core_open_delta,core_observed_phase_delta,core_tail_handle_angstrom,core_tail_tangent_delta,fine_mean_k,fine_multipass_fraction\n";
    let row = [
        "7XX6".to_owned(),
        duplex.chain_ids[0].clone(),
        duplex.chain_ids[1].clone(),
        n.to_string(),
        (pair_distance(&first, &partner) < pair_distance(&first, &second_source)).to_string(),
        format!("{:.6}", writhe.simpson_delta_turns),
        format!("{:.6}", centerline_open),
        format!("{:.8}", centerline_pitch),
        format!("{:.6}", strand_tangent_1x),
        format!("{:.6}", strand_tangent_2x),
        format!("{:.6}", strand_tangent_4x),
        format!("{:.6}", centerline_tangent_1x),
        format!("{:.6}", centerline_tangent_2x),
        format!("{:.6}", centerline_tangent_4x),
        format!("{:.6}", closed_delta),
        format!("{:.6}", planar_source_strand),
        format!("{:.6}", planar_source_centerline),
        format!("{:.6}", planar_relative_strand),
        format!("{:.6}", planar_relative_centerline),
        tail.to_string(),
        core_first.len().to_string(),
        format!("{:.6}", core_open.simpson_delta_turns),
        format!("{:.6}", core_observed_open.simpson_delta_turns),
        format!("{:.6}", tail_handle),
        format!("{:.6}", core_tangent_delta),
        format!("{:.6}", mean_k),
        format!("{:.6}", multipass),
    ]
    .join(",")
        + "\n";
    let output_path = Path::new("results/linker-closure-audit.csv");
    fs::write(output_path, format!("{header}{row}")).map_err(|error| error.to_string())?;
    println!("wrote {}", output_path.display());
    let window_header = "entry,trim_each_end_bp,core_length_bp,open_strand_delta,open_centerline_delta,tail_handle_angstrom,tail_tangent_delta,partner_strand_delta,mirrored_delta,reversed_delta\n";
    let window_path = Path::new("results/linker-core-window-audit.csv");
    fs::write(
        window_path,
        format!("{window_header}{}\n", core_window_rows.join("\n")),
    )
    .map_err(|error| error.to_string())?;
    println!("wrote {}", window_path.display());
    let control_header = "entry,trim_each_end_bp,core_length_bp,nominal_control_turns,observed_phase_control_turns,nominal_delta_turns,observed_phase_delta_turns\n";
    let control_path = Path::new("results/linker-core-control-sensitivity.csv");
    fs::write(
        control_path,
        format!("{control_header}{}\n", control_sensitivity_rows.join("\n")),
    )
    .map_err(|error| error.to_string())?;
    println!("wrote {}", control_path.display());
    let phase_header = "entry,trim_each_end_bp,phase_fraction_nominal_to_observed,slope_turns_per_residue,control_turns,delta_turns\n";
    let phase_path = Path::new("results/linker-core-phase-sweep.csv");
    fs::write(
        phase_path,
        format!("{phase_header}{}\n", phase_sweep_rows.join("\n")),
    )
    .map_err(|error| error.to_string())?;
    println!("wrote {}", phase_path.display());
    let phase_interval = mean_ci(&phase_crossings, BootstrapSettings::default())?;
    let phase_summary = format!(
        "estimand,n,mean_fraction,ci_low,ci_high,min_fraction,max_fraction\ncontrol_zero_crossing,{},{:.6},{:.6},{:.6},{:.6},{:.6}\n",
        phase_crossings.len(),
        phase_interval.estimate,
        phase_interval.lower,
        phase_interval.upper,
        phase_crossings
            .iter()
            .copied()
            .fold(f64::INFINITY, f64::min),
        phase_crossings
            .iter()
            .copied()
            .fold(f64::NEG_INFINITY, f64::max),
    );
    let phase_summary_path = Path::new("results/linker-core-phase-uncertainty.csv");
    fs::write(phase_summary_path, phase_summary).map_err(|error| error.to_string())?;
    println!("wrote {}", phase_summary_path.display());
    Ok(())
}

fn planar_delta(
    wrapped: &[V3],
    control: &[V3],
    axis: V3,
    entry_radial: V3,
    axial_margin: f64,
    lateral_offset: f64,
) -> Result<f64, String> {
    Ok(planar_axis_closed_edge_vector_writhe(
        wrapped,
        axis,
        entry_radial,
        axial_margin,
        lateral_offset,
    )? - planar_axis_closed_edge_vector_writhe(
        control,
        axis,
        entry_radial,
        axial_margin,
        lateral_offset,
    )?)
}

fn mirror_points(points: &[V3]) -> Vec<V3> {
    points
        .iter()
        .map(|point| [-point[0], point[1], point[2]])
        .collect()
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

fn midpoint(first: &[V3], second: &[V3]) -> Vec<V3> {
    first
        .iter()
        .zip(second)
        .map(|(a, b)| scale(add(*a, *b), 0.5))
        .collect()
}

fn pair_distance(first: &[V3], second: &[V3]) -> f64 {
    first
        .iter()
        .zip(second)
        .map(|(a, b)| norm(sub(*a, *b)))
        .sum()
}

fn align_partner(first: &[V3], second: &[V3]) -> Vec<V3> {
    let reversed: Vec<V3> = second.iter().copied().rev().collect();
    if pair_distance(first, &reversed) < pair_distance(first, second) {
        reversed
    } else {
        second.to_vec()
    }
}

fn oriented_axis(points: &[V3]) -> Result<V3, String> {
    let mut axis = pca_axis(points)?;
    if dot(axis, sub(*points.last().unwrap(), points[0])) < 0.0 {
        axis = scale(axis, -1.0);
    }
    Ok(axis)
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
    let (nominal_slope, observed_slope) = control_phase_slopes(first, second)?;
    straight_control_at_slope(
        first,
        second,
        if observed_phase {
            observed_slope
        } else {
            nominal_slope
        },
    )
}

fn control_phase_slopes(first: &[V3], second: &[V3]) -> Result<(f64, f64), String> {
    let midpoints = midpoint(first, second);
    let axis = oriented_axis(&midpoints)?;
    let frame = transverse_frame(axis)?;
    let phases: Vec<f64> = first
        .iter()
        .zip(second)
        .map(|(a, b)| {
            let radial = scale(sub(*a, *b), 0.5);
            dot(radial, frame.1).atan2(dot(radial, frame.0))
        })
        .collect();
    let unwrapped = unwrap(&phases);
    let observed_slope = median(
        &unwrapped
            .windows(2)
            .map(|pair| pair[1] - pair[0])
            .collect::<Vec<_>>(),
    )
    .ok_or("no phase increments")?;
    Ok((
        observed_slope.signum() * 2.0 * std::f64::consts::PI / 10.5,
        observed_slope,
    ))
}

fn straight_control_at_slope(
    first: &[V3],
    second: &[V3],
    slope: f64,
) -> Result<[Vec<V3>; 2], String> {
    let midpoints = midpoint(first, second);
    let axis = oriented_axis(&midpoints)?;
    let origin = mean(&midpoints).ok_or("empty midpoint list")?;
    let frame = transverse_frame(axis)?;
    let radii: Vec<f64> = first
        .iter()
        .zip(second)
        .map(|(a, b)| norm(scale(sub(*a, *b), 0.5)))
        .collect();
    let radius = median(&radii).ok_or("no radius estimate")?;
    let phases: Vec<f64> = first
        .iter()
        .zip(second)
        .map(|(a, b)| {
            let radial = scale(sub(*a, *b), 0.5);
            dot(radial, frame.1).atan2(dot(radial, frame.0))
        })
        .collect();
    let unwrapped = unwrap(&phases);
    let first_phase = unwrapped[0];
    let mut heights = vec![0.0; first.len()];
    for index in 1..first.len() {
        heights[index] = heights[index - 1] + norm(sub(midpoints[index], midpoints[index - 1]));
    }
    let mut out = [
        Vec::with_capacity(first.len()),
        Vec::with_capacity(first.len()),
    ];
    for index in 0..first.len() {
        let center = add(
            origin,
            scale(axis, heights[index] - heights[heights.len() / 2]),
        );
        let phase = first_phase + slope * index as f64;
        let radial = add(
            scale(frame.0, radius * phase.cos()),
            scale(frame.1, radius * phase.sin()),
        );
        out[0].push(add(center, radial));
        out[1].push(sub(center, radial));
    }
    Ok(out)
}

fn median(values: &[f64]) -> Option<f64> {
    if values.is_empty() {
        return None;
    }
    let mut sorted = values.to_vec();
    sorted.sort_by(f64::total_cmp);
    Some(sorted[sorted.len() / 2])
}

fn polyline_length(points: &[V3]) -> f64 {
    points
        .windows(2)
        .map(|pair| norm(sub(pair[1], pair[0])))
        .sum()
}

fn tangent_delta(control: &[V3], wrapped: &[V3], extension: f64) -> Result<f64, String> {
    Ok(tangent_closed_edge_vector_writhe(wrapped, extension)?
        - tangent_closed_edge_vector_writhe(control, extension)?)
}
