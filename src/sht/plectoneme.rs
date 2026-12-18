//! Sequence-only intrinsic-curvature baseline for the published plectoneme
//! localization model.
//!
//! The parameter table is the public `DinucleotideParameters.csv` shipped by
//! the Kim/Ganji et al. model code (Balasubramanian et al. parameterization).
//! This module is deliberately separate from SHT geometry: no C4' coordinate
//! is used and no sequence identity is inferred from a structure.  It returns
//! a curvature propensity and a declared parameter-sensitivity envelope, not a
//! calibrated experimental density or a biological function prediction.

use crate::geom::vec3::{V3, cross, dot, normalize};

/// Public dinucleotide table order: AA, AC, ..., TT (A/C/G/T radix order).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DinucleotideParameter {
    pub dinucleotide: &'static str,
    /// Direction of the intrinsic bend in radians.
    pub direction_rad: f64,
    /// Step twist in radians.
    pub twist_rad: f64,
    /// Wedge/bend magnitude in radians.
    pub wedge_rad: f64,
    /// Lankas tilt and roll compliance values (dimensionless source units).
    pub tilt_compliance: f64,
    pub roll_compliance: f64,
}

/// The parameter source used by the paper model and its public code release.
pub const PARAMETER_SOURCE: &str = "eLife 7:e36557 Supplementary file 1; Balasubramanian et al. (2009) direction/wedge/twist; Lankas et al. (2003) covariance";

/// Exact rounded table values from supplementary file 1. Direction, twist,
/// and wedge are stored as radians; compliance columns retain source units.
pub static PUBLISHED_PARAMETERS: [DinucleotideParameter; 16] = [
    p(
        "AA",
        deg(-153.938),
        deg(35.606),
        deg(7.197),
        0.685838481,
        1.135281571,
    ),
    p(
        "AC",
        deg(142.942),
        deg(34.386),
        deg(1.100),
        0.649126932,
        0.999217862,
    ),
    p(
        "AG",
        deg(1.999),
        deg(27.689),
        deg(8.397),
        0.719113664,
        1.175291494,
    ),
    p(
        "AT",
        deg(0.0),
        deg(31.487),
        deg(2.599),
        0.660374181,
        0.980849887,
    ),
    p(
        "CA",
        deg(-63.974),
        deg(34.486),
        deg(3.499),
        0.970149706,
        1.449952007,
    ),
    p(
        "CC",
        deg(-56.977),
        deg(33.656),
        deg(2.099),
        0.644423114,
        1.107017300,
    ),
    p(
        "CG",
        deg(0.0),
        deg(29.788),
        deg(6.697),
        0.959680465,
        1.743733132,
    ),
    p(
        "CT",
        deg(-1.999),
        deg(27.689),
        deg(8.397),
        0.719113664,
        1.175291494,
    ),
    p(
        "GA",
        deg(119.952),
        deg(36.885),
        deg(5.298),
        0.680589717,
        1.264413124,
    ),
    p(
        "GC",
        deg(179.927),
        deg(39.984),
        deg(4.998),
        0.673715074,
        0.970149706,
    ),
    p(
        "GG",
        deg(56.977),
        deg(33.656),
        deg(2.099),
        0.644423114,
        1.107017300,
    ),
    p(
        "GT",
        deg(-142.942),
        deg(34.386),
        deg(1.100),
        0.649126932,
        0.999217862,
    ),
    p(
        "TA",
        deg(0.0),
        deg(35.986),
        deg(0.900),
        1.088943548,
        1.961699774,
    ),
    p(
        "TC",
        deg(-119.952),
        deg(36.885),
        deg(5.298),
        0.680589717,
        1.264413124,
    ),
    p(
        "TG",
        deg(63.974),
        deg(34.486),
        deg(3.499),
        0.970149706,
        1.449952007,
    ),
    p(
        "TT",
        deg(153.938),
        deg(35.606),
        deg(7.197),
        0.685838481,
        1.135281571,
    ),
];

pub fn published_parameters() -> &'static [DinucleotideParameter; 16] {
    &PUBLISHED_PARAMETERS
}

const fn p(
    dinucleotide: &'static str,
    direction_rad: f64,
    twist_rad: f64,
    wedge_rad: f64,
    tilt_compliance: f64,
    roll_compliance: f64,
) -> DinucleotideParameter {
    DinucleotideParameter {
        dinucleotide,
        direction_rad,
        twist_rad,
        wedge_rad,
        tilt_compliance,
        roll_compliance,
    }
}

const fn deg(value: f64) -> f64 {
    value * std::f64::consts::PI / 180.0
}

/// Numerical controls. `parameter_sd_fraction` is an explicit sensitivity
/// envelope, not a fitted standard error: the public parameter file supplies
/// no covariance. Keep it zero to report deterministic published parameters.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CurvatureSettings {
    pub rise_angstrom: f64,
    pub tangent_span_bp: usize,
    pub window_min_bp: usize,
    pub window_max_bp: usize,
    pub window_step_bp: usize,
    pub parameter_sd_fraction: f64,
    /// Apply the paper's finite-handle correction. Keep this false for
    /// isolated insert sequences; set it true only when `sequence` is the
    /// complete assay construct and the handle lengths are meaningful.
    pub apply_end_effects: bool,
    pub binding_handle_bp: usize,
    pub average_plectoneme_length_bp: usize,
}

impl Default for CurvatureSettings {
    fn default() -> Self {
        Self {
            rise_angstrom: 3.39,
            tangent_span_bp: 10,
            window_min_bp: 40,
            window_max_bp: 120,
            window_step_bp: 8,
            parameter_sd_fraction: 0.0,
            apply_end_effects: false,
            binding_handle_bp: 450,
            average_plectoneme_length_bp: 1000,
        }
    }
}

/// One position/window contribution. `curvature_angle_rad` is the endpoint
/// tangent angle used by the paper model; `propensity` is the mean log of the
/// eight-direction Boltzmann weight over the declared window family. It is a
/// relative score, not an experimentally calibrated density.
#[derive(Clone, Debug, PartialEq)]
pub struct CurvaturePoint {
    pub position_bp: usize,
    pub window_min_bp: usize,
    pub window_max_bp: usize,
    pub curvature_angle_rad: f64,
    pub curvature_sd_rad: f64,
    pub propensity: f64,
    pub propensity_sd: f64,
    pub phase_rad: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct CurvatureProfile {
    pub sequence: String,
    pub parameter_source: &'static str,
    pub points: Vec<CurvaturePoint>,
    /// `deterministic_published_parameters` or
    /// `relative_sensitivity_envelope`, never a statistical CI.
    pub uncertainty_status: &'static str,
}

type WindowSample = (usize, f64, f64, f64, f64);
type Covariance = [[f64; 2]; 2];
type RelaxedPath = (Vec<V3>, Vec<V3>, Vec<Covariance>, Vec<f64>);

/// Compute the relaxed sequence path and the paper-style tangent-angle
/// curvature profile. This is a sequence baseline only; it must not be used
/// as a substitute for a C4' trajectory.
pub fn intrinsic_curvature(
    sequence: &str,
    settings: CurvatureSettings,
) -> Result<CurvatureProfile, String> {
    validate_settings(settings)?;
    let sequence = normalize_sequence(sequence)?;
    if sequence.len() < settings.window_max_bp + settings.tangent_span_bp {
        return Err(format!(
            "sequence length {} is shorter than required {} bp",
            sequence.len(),
            settings.window_max_bp + settings.tangent_span_bp
        ));
    }
    let (path, normals, base_covariance, sequence_phase) =
        relaxed_path(&sequence, settings.rise_angstrom)?;
    let mut all: Vec<Vec<WindowSample>> = vec![Vec::new(); sequence.len()];
    let mut log_propensity = vec![f64::NEG_INFINITY; sequence.len()];
    let half_tangent = settings.tangent_span_bp / 2;
    for window in (settings.window_min_bp..=settings.window_max_bp).step_by(settings.window_step_bp)
    {
        let half = window / 2;
        let start = half + half_tangent;
        let end = sequence.len() - half - half_tangent;
        for (center, slot) in all.iter_mut().enumerate().take(end).skip(start) {
            let left = center - half;
            let right = center + half;
            let t_left = tangent_at(&path, left, half_tangent)?;
            let t_right = tangent_at(&path, right, half_tangent)?;
            let cross_tangent = cross(t_left, t_right);
            let curve_norm = dot(cross_tangent, cross_tangent).sqrt().clamp(0.0, 1.0);
            // This is the published code's asin(|t+ × t−|), rather than an
            // unrestricted acos. It keeps the bend observable on the
            // plectoneme-tip branch used by the eight-direction model.
            let curve_mag = curve_norm.asin();
            let bend = normalize(cross_tangent).unwrap_or([0.0, 0.0, 0.0]);
            let phase = dot(
                cross(normals[center], bend),
                tangent_at(&path, center, half_tangent)?,
            )
            .atan2(dot(bend, normals[center]))
                + sequence_phase[center];

            let local_covariance = smooth_covariance(&base_covariance, center, half);
            // The public Igor code rotates the local covariance once by the
            // curvature phase and evaluates the diagonal 45-degree pair from
            // the unrotated covariance. Preserve that convention explicitly.
            let cov_rot = rotate_covariance(local_covariance, phase);
            let cov_rot45 = rotate_covariance(local_covariance, std::f64::consts::FRAC_PI_4);
            let circ_frac = 2.0 / 3.0;
            let c_norm = curve_mag / (2.0 * std::f64::consts::PI * circ_frac);
            let energy_offset = 25.0 - window as f64 * 0.334 * 3.0 / 4.06;
            let e_base = circ_frac.powi(2) * 3000.0 / window as f64;
            let log_weight = paper_log_weight(e_base, c_norm, energy_offset, cov_rot, cov_rot45);
            log_propensity[center] = log_add_exp(log_propensity[center], log_weight);
            let angle_sd = curve_mag.abs() * settings.parameter_sd_fraction;
            slot.push((window, curve_mag, angle_sd, log_weight, phase));
            // Phase is measured against the local major-groove frame of the
            // relaxed sequence path, not against an SHT axis.
        }
    }
    let mut points = Vec::new();
    for (position, samples) in all.into_iter().enumerate() {
        if samples.is_empty() {
            continue;
        }
        let mean = |index: usize| {
            samples
                .iter()
                .map(|x| match index {
                    0 => x.0 as f64,
                    1 => x.1,
                    2 => x.2,
                    3 => x.3,
                    4 => x.4,
                    _ => unreachable!(),
                })
                .sum::<f64>()
                / samples.len() as f64
        };
        let phase_rad = samples.iter().map(|sample| sample.4.sin()).sum::<f64>();
        let phase_cos = samples.iter().map(|sample| sample.4.cos()).sum::<f64>();
        let end_effect = if settings.apply_end_effects {
            paper_end_effect(
                position,
                sequence.len(),
                settings.binding_handle_bp,
                settings.average_plectoneme_length_bp,
            )
        } else {
            1.0
        };
        if end_effect <= 0.0 || !log_propensity[position].is_finite() {
            continue;
        }
        let propensity = log_propensity[position] + end_effect.ln();
        points.push(CurvaturePoint {
            position_bp: position,
            window_min_bp: settings.window_min_bp,
            window_max_bp: settings.window_max_bp,
            curvature_angle_rad: mean(1),
            curvature_sd_rad: mean(2),
            propensity,
            propensity_sd: propensity.abs() * settings.parameter_sd_fraction,
            phase_rad: phase_rad.atan2(phase_cos),
        });
    }
    Ok(CurvatureProfile {
        sequence,
        parameter_source: PARAMETER_SOURCE,
        points,
        uncertainty_status: if settings.parameter_sd_fraction > 0.0 {
            "relative_sensitivity_envelope"
        } else {
            "deterministic_published_parameters"
        },
    })
}

fn validate_settings(settings: CurvatureSettings) -> Result<(), String> {
    if !settings.rise_angstrom.is_finite() || settings.rise_angstrom <= 0.0 {
        return Err("rise_angstrom must be finite and positive".into());
    }
    if settings.tangent_span_bp < 2 || !settings.tangent_span_bp.is_multiple_of(2) {
        return Err("tangent_span_bp must be an even value >= 2".into());
    }
    if settings.window_min_bp < settings.tangent_span_bp
        || !settings.window_min_bp.is_multiple_of(2)
        || !settings.window_max_bp.is_multiple_of(2)
        || settings.window_min_bp > settings.window_max_bp
        || settings.window_step_bp == 0
    {
        return Err("curvature windows must be ordered, even, and have nonzero step".into());
    }
    if !settings.parameter_sd_fraction.is_finite() || settings.parameter_sd_fraction < 0.0 {
        return Err("parameter_sd_fraction must be finite and non-negative".into());
    }
    if settings.apply_end_effects
        && (settings.binding_handle_bp == 0 || settings.average_plectoneme_length_bp == 0)
    {
        return Err(
            "end-effects mode requires positive binding_handle_bp and average_plectoneme_length_bp"
                .into(),
        );
    }
    Ok(())
}

fn normalize_sequence(sequence: &str) -> Result<String, String> {
    let normalized = sequence
        .chars()
        .filter(|c| !c.is_whitespace())
        .map(|c| c.to_ascii_uppercase())
        .collect::<String>();
    if normalized.is_empty() {
        return Err("sequence is empty".into());
    }
    if let Some((position, base)) = normalized
        .chars()
        .enumerate()
        .find(|(_, c)| !matches!(c, 'A' | 'C' | 'G' | 'T'))
    {
        return Err(format!("invalid DNA base {base:?} at position {position}"));
    }
    Ok(normalized)
}

fn parameter_for(a: u8, b: u8) -> &'static DinucleotideParameter {
    let index = |base| match base {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => unreachable!(),
    };
    &published_parameters()[index(a) * 4 + index(b)]
}

fn tangent_at(path: &[V3], center: usize, half_span: usize) -> Result<V3, String> {
    if center < half_span || center + half_span >= path.len() {
        return Err("tangent window exceeds relaxed path".into());
    }
    normalize([
        path[center + half_span][0] - path[center - half_span][0],
        path[center + half_span][1] - path[center - half_span][1],
        path[center + half_span][2] - path[center - half_span][2],
    ])
    .ok_or_else(|| "degenerate tangent in curvature profile".into())
}

fn smooth_covariance(covariances: &[Covariance], center: usize, half_window: usize) -> Covariance {
    let start = center.saturating_sub(half_window);
    let end = (center + half_window).min(covariances.len().saturating_sub(1));
    let mut sum = [[0.0; 2]; 2];
    let mut count = 0.0;
    for covariance in &covariances[start..=end] {
        for row in 0..2 {
            for column in 0..2 {
                sum[row][column] += covariance[row][column];
            }
        }
        count += 1.0;
    }
    if count == 0.0 {
        return [[1.0, 0.0], [0.0, 1.0]];
    }
    for row in &mut sum {
        for value in row {
            *value /= count;
        }
    }
    sum
}

fn rotate_covariance(covariance: Covariance, angle: f64) -> Covariance {
    let c = angle.cos();
    let s = angle.sin();
    let rotation = [[c, s], [-s, c]];
    let mut result = [[0.0; 2]; 2];
    for row in 0..2 {
        for column in 0..2 {
            for k in 0..2 {
                for l in 0..2 {
                    result[row][column] +=
                        rotation[row][k] * covariance[k][l] * rotation[column][l];
                }
            }
        }
    }
    result
}

fn paper_log_weight(
    e_base: f64,
    c_norm: f64,
    energy_offset: f64,
    cov_rot: Covariance,
    cov_rot45: Covariance,
) -> f64 {
    let log_z = |variance: f64, shape: f64| {
        if variance.is_finite() && variance > 0.0 {
            -e_base / variance * shape + energy_offset
        } else {
            f64::NEG_INFINITY
        }
    };
    let diagonal45 = [
        (c_norm * c_norm / 2.0 + 1.0).sqrt() - c_norm / 2.0_f64.sqrt(),
        (c_norm * c_norm / 2.0 + 1.0).sqrt() + c_norm / 2.0_f64.sqrt(),
    ];
    log_sum_exp(&[
        log_z(cov_rot[0][0], (1.0 - c_norm).powi(2)),
        log_z(cov_rot[0][0], (1.0 + c_norm).powi(2)),
        log_z(cov_rot[1][1], 1.0 - c_norm.powi(2)) + 2.0_f64.ln(),
        log_z(cov_rot45[0][0], diagonal45[0].powi(2)),
        log_z(cov_rot45[0][0], diagonal45[1].powi(2)),
        log_z(cov_rot45[1][1], diagonal45[0].powi(2)),
        log_z(cov_rot45[1][1], diagonal45[1].powi(2)),
    ])
}

fn log_sum_exp(values: &[f64]) -> f64 {
    let maximum = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if !maximum.is_finite() {
        return maximum;
    }
    maximum
        + values
            .iter()
            .map(|value| (value - maximum).exp())
            .sum::<f64>()
            .ln()
}

fn log_add_exp(left: f64, right: f64) -> f64 {
    if !left.is_finite() {
        return right;
    }
    if !right.is_finite() {
        return left;
    }
    let maximum = left.max(right);
    maximum + ((left - maximum).exp() + (right - maximum).exp()).ln()
}

fn paper_end_effect(
    position: usize,
    sequence_length: usize,
    binding_handle_bp: usize,
    average_plectoneme_length_bp: usize,
) -> f64 {
    let p = position as f64;
    let bind = binding_handle_bp as f64;
    let average = average_plectoneme_length_bp as f64;
    let left = ((p - bind) / average).clamp(0.0, 1.0);
    // Igor indexes p from zero but uses SeqLength-p in the published
    // expression; preserve that endpoint convention exactly.
    let right = ((sequence_length as f64 - p - bind) / average).clamp(0.0, 1.0);
    left * right
}

type Mat4 = [[f64; 4]; 4];

fn mat_identity() -> Mat4 {
    [
        [1.0, 0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ]
}

fn mat_mul(left: Mat4, right: Mat4) -> Mat4 {
    let mut result = [[0.0; 4]; 4];
    for row in 0..4 {
        for column in 0..4 {
            for k in 0..4 {
                result[row][column] += left[row][k] * right[k][column];
            }
        }
    }
    result
}

fn mat_vec(matrix: Mat4, vector: [f64; 4]) -> [f64; 4] {
    let mut result = [0.0; 4];
    for row in 0..4 {
        for column in 0..4 {
            result[row] += matrix[row][column] * vector[column];
        }
    }
    result
}

fn mat_inverse(matrix: Mat4) -> Result<Mat4, String> {
    let mut augmented = [[0.0; 8]; 4];
    for row in 0..4 {
        for column in 0..4 {
            augmented[row][column] = matrix[row][column];
        }
        augmented[row][row + 4] = 1.0;
    }
    for column in 0..4 {
        let pivot = (column..4)
            .max_by(|&left, &right| {
                augmented[left][column]
                    .abs()
                    .partial_cmp(&augmented[right][column].abs())
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
            .ok_or("matrix inverse has no pivot")?;
        if augmented[pivot][column].abs() < 1e-14 {
            return Err("singular relaxed-path transform".into());
        }
        augmented.swap(column, pivot);
        let scale = augmented[column][column];
        for value in &mut augmented[column] {
            *value /= scale;
        }
        for row in 0..4 {
            if row == column {
                continue;
            }
            let factor = augmented[row][column];
            let pivot_row = augmented[column];
            for (k, value) in augmented[row].iter_mut().enumerate() {
                *value -= factor * pivot_row[k];
            }
        }
    }
    let mut inverse = [[0.0; 4]; 4];
    for row in 0..4 {
        inverse[row].copy_from_slice(&augmented[row][4..8]);
    }
    Ok(inverse)
}

fn translation_z(distance: f64) -> Mat4 {
    let mut matrix = mat_identity();
    matrix[2][3] = distance;
    matrix
}

fn rotation_z(angle: f64) -> Mat4 {
    [
        [angle.cos(), angle.sin(), 0.0, 0.0],
        [-angle.sin(), angle.cos(), 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ]
}

fn rotation_x(angle: f64) -> Mat4 {
    [
        [1.0, 0.0, 0.0, 0.0],
        [0.0, angle.cos(), angle.sin(), 0.0],
        [0.0, -angle.sin(), angle.cos(), 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ]
}

fn vector_from_homogeneous(vector: [f64; 4]) -> V3 {
    let w = if vector[3].abs() < 1e-14 {
        1.0
    } else {
        vector[3]
    };
    [vector[0] / w, vector[1] / w, vector[2] / w]
}

fn relaxed_path(sequence: &str, rise: f64) -> Result<RelaxedPath, String> {
    let bytes = sequence.as_bytes();
    let mut path = Vec::with_capacity(bytes.len());
    let mut major_groove = Vec::with_capacity(bytes.len());
    let mut covariance = vec![[[0.0; 2]; 2]; bytes.len()];
    let mut sequence_phase = vec![0.0; bytes.len()];
    let mut minverse_total = mat_identity();
    let translation = translation_z(-rise / 2.0);
    let start = [0.0, 0.0, 0.0, 1.0];
    let start_major_groove = [1.0, 0.0, 0.0, 1.0];
    path.push(vector_from_homogeneous(mat_vec(minverse_total, start)));
    major_groove.push(vector_from_homogeneous(mat_vec(
        minverse_total,
        start_major_groove,
    )));
    for (index, pair) in bytes.windows(2).enumerate() {
        let destination = index + 1;
        let parameter = parameter_for(pair[0], pair[1]);
        sequence_phase[destination] = sequence_phase[index] + parameter.twist_rad;
        let half_twist = parameter.twist_rad / 2.0;
        let beta = parameter.direction_rad - std::f64::consts::FRAC_PI_2;
        let q = mat_mul(
            mat_mul(rotation_z(-beta), rotation_x(-parameter.wedge_rad)),
            rotation_z(beta),
        );
        let local = mat_mul(
            mat_mul(
                mat_mul(translation, rotation_z(half_twist)),
                mat_mul(q, rotation_z(half_twist)),
            ),
            translation,
        );
        minverse_total = mat_mul(mat_inverse(local)?, minverse_total);
        // The public Igor listing stores homogeneous vectors as waves and
        // writes `Minverse_tot^t x StartPos`. In its row-vector convention
        // this is the same physical operation as applying the accumulated
        // inverse transform to a column vector here. Keeping the explicit
        // column-vector form avoids the transpose bug that would otherwise
        // collapse a straight path to the origin.
        let transformed = minverse_total;
        path.push(vector_from_homogeneous(mat_vec(transformed, start)));
        major_groove.push(vector_from_homogeneous(mat_vec(
            transformed,
            start_major_groove,
        )));
        let c = sequence_phase[destination].cos();
        let s = sequence_phase[destination].sin();
        let rotation = [[c, s], [-s, c]];
        // The public table stores tilt-tilt then roll-roll compliance. The
        // Igor implementation places roll-roll on the x axis and tilt-tilt
        // on y, so preserve that ordering here.
        let diagonal = [
            [parameter.roll_compliance, 0.0],
            [0.0, parameter.tilt_compliance],
        ];
        let mut rotated = [[0.0; 2]; 2];
        for row in 0..2 {
            for column in 0..2 {
                for k in 0..2 {
                    for l in 0..2 {
                        rotated[row][column] +=
                            rotation[row][k] * diagonal[k][l] * rotation[column][l];
                    }
                }
            }
        }
        covariance[destination] = rotated;
    }
    let mut normals = Vec::with_capacity(bytes.len());
    for index in 0..bytes.len() {
        let normal = normalize([
            major_groove[index][0] - path[index][0],
            major_groove[index][1] - path[index][1],
            major_groove[index][2] - path[index][2],
        ])
        .ok_or("degenerate relaxed-path groove vector")?;
        normals.push(normal);
    }
    Ok((path, normals, covariance, sequence_phase))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn published_table_has_all_steps_and_expected_order() {
        let table = published_parameters();
        assert_eq!(table.len(), 16);
        assert_eq!(table[0].dinucleotide, "AA");
        assert_eq!(table[15].dinucleotide, "TT");
        assert!((table[0].twist_rad.to_degrees() - 35.606).abs() < 1e-9);
        assert!((table[0].wedge_rad.to_degrees() - 7.197).abs() < 1e-9);
        assert!(
            table
                .iter()
                .all(|p| p.twist_rad > 0.0 && p.wedge_rad >= 0.0)
        );
    }

    #[test]
    fn baseline_is_sequence_sensitive_and_reports_provenance() {
        let a = "AT".repeat(80);
        let b = "GC".repeat(80);
        let first = intrinsic_curvature(&a, CurvatureSettings::default()).unwrap();
        let second = intrinsic_curvature(&b, CurvatureSettings::default()).unwrap();
        assert_eq!(first.parameter_source, PARAMETER_SOURCE);
        assert!(!first.points.is_empty());
        assert_ne!(first.points[0].propensity, second.points[0].propensity);
        assert_eq!(
            first.uncertainty_status,
            "deterministic_published_parameters"
        );
    }

    #[test]
    fn explicit_sensitivity_envelope_is_not_called_a_ci() {
        let profile = intrinsic_curvature(
            &"ACGT".repeat(50),
            CurvatureSettings {
                parameter_sd_fraction: 0.1,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(profile.uncertainty_status, "relative_sensitivity_envelope");
        assert!(profile.points.iter().all(|p| p.propensity_sd >= 0.0));
    }

    #[test]
    fn short_or_invalid_sequences_fail_closed() {
        assert!(intrinsic_curvature("ACGT", CurvatureSettings::default()).is_err());
        assert!(intrinsic_curvature(&"A".repeat(100), CurvatureSettings::default()).is_err());
        assert!(intrinsic_curvature(&"ACNX".repeat(60), CurvatureSettings::default()).is_err());
    }

    #[test]
    fn published_transform_advances_the_relaxed_path() {
        let (path, _normals, _covariance, _phase) = relaxed_path("AT", 3.39).unwrap();
        assert_eq!(path.len(), 2);
        // A dinucleotide step must advance by approximately one rise. This
        // catches accidental use of M^t with a column-vector implementation.
        let dz = path[1][2] - path[0][2];
        assert!((dz - 3.39).abs() < 2e-3, "unexpected step rise: {dz}");
        assert!(
            path[1]
                .iter()
                .zip(path[0].iter())
                .map(|(right, left)| (right - left).powi(2))
                .sum::<f64>()
                .sqrt()
                > 3.0
        );
    }

    #[test]
    fn end_effects_are_opt_in_for_insert_profiles() {
        let sequence = "ACGT".repeat(300);
        let without = intrinsic_curvature(&sequence, CurvatureSettings::default()).unwrap();
        let with = intrinsic_curvature(
            &sequence,
            CurvatureSettings {
                apply_end_effects: true,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(with.points.len() < without.points.len());
        assert!(with.points.iter().any(|point| {
            without
                .points
                .iter()
                .find(|other| other.position_bp == point.position_bp)
                .is_some_and(|other| point.propensity < other.propensity)
        }));
    }
}
