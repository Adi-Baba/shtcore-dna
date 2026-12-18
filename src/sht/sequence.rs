//! Sequence and nearest-neighbour thermodynamics.
//!
//! This module is intentionally independent of the SHT tube geometry.  It
//! supplies a reproducible base/base-pair-step feature layer and a
//! SantaLucia-style DNA/DNA nearest-neighbour free-energy estimate.  It does
//! not infer biological function, binding, or mechanical energy from C4'
//! coordinates alone.

use std::collections::BTreeMap;
use std::fmt;

/// A single nearest-neighbour thermodynamic term.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ThermodynamicTerm {
    /// Enthalpy in kcal/mol.
    pub enthalpy_kcal_mol: f64,
    /// Entropy in cal/(mol K).
    pub entropy_cal_mol_k: f64,
    /// One-standard-deviation uncertainty on enthalpy in kcal/mol.
    pub enthalpy_sd_kcal_mol: f64,
    /// One-standard-deviation uncertainty on entropy in cal/(mol K).
    pub entropy_sd_cal_mol_k: f64,
}

impl ThermodynamicTerm {
    pub const fn new(
        enthalpy_kcal_mol: f64,
        entropy_cal_mol_k: f64,
        enthalpy_sd_kcal_mol: f64,
        entropy_sd_cal_mol_k: f64,
    ) -> Self {
        Self {
            enthalpy_kcal_mol,
            entropy_cal_mol_k,
            enthalpy_sd_kcal_mol,
            entropy_sd_cal_mol_k,
        }
    }

    fn validate(self, label: &str) -> Result<(), String> {
        for (name, value) in [
            ("enthalpy", self.enthalpy_kcal_mol),
            ("entropy", self.entropy_cal_mol_k),
            ("enthalpy_sd", self.enthalpy_sd_kcal_mol),
            ("entropy_sd", self.entropy_sd_cal_mol_k),
        ] {
            if !value.is_finite() {
                return Err(format!("{label} {name} must be finite"));
            }
        }
        if self.enthalpy_sd_kcal_mol < 0.0 || self.entropy_sd_cal_mol_k < 0.0 {
            return Err(format!("{label} uncertainties must be non-negative"));
        }
        Ok(())
    }
}

/// Thermodynamic conditions used by the nearest-neighbour estimate.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ThermodynamicConditions {
    /// Absolute temperature in kelvin.
    pub temperature_k: f64,
    /// Monovalent salt concentration in molar.
    pub sodium_molar: f64,
    /// z-score used to turn the propagated standard deviation into an interval.
    pub confidence_z: f64,
    /// Apply the standard self-complementary entropy correction when valid.
    pub apply_symmetry_correction: bool,
}

impl Default for ThermodynamicConditions {
    fn default() -> Self {
        Self {
            temperature_k: 310.15,
            sodium_molar: 0.050,
            confidence_z: 1.96,
            apply_symmetry_correction: true,
        }
    }
}

impl ThermodynamicConditions {
    fn validate(self) -> Result<(), String> {
        if !self.temperature_k.is_finite() || self.temperature_k <= 0.0 {
            return Err("temperature_k must be finite and positive".into());
        }
        if !self.sodium_molar.is_finite() || self.sodium_molar <= 0.0 {
            return Err("sodium_molar must be finite and positive".into());
        }
        if !self.confidence_z.is_finite() || self.confidence_z < 0.0 {
            return Err("confidence_z must be finite and non-negative".into());
        }
        Ok(())
    }
}

/// Base composition and base-pair-step counts for an ordered strand.
#[derive(Clone, Debug, PartialEq)]
pub struct SequenceFeatures {
    /// Number of A, C, G, and T bases in that order.
    pub base_counts: [usize; 4],
    /// Ordered 4×4 dinucleotide counts, indexed A/C/G/T × A/C/G/T.
    pub step_counts: [[usize; 4]; 4],
    pub base_pairs: usize,
    pub gc_fraction: f64,
    pub self_complementary: bool,
}

impl SequenceFeatures {
    pub fn from_sequence(sequence: &str) -> Result<Self, SequenceError> {
        let bases = normalize_sequence(sequence)?;
        let mut base_counts = [0; 4];
        for &base in &bases {
            base_counts[base_index(base).expect("normalized base") as usize] += 1;
        }
        let mut step_counts = [[0; 4]; 4];
        for pair in bases.windows(2) {
            let first = base_index(pair[0]).expect("normalized base") as usize;
            let second = base_index(pair[1]).expect("normalized base") as usize;
            step_counts[first][second] += 1;
        }
        let base_pairs = bases.len();
        let gc_fraction = if base_pairs == 0 {
            0.0
        } else {
            (base_counts[1] + base_counts[2]) as f64 / base_pairs as f64
        };
        let self_complementary = is_self_complementary(&bases);
        Ok(Self {
            base_counts,
            step_counts,
            base_pairs,
            gc_fraction,
            self_complementary,
        })
    }
}

/// A validated DNA sequence error.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SequenceError {
    Empty,
    InvalidBase { position: usize, base: char },
}

impl fmt::Display for SequenceError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Empty => write!(formatter, "DNA sequence is empty"),
            Self::InvalidBase { position, base } => {
                write!(
                    formatter,
                    "invalid DNA base {base:?} at position {position}"
                )
            }
        }
    }
}

impl std::error::Error for SequenceError {}

/// Free-energy estimate and propagated parameter uncertainty.
#[derive(Clone, Debug, PartialEq)]
pub struct SequenceEnergyEstimate {
    pub sequence: String,
    pub conditions: ThermodynamicConditions,
    pub features: SequenceFeatures,
    pub enthalpy_kcal_mol: f64,
    pub entropy_cal_mol_k: f64,
    pub free_energy_kcal_mol: f64,
    pub free_energy_sd_kcal_mol: f64,
    pub free_energy_ci_low_kcal_mol: f64,
    pub free_energy_ci_high_kcal_mol: f64,
    pub salt_entropy_correction_cal_mol_k: f64,
}

/// Thermodynamic contribution from one ordered base-pair step.
#[derive(Clone, Debug, PartialEq)]
pub struct StepEnergyEstimate {
    pub step_index: usize,
    pub dinucleotide: String,
    pub enthalpy_kcal_mol: f64,
    pub entropy_cal_mol_k: f64,
    pub free_energy_kcal_mol: f64,
    pub free_energy_sd_kcal_mol: f64,
}

/// A step contribution expressed per unit axial length.
#[derive(Clone, Debug, PartialEq)]
pub struct AxialEnergyPoint {
    pub step_index: usize,
    pub height_start: f64,
    pub height_end: f64,
    pub height_midpoint: f64,
    pub interval_length: f64,
    pub free_energy_density_kcal_mol_per_angstrom: f64,
    pub free_energy_sd_density_kcal_mol_per_angstrom: f64,
}

/// Sequence energetics attached to an ordered axial coordinate.
///
/// Step density excludes endpoint initiation/symmetry terms; those terms are
/// retained explicitly so integration does not silently double-count or lose
/// them.
#[derive(Clone, Debug, PartialEq)]
pub struct AxialEnergyProfile {
    pub sequence: String,
    pub heights: Vec<f64>,
    pub points: Vec<AxialEnergyPoint>,
    pub endpoint_free_energy_kcal_mol: f64,
    pub endpoint_free_energy_sd_kcal_mol: f64,
}

/// Stable residue identity used to join sequence records to geometry records.
#[derive(Clone, Debug, PartialEq, Eq, Hash, Ord, PartialOrd)]
pub struct ResidueKey {
    pub chain_id: String,
    pub residue_id: i64,
    pub insertion_code: Option<String>,
}

impl ResidueKey {
    pub fn new(
        chain_id: impl Into<String>,
        residue_id: i64,
        insertion_code: Option<String>,
    ) -> Self {
        Self {
            chain_id: chain_id.into(),
            residue_id,
            insertion_code,
        }
    }
}

/// Sequence-side residue record. `base=None` intentionally preserves an
/// unknown/ambiguous base instead of coercing it to a canonical nucleotide.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SequenceResidue {
    pub key: ResidueKey,
    pub base: Option<char>,
}

impl SequenceResidue {
    pub fn new(key: ResidueKey, base: Option<char>) -> Result<Self, String> {
        if let Some(base) = base {
            let base = base.to_ascii_uppercase();
            if !matches!(base, 'A' | 'C' | 'G' | 'T') {
                return Err(format!("unsupported or ambiguous base {base:?}"));
            }
            return Ok(Self {
                key,
                base: Some(base),
            });
        }
        Ok(Self { key, base: None })
    }

    /// Construct a residue whose base identity is unavailable or ambiguous.
    pub fn unknown(key: ResidueKey) -> Self {
        Self { key, base: None }
    }
}

/// Provenance for a height sampled from one SHT tube section.
///
/// `component_index=None` denotes an aggregate slice value; `Some(index)`
/// denotes one connected component. The optional lineage node lets callers
/// carry the stable cross-height component identity without deriving it from
/// base identity.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ShtComponentRef {
    pub slice_index: usize,
    pub component_index: Option<usize>,
    pub lineage_node_id: Option<usize>,
}

impl ShtComponentRef {
    pub const fn new(
        slice_index: usize,
        component_index: Option<usize>,
        lineage_node_id: Option<usize>,
    ) -> Self {
        Self {
            slice_index,
            component_index,
            lineage_node_id,
        }
    }
}

/// External, caller-supplied mapping from a residue identity to one SHT
/// slice or connected component. No mapping is inferred from coordinates.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ShtResidueAssignment {
    pub key: ResidueKey,
    pub slice_index: usize,
    pub component_index: Option<usize>,
    pub lineage_node_id: Option<usize>,
}

impl ShtResidueAssignment {
    pub const fn new(
        key: ResidueKey,
        slice_index: usize,
        component_index: Option<usize>,
        lineage_node_id: Option<usize>,
    ) -> Self {
        Self {
            key,
            slice_index,
            component_index,
            lineage_node_id,
        }
    }
}

/// Geometry-side residue record. A missing height is retained as a state.
#[derive(Clone, Debug, PartialEq)]
pub struct GeometryResidue {
    pub key: ResidueKey,
    pub height: Option<f64>,
    pub sht_source: Option<ShtComponentRef>,
}

impl GeometryResidue {
    pub fn new(key: ResidueKey, height: Option<f64>) -> Result<Self, String> {
        if let Some(height) = height
            && !height.is_finite()
        {
            return Err("geometry residue height must be finite".into());
        }
        Ok(Self {
            key,
            height,
            sht_source: None,
        })
    }

    /// Attach explicit SHT slice/component provenance after validation.
    pub fn with_sht_source(mut self, source: ShtComponentRef) -> Self {
        self.sht_source = Some(source);
        self
    }
}

/// Explicit state for a sequence/geometry join row.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MappingStatus {
    Matched,
    MissingSequence,
    MissingGeometry,
    Ambiguous,
    UnknownBase,
    MissingHeight,
}

/// One deterministic row in a residue mapping audit.
#[derive(Clone, Debug, PartialEq)]
pub struct ResidueAlignmentRow {
    pub key: ResidueKey,
    pub sequence_index: Option<usize>,
    pub geometry_index: Option<usize>,
    pub base: Option<char>,
    pub height: Option<f64>,
    pub sht_source: Option<ShtComponentRef>,
    pub status: MappingStatus,
}

#[derive(Clone, Debug, PartialEq)]
pub struct ResidueAlignment {
    pub rows: Vec<ResidueAlignmentRow>,
    pub matched: usize,
    pub missing_sequence: usize,
    pub missing_geometry: usize,
    pub ambiguous: usize,
    pub unknown_base: usize,
    pub missing_height: usize,
}

/// Orientation of matched residue heights in deposited sequence order.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AxialOrientation {
    Increasing,
    Decreasing,
    Mixed,
    Insufficient,
}

/// State of one sequence-step-to-geometry join.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum JoinedStepStatus {
    Mapped,
    MissingGeometry,
    Ambiguous,
    UnknownBase,
    MissingHeight,
    NonMonotoneHeight,
}

/// A base-pair step joined to geometry, retaining an explicit no-value state.
#[derive(Clone, Debug, PartialEq)]
pub struct JoinedStepEnergy {
    pub sequence_index: usize,
    pub key_start: ResidueKey,
    pub key_end: ResidueKey,
    pub height_start: Option<f64>,
    pub height_end: Option<f64>,
    pub sht_source_start: Option<ShtComponentRef>,
    pub sht_source_end: Option<ShtComponentRef>,
    pub status: JoinedStepStatus,
    pub free_energy_kcal_mol: Option<f64>,
    pub free_energy_sd_kcal_mol: Option<f64>,
    pub free_energy_density_kcal_mol_per_angstrom: Option<f64>,
    pub free_energy_sd_density_kcal_mol_per_angstrom: Option<f64>,
}

/// Joined sequence energetics and residue-height mapping audit.
#[derive(Clone, Debug, PartialEq)]
pub struct JoinedEnergyProfile {
    pub alignment: ResidueAlignment,
    pub steps: Vec<JoinedStepEnergy>,
    pub orientation: AxialOrientation,
    pub endpoint_free_energy_kcal_mol: Option<f64>,
    pub endpoint_free_energy_sd_kcal_mol: Option<f64>,
}

impl JoinedEnergyProfile {
    pub fn mapped_step_count(&self) -> usize {
        self.steps
            .iter()
            .filter(|step| step.status == JoinedStepStatus::Mapped)
            .count()
    }

    pub fn mapped_energy_kcal_mol(&self) -> f64 {
        self.steps
            .iter()
            .filter_map(|step| step.free_energy_kcal_mol)
            .sum::<f64>()
            + self.endpoint_free_energy_kcal_mol.unwrap_or(0.0)
    }
}

/// Status of interpolation at a requested SHT slice height.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SliceInterpolationStatus {
    Exact,
    Interpolated,
    OutOfRange,
    InsufficientCoverage,
}

#[derive(Clone, Debug, PartialEq)]
pub struct SliceEnergyPoint {
    pub height: f64,
    pub free_energy_density_kcal_mol_per_angstrom: Option<f64>,
    pub free_energy_sd_density_kcal_mol_per_angstrom: Option<f64>,
    pub status: SliceInterpolationStatus,
}

/// One branch-aware sequence-energy candidate at an SHT height.
///
/// Wrapped DNA can visit the same axial height on multiple monotone contour
/// branches.  A single nearest-height value would silently discard that
/// ambiguity, so this type retains the branch and sequence-step provenance.
#[derive(Clone, Debug, PartialEq)]
pub struct SliceEnergyBranchCandidate {
    pub branch_index: usize,
    pub sequence_start: usize,
    pub sequence_end: usize,
    pub sht_source_start: Option<ShtComponentRef>,
    pub sht_source_end: Option<ShtComponentRef>,
    pub point: SliceEnergyPoint,
}

impl AxialEnergyProfile {
    pub fn integrated_free_energy_kcal_mol(&self) -> f64 {
        self.endpoint_free_energy_kcal_mol
            + self
                .points
                .iter()
                .map(|point| {
                    point.free_energy_density_kcal_mol_per_angstrom * point.interval_length
                })
                .sum::<f64>()
    }

    pub fn integrated_free_energy_sd_kcal_mol(&self) -> f64 {
        let variance = self.endpoint_free_energy_sd_kcal_mol.powi(2)
            + self
                .points
                .iter()
                .map(|point| {
                    (point.free_energy_sd_density_kcal_mol_per_angstrom * point.interval_length)
                        .powi(2)
                })
                .sum::<f64>();
        variance.sqrt()
    }
}

/// DNA/DNA nearest-neighbour model with explicit initiation and salt terms.
#[derive(Clone, Debug, PartialEq)]
pub struct NearestNeighborModel {
    /// Terms indexed by the 16 ordered dinucleotides A/C/G/T × A/C/G/T.
    pub terms: [ThermodynamicTerm; 16],
    pub initiation: ThermodynamicTerm,
    /// Entropy correction for a self-complementary duplex in cal/(mol K).
    pub symmetry_entropy_cal_mol_k: f64,
    /// Salt entropy coefficient, conventionally 0.368 cal/(mol K) per step.
    pub salt_entropy_coefficient: f64,
}

impl Default for NearestNeighborModel {
    fn default() -> Self {
        let mut terms = [ThermodynamicTerm::new(0.0, 0.0, 0.0, 0.0); 16];
        let aa = ThermodynamicTerm::new(-7.9, -22.2, 0.20, 0.60);
        let at = ThermodynamicTerm::new(-7.2, -20.4, 0.20, 0.60);
        let ta = ThermodynamicTerm::new(-7.2, -21.3, 0.20, 0.60);
        let ca = ThermodynamicTerm::new(-8.5, -22.7, 0.20, 0.60);
        let gt = ThermodynamicTerm::new(-8.4, -22.4, 0.20, 0.60);
        let ct = ThermodynamicTerm::new(-7.8, -21.0, 0.20, 0.60);
        let ga = ThermodynamicTerm::new(-8.2, -22.2, 0.20, 0.60);
        let cg = ThermodynamicTerm::new(-10.6, -27.2, 0.20, 0.60);
        let gc = ThermodynamicTerm::new(-9.8, -24.4, 0.20, 0.60);
        let gg = ThermodynamicTerm::new(-8.0, -19.9, 0.20, 0.60);
        for (step, term) in [
            ("AA", aa),
            ("TT", aa),
            ("AT", at),
            ("AC", gt),
            ("TA", ta),
            ("TG", ca),
            ("CA", ca),
            ("GT", gt),
            ("CT", ct),
            ("AG", ct),
            ("GA", ga),
            ("TC", ga),
            ("CG", cg),
            ("GC", gc),
            ("GG", gg),
            ("CC", gg),
        ] {
            terms[step_index(step).expect("default dinucleotide")] = term;
        }
        Self {
            terms,
            initiation: ThermodynamicTerm::new(0.2, -5.7, 0.10, 0.30),
            symmetry_entropy_cal_mol_k: -1.4,
            salt_entropy_coefficient: 0.368,
        }
    }
}

impl NearestNeighborModel {
    pub fn validate(&self) -> Result<(), String> {
        for (index, term) in self.terms.iter().copied().enumerate() {
            term.validate(&format!("dinucleotide term {index}"))?;
        }
        self.initiation.validate("initiation term")?;
        for (name, value) in [
            (
                "symmetry_entropy_cal_mol_k",
                self.symmetry_entropy_cal_mol_k,
            ),
            ("salt_entropy_coefficient", self.salt_entropy_coefficient),
        ] {
            if !value.is_finite() {
                return Err(format!("{name} must be finite"));
            }
        }
        Ok(())
    }

    /// Estimate duplex free energy in kcal/mol with a propagated 95%-style
    /// interval controlled by `conditions.confidence_z`.
    pub fn estimate(
        &self,
        sequence: &str,
        conditions: ThermodynamicConditions,
    ) -> Result<SequenceEnergyEstimate, String> {
        self.validate()?;
        conditions.validate()?;
        let bases = normalize_sequence(sequence).map_err(|error| error.to_string())?;
        let normalized: String = bases.iter().map(|base| *base as char).collect();
        let features =
            SequenceFeatures::from_sequence(&normalized).map_err(|error| error.to_string())?;
        let salt_entropy_correction = self.salt_entropy_coefficient
            * (bases.len().saturating_sub(1) as f64)
            * conditions.sodium_molar.ln();
        let mut enthalpy = self.initiation.enthalpy_kcal_mol;
        let mut entropy = self.initiation.entropy_cal_mol_k + salt_entropy_correction;
        let mut variance = self.initiation.enthalpy_sd_kcal_mol.powi(2)
            + (conditions.temperature_k * self.initiation.entropy_sd_cal_mol_k / 1000.0).powi(2);
        for pair in bases.windows(2) {
            let term = self.terms[step_index_bytes(pair).expect("normalized dinucleotide")];
            enthalpy += term.enthalpy_kcal_mol;
            entropy += term.entropy_cal_mol_k;
            variance += term.enthalpy_sd_kcal_mol.powi(2)
                + (conditions.temperature_k * term.entropy_sd_cal_mol_k / 1000.0).powi(2);
        }
        if conditions.apply_symmetry_correction && features.self_complementary {
            entropy += self.symmetry_entropy_cal_mol_k;
        }
        let free_energy = enthalpy - conditions.temperature_k * entropy / 1000.0;
        let sd = variance.sqrt();
        let margin = conditions.confidence_z * sd;
        Ok(SequenceEnergyEstimate {
            sequence: normalized,
            conditions,
            features,
            enthalpy_kcal_mol: enthalpy,
            entropy_cal_mol_k: entropy,
            free_energy_kcal_mol: free_energy,
            free_energy_sd_kcal_mol: sd,
            free_energy_ci_low_kcal_mol: free_energy - margin,
            free_energy_ci_high_kcal_mol: free_energy + margin,
            salt_entropy_correction_cal_mol_k: salt_entropy_correction,
        })
    }

    /// Return one salt-corrected nearest-neighbour contribution per step.
    /// Initiation and self-complementary symmetry terms are intentionally not
    /// folded into these rows; use [`Self::axial_energy_profile`] to retain
    /// them as explicit endpoint terms.
    pub fn step_estimates(
        &self,
        sequence: &str,
        conditions: ThermodynamicConditions,
    ) -> Result<Vec<StepEnergyEstimate>, String> {
        self.validate()?;
        conditions.validate()?;
        let bases = normalize_sequence(sequence).map_err(|error| error.to_string())?;
        let salt_entropy = self.salt_entropy_coefficient * conditions.sodium_molar.ln();
        Ok(bases
            .windows(2)
            .enumerate()
            .map(|(step_index, pair)| {
                let term = self.terms[step_index_bytes(pair).expect("normalized dinucleotide")];
                let entropy = term.entropy_cal_mol_k + salt_entropy;
                let free_energy =
                    term.enthalpy_kcal_mol - conditions.temperature_k * entropy / 1000.0;
                let free_energy_sd = (term.enthalpy_sd_kcal_mol.powi(2)
                    + (conditions.temperature_k * term.entropy_sd_cal_mol_k / 1000.0).powi(2))
                .sqrt();
                StepEnergyEstimate {
                    step_index,
                    dinucleotide: String::from_utf8(pair.to_vec()).expect("normalized bases"),
                    enthalpy_kcal_mol: term.enthalpy_kcal_mol,
                    entropy_cal_mol_k: entropy,
                    free_energy_kcal_mol: free_energy,
                    free_energy_sd_kcal_mol: free_energy_sd,
                }
            })
            .collect())
    }

    /// Attach step energetics to an ordered residue-height vector.
    ///
    /// Heights may increase or decrease with deposited order, but must be
    /// strictly monotone. Each step is converted to energy per Å using the
    /// absolute interval length; endpoint initiation and symmetry corrections
    /// remain explicit in the returned profile.
    pub fn axial_energy_profile(
        &self,
        sequence: &str,
        heights: &[f64],
        conditions: ThermodynamicConditions,
    ) -> Result<AxialEnergyProfile, String> {
        self.validate()?;
        conditions.validate()?;
        let bases = normalize_sequence(sequence).map_err(|error| error.to_string())?;
        if heights.len() != bases.len() {
            return Err(format!(
                "height count {} does not match sequence length {}",
                heights.len(),
                bases.len()
            ));
        }
        if heights.iter().any(|height| !height.is_finite()) {
            return Err("residue heights must be finite".into());
        }
        let direction = heights
            .windows(2)
            .map(|pair| pair[1] - pair[0])
            .find(|delta| delta.abs() > 1e-12)
            .ok_or("residue heights must contain a non-zero interval")?
            .signum();
        if heights
            .windows(2)
            .any(|pair| (pair[1] - pair[0]) * direction <= 1e-12)
        {
            return Err("residue heights must be strictly monotone".into());
        }
        let steps = self.step_estimates(sequence, conditions)?;
        let points = steps
            .iter()
            .zip(heights.windows(2))
            .map(|(step, interval)| {
                let length = (interval[1] - interval[0]).abs();
                AxialEnergyPoint {
                    step_index: step.step_index,
                    height_start: interval[0],
                    height_end: interval[1],
                    height_midpoint: 0.5 * (interval[0] + interval[1]),
                    interval_length: length,
                    free_energy_density_kcal_mol_per_angstrom: step.free_energy_kcal_mol / length,
                    free_energy_sd_density_kcal_mol_per_angstrom: step.free_energy_sd_kcal_mol
                        / length,
                }
            })
            .collect();
        let features =
            SequenceFeatures::from_sequence(sequence).map_err(|error| error.to_string())?;
        let mut endpoint_entropy = self.initiation.entropy_cal_mol_k;
        if conditions.apply_symmetry_correction && features.self_complementary {
            endpoint_entropy += self.symmetry_entropy_cal_mol_k;
        }
        let endpoint_free_energy = self.initiation.enthalpy_kcal_mol
            - conditions.temperature_k * endpoint_entropy / 1000.0;
        let endpoint_sd = (self.initiation.enthalpy_sd_kcal_mol.powi(2)
            + (conditions.temperature_k * self.initiation.entropy_sd_cal_mol_k / 1000.0).powi(2))
        .sqrt();
        Ok(AxialEnergyProfile {
            sequence: bases.iter().map(|base| *base as char).collect(),
            heights: heights.to_vec(),
            points,
            endpoint_free_energy_kcal_mol: endpoint_free_energy,
            endpoint_free_energy_sd_kcal_mol: endpoint_sd,
        })
    }

    /// Join keyed sequence records to keyed residue heights without assuming
    /// that geometry carries base identity. Missing, duplicate, unknown, and
    /// non-monotone states remain explicit in the returned rows.
    pub fn join_sequence_to_geometry(
        &self,
        sequence: &[SequenceResidue],
        geometry: &[GeometryResidue],
        conditions: ThermodynamicConditions,
    ) -> Result<JoinedEnergyProfile, String> {
        self.validate()?;
        conditions.validate()?;
        let alignment = align_residues(sequence, geometry);
        let sequence_indices = index_records(sequence.iter().map(|record| &record.key));
        let geometry_indices = index_records(geometry.iter().map(|record| &record.key));
        let mut steps = Vec::with_capacity(sequence.len().saturating_sub(1));
        for index in 0..sequence.len().saturating_sub(1) {
            let start = &sequence[index];
            let end = &sequence[index + 1];
            let start_geometry = geometry_indices
                .get(&start.key)
                .filter(|indices| indices.len() == 1)
                .and_then(|indices| geometry[indices[0]].height);
            let start_sht_source = geometry_indices
                .get(&start.key)
                .filter(|indices| indices.len() == 1)
                .and_then(|indices| geometry[indices[0]].sht_source.clone());
            let end_geometry = geometry_indices
                .get(&end.key)
                .filter(|indices| indices.len() == 1)
                .and_then(|indices| geometry[indices[0]].height);
            let end_sht_source = geometry_indices
                .get(&end.key)
                .filter(|indices| indices.len() == 1)
                .and_then(|indices| geometry[indices[0]].sht_source.clone());
            let status = if sequence_indices
                .get(&start.key)
                .is_some_and(|indices| indices.len() != 1)
                || sequence_indices
                    .get(&end.key)
                    .is_some_and(|indices| indices.len() != 1)
                || geometry_indices
                    .get(&start.key)
                    .is_some_and(|indices| indices.len() != 1)
                || geometry_indices
                    .get(&end.key)
                    .is_some_and(|indices| indices.len() != 1)
            {
                JoinedStepStatus::Ambiguous
            } else if start.base.is_none() || end.base.is_none() {
                JoinedStepStatus::UnknownBase
            } else if start_geometry.is_none() || end_geometry.is_none() {
                if geometry_indices.contains_key(&start.key)
                    || geometry_indices.contains_key(&end.key)
                {
                    JoinedStepStatus::MissingHeight
                } else {
                    JoinedStepStatus::MissingGeometry
                }
            } else {
                JoinedStepStatus::Mapped
            };
            let mut row = JoinedStepEnergy {
                sequence_index: index,
                key_start: start.key.clone(),
                key_end: end.key.clone(),
                height_start: start_geometry,
                height_end: end_geometry,
                sht_source_start: start_sht_source,
                sht_source_end: end_sht_source,
                status,
                free_energy_kcal_mol: None,
                free_energy_sd_kcal_mol: None,
                free_energy_density_kcal_mol_per_angstrom: None,
                free_energy_sd_density_kcal_mol_per_angstrom: None,
            };
            if status == JoinedStepStatus::Mapped {
                let first = start.base.expect("mapped start base") as u8;
                let second = end.base.expect("mapped end base") as u8;
                let term = self.terms[step_index_bytes(&[first, second])?];
                let salt_entropy = self.salt_entropy_coefficient * conditions.sodium_molar.ln();
                let entropy = term.entropy_cal_mol_k + salt_entropy;
                let free_energy =
                    term.enthalpy_kcal_mol - conditions.temperature_k * entropy / 1000.0;
                let free_energy_sd = (term.enthalpy_sd_kcal_mol.powi(2)
                    + (conditions.temperature_k * term.entropy_sd_cal_mol_k / 1000.0).powi(2))
                .sqrt();
                let length = (end_geometry.expect("mapped end height")
                    - start_geometry.expect("mapped start height"))
                .abs();
                if length <= 1e-12 {
                    row.status = JoinedStepStatus::NonMonotoneHeight;
                } else {
                    row.free_energy_kcal_mol = Some(free_energy);
                    row.free_energy_sd_kcal_mol = Some(free_energy_sd);
                    row.free_energy_density_kcal_mol_per_angstrom = Some(free_energy / length);
                    row.free_energy_sd_density_kcal_mol_per_angstrom =
                        Some(free_energy_sd / length);
                }
            }
            steps.push(row);
        }
        let orientation = orientation_from_steps(&steps);
        let all_complete = !sequence.is_empty()
            && sequence.iter().all(|record| record.base.is_some())
            && sequence.iter().all(|record| {
                sequence_indices
                    .get(&record.key)
                    .is_some_and(|indices| indices.len() == 1)
                    && geometry_indices
                        .get(&record.key)
                        .is_some_and(|indices| indices.len() == 1)
                    && geometry[geometry_indices[&record.key][0]].height.is_some()
            })
            && steps
                .iter()
                .all(|step| step.status == JoinedStepStatus::Mapped);
        let (endpoint_free_energy_kcal_mol, endpoint_free_energy_sd_kcal_mol) = if all_complete {
            let bases: Vec<u8> = sequence
                .iter()
                .map(|record| record.base.expect("complete base") as u8)
                .collect();
            let (energy, sd) = self.endpoint_terms(&bases, conditions);
            (Some(energy), Some(sd))
        } else {
            (None, None)
        };
        Ok(JoinedEnergyProfile {
            alignment,
            steps,
            orientation,
            endpoint_free_energy_kcal_mol,
            endpoint_free_energy_sd_kcal_mol,
        })
    }

    fn endpoint_terms(&self, bases: &[u8], conditions: ThermodynamicConditions) -> (f64, f64) {
        let mut entropy = self.initiation.entropy_cal_mol_k;
        if conditions.apply_symmetry_correction && is_self_complementary(bases) {
            entropy += self.symmetry_entropy_cal_mol_k;
        }
        let energy =
            self.initiation.enthalpy_kcal_mol - conditions.temperature_k * entropy / 1000.0;
        let sd = (self.initiation.enthalpy_sd_kcal_mol.powi(2)
            + (conditions.temperature_k * self.initiation.entropy_sd_cal_mol_k / 1000.0).powi(2))
        .sqrt();
        (energy, sd)
    }
}

/// Join each requested SHT height to the nearest valid pair-step density by
/// linear interpolation. A caller-provided height uncertainty is propagated
/// through the local slope; no extrapolation is performed.
pub fn interpolate_joined_energy(
    profile: &JoinedEnergyProfile,
    target_heights: &[f64],
    height_sd_angstrom: f64,
) -> Result<Vec<SliceEnergyPoint>, String> {
    if !height_sd_angstrom.is_finite() || height_sd_angstrom < 0.0 {
        return Err("height_sd_angstrom must be finite and non-negative".into());
    }
    if profile.orientation == AxialOrientation::Mixed
        || profile.orientation == AxialOrientation::Insufficient
    {
        return Ok(target_heights
            .iter()
            .map(|height| SliceEnergyPoint {
                height: *height,
                free_energy_density_kcal_mol_per_angstrom: None,
                free_energy_sd_density_kcal_mol_per_angstrom: None,
                status: SliceInterpolationStatus::InsufficientCoverage,
            })
            .collect());
    }
    let mut points: Vec<(usize, f64, f64, f64)> = profile
        .steps
        .iter()
        .filter_map(|step| {
            Some((
                step.sequence_index,
                0.5 * (step.height_start? + step.height_end?),
                step.free_energy_density_kcal_mol_per_angstrom?,
                step.free_energy_sd_density_kcal_mol_per_angstrom?,
            ))
        })
        .collect();
    if points.is_empty() {
        return Ok(target_heights
            .iter()
            .map(|height| SliceEnergyPoint {
                height: *height,
                free_energy_density_kcal_mol_per_angstrom: None,
                free_energy_sd_density_kcal_mol_per_angstrom: None,
                status: SliceInterpolationStatus::InsufficientCoverage,
            })
            .collect());
    }
    points.sort_by(|left, right| left.1.total_cmp(&right.1));
    let output = target_heights
        .iter()
        .map(|height| {
            if !height.is_finite() {
                return SliceEnergyPoint {
                    height: *height,
                    free_energy_density_kcal_mol_per_angstrom: None,
                    free_energy_sd_density_kcal_mol_per_angstrom: None,
                    status: SliceInterpolationStatus::OutOfRange,
                };
            }
            if let Some(point) = points
                .iter()
                .find(|point| (point.1 - *height).abs() <= 1e-12)
            {
                return SliceEnergyPoint {
                    height: *height,
                    free_energy_density_kcal_mol_per_angstrom: Some(point.2),
                    free_energy_sd_density_kcal_mol_per_angstrom: Some(point.3),
                    status: SliceInterpolationStatus::Exact,
                };
            }
            let bracket = points.windows(2).find(|pair| {
                pair[0].1 < *height
                    && *height < pair[1].1
                    && (pair[1].0 as isize - pair[0].0 as isize).abs() == 1
            });
            let Some(pair) = bracket else {
                return SliceEnergyPoint {
                    height: *height,
                    free_energy_density_kcal_mol_per_angstrom: None,
                    free_energy_sd_density_kcal_mol_per_angstrom: None,
                    status: if *height < points[0].1 || *height > points[points.len() - 1].1 {
                        SliceInterpolationStatus::OutOfRange
                    } else {
                        SliceInterpolationStatus::InsufficientCoverage
                    },
                };
            };
            let fraction = (*height - pair[0].1) / (pair[1].1 - pair[0].1);
            let value = pair[0].2 + fraction * (pair[1].2 - pair[0].2);
            let slope = (pair[1].2 - pair[0].2) / (pair[1].1 - pair[0].1);
            let sd = ((1.0 - fraction).powi(2) * pair[0].3.powi(2)
                + fraction.powi(2) * pair[1].3.powi(2)
                + (slope.abs() * height_sd_angstrom).powi(2))
            .sqrt();
            SliceEnergyPoint {
                height: *height,
                free_energy_density_kcal_mol_per_angstrom: Some(value),
                free_energy_sd_density_kcal_mol_per_angstrom: Some(sd),
                status: SliceInterpolationStatus::Interpolated,
            }
        })
        .collect();
    Ok(output)
}

/// Interpolate sequence energetics on every monotone contour branch.
///
/// Unlike [`interpolate_joined_energy`], this function does not reject a
/// wrapped/mixed axial orientation.  It splits mapped pair-step midpoints at
/// sign changes or sequence gaps and returns all candidates whose branch
/// spans each target height.  An empty candidate list is an explicit
/// out-of-range/insufficient-coverage result; no branch is selected by a
/// nearest-height heuristic.
pub fn interpolate_joined_energy_branches(
    profile: &JoinedEnergyProfile,
    target_heights: &[f64],
    height_sd_angstrom: f64,
) -> Result<Vec<Vec<SliceEnergyBranchCandidate>>, String> {
    if !height_sd_angstrom.is_finite() || height_sd_angstrom < 0.0 {
        return Err("height_sd_angstrom must be finite and non-negative".into());
    }
    #[derive(Clone)]
    struct BranchPoint {
        sequence_index: usize,
        height: f64,
        value: f64,
        sd: f64,
        source_start: Option<ShtComponentRef>,
        source_end: Option<ShtComponentRef>,
        direction: f64,
    }
    let mapped = profile
        .steps
        .iter()
        .filter_map(|step| {
            Some(BranchPoint {
                sequence_index: step.sequence_index,
                height: 0.5 * (step.height_start? + step.height_end?),
                value: step.free_energy_density_kcal_mol_per_angstrom?,
                sd: step.free_energy_sd_density_kcal_mol_per_angstrom?,
                source_start: step.sht_source_start.clone(),
                source_end: step.sht_source_end.clone(),
                direction: (step.height_end? - step.height_start?).signum(),
            })
        })
        .collect::<Vec<_>>();
    let mut branches: Vec<Vec<BranchPoint>> = Vec::new();
    let mut current = Vec::new();
    let mut sign = 0.0;
    for point in mapped {
        let Some(previous) = current.last().cloned() else {
            sign = point.direction;
            current.push(point);
            continue;
        };
        let midpoint_sign = (point.height - previous.height).signum();
        if point.sequence_index != previous.sequence_index + 1
            || point.direction == 0.0
            || midpoint_sign == 0.0
            || (sign != 0.0 && point.direction != sign)
            || (sign != 0.0 && midpoint_sign != sign)
        {
            if !current.is_empty() {
                branches.push(std::mem::take(&mut current));
            }
            sign = point.direction;
        }
        current.push(point);
    }
    if !current.is_empty() {
        branches.push(current);
    }

    let mut output = Vec::with_capacity(target_heights.len());
    for height in target_heights {
        let mut candidates = Vec::new();
        if !height.is_finite() {
            output.push(candidates);
            continue;
        }
        for (branch_index, branch) in branches.iter().enumerate() {
            if let Some(point) = branch
                .iter()
                .find(|point| (point.height - *height).abs() <= 1e-12)
            {
                candidates.push(SliceEnergyBranchCandidate {
                    branch_index,
                    sequence_start: point.sequence_index,
                    sequence_end: point.sequence_index,
                    sht_source_start: point.source_start.clone(),
                    sht_source_end: point.source_end.clone(),
                    point: SliceEnergyPoint {
                        height: *height,
                        free_energy_density_kcal_mol_per_angstrom: Some(point.value),
                        free_energy_sd_density_kcal_mol_per_angstrom: Some(point.sd),
                        status: SliceInterpolationStatus::Exact,
                    },
                });
                continue;
            }
            let mut branch_points = branch.clone();
            branch_points.sort_by(|left, right| {
                left.height
                    .total_cmp(&right.height)
                    .then_with(|| left.sequence_index.cmp(&right.sequence_index))
            });
            let Some(pair) = branch_points.windows(2).find(|pair| {
                pair[0].sequence_index.abs_diff(pair[1].sequence_index) == 1
                    && pair[0].height < *height
                    && *height < pair[1].height
            }) else {
                continue;
            };
            let fraction = (*height - pair[0].height) / (pair[1].height - pair[0].height);
            let value = pair[0].value + fraction * (pair[1].value - pair[0].value);
            let slope = (pair[1].value - pair[0].value) / (pair[1].height - pair[0].height);
            let sd = ((1.0 - fraction).powi(2) * pair[0].sd.powi(2)
                + fraction.powi(2) * pair[1].sd.powi(2)
                + (slope.abs() * height_sd_angstrom).powi(2))
            .sqrt();
            candidates.push(SliceEnergyBranchCandidate {
                branch_index,
                sequence_start: pair[0].sequence_index.min(pair[1].sequence_index),
                sequence_end: pair[0].sequence_index.max(pair[1].sequence_index),
                sht_source_start: pair[0].source_start.clone(),
                sht_source_end: pair[1].source_end.clone(),
                point: SliceEnergyPoint {
                    height: *height,
                    free_energy_density_kcal_mol_per_angstrom: Some(value),
                    free_energy_sd_density_kcal_mol_per_angstrom: Some(sd),
                    status: SliceInterpolationStatus::Interpolated,
                },
            });
        }
        output.push(candidates);
    }
    Ok(output)
}

pub fn align_residues(
    sequence: &[SequenceResidue],
    geometry: &[GeometryResidue],
) -> ResidueAlignment {
    let sequence_indices = index_records(sequence.iter().map(|record| &record.key));
    let geometry_indices = index_records(geometry.iter().map(|record| &record.key));
    let mut keys = BTreeMap::new();
    for key in sequence_indices.keys().chain(geometry_indices.keys()) {
        keys.insert(key.clone(), ());
    }
    let mut rows = Vec::with_capacity(keys.len());
    for key in keys.keys() {
        let sequence_positions = sequence_indices.get(key);
        let geometry_positions = geometry_indices.get(key);
        let status = match (sequence_positions, geometry_positions) {
            (None, _) => MappingStatus::MissingSequence,
            (_, None) => MappingStatus::MissingGeometry,
            (Some(sequence_positions), Some(geometry_positions))
                if sequence_positions.len() != 1 || geometry_positions.len() != 1 =>
            {
                MappingStatus::Ambiguous
            }
            (Some(sequence_positions), Some(_geometry_positions))
                if sequence[sequence_positions[0]].base.is_none() =>
            {
                MappingStatus::UnknownBase
            }
            (Some(_sequence_positions), Some(geometry_positions))
                if geometry[geometry_positions[0]].height.is_none() =>
            {
                MappingStatus::MissingHeight
            }
            (Some(_), Some(_)) => MappingStatus::Matched,
        };
        let sequence_index =
            sequence_positions.and_then(|positions| (positions.len() == 1).then_some(positions[0]));
        let geometry_index =
            geometry_positions.and_then(|positions| (positions.len() == 1).then_some(positions[0]));
        rows.push(ResidueAlignmentRow {
            key: key.clone(),
            sequence_index,
            geometry_index,
            base: sequence_index.and_then(|index| sequence[index].base),
            height: geometry_index.and_then(|index| geometry[index].height),
            sht_source: geometry_index.and_then(|index| geometry[index].sht_source.clone()),
            status,
        });
    }
    let count = |status| rows.iter().filter(|row| row.status == status).count();
    let matched = count(MappingStatus::Matched);
    let missing_sequence = count(MappingStatus::MissingSequence);
    let missing_geometry = count(MappingStatus::MissingGeometry);
    let ambiguous = count(MappingStatus::Ambiguous);
    let unknown_base = count(MappingStatus::UnknownBase);
    let missing_height = count(MappingStatus::MissingHeight);
    ResidueAlignment {
        rows,
        matched,
        missing_sequence,
        missing_geometry,
        ambiguous,
        unknown_base,
        missing_height,
    }
}

fn index_records<'a, I>(records: I) -> BTreeMap<ResidueKey, Vec<usize>>
where
    I: Iterator<Item = &'a ResidueKey>,
{
    let mut indices = BTreeMap::new();
    for (index, key) in records.enumerate() {
        indices
            .entry(key.clone())
            .or_insert_with(Vec::new)
            .push(index);
    }
    indices
}

fn orientation_from_steps(steps: &[JoinedStepEnergy]) -> AxialOrientation {
    let signs: Vec<f64> = steps
        .iter()
        .filter_map(|step| {
            if step.status != JoinedStepStatus::Mapped {
                return None;
            }
            Some((step.height_end? - step.height_start?).signum())
        })
        .collect();
    if signs.is_empty() {
        AxialOrientation::Insufficient
    } else if signs.iter().all(|sign| *sign > 0.0) {
        AxialOrientation::Increasing
    } else if signs.iter().all(|sign| *sign < 0.0) {
        AxialOrientation::Decreasing
    } else {
        AxialOrientation::Mixed
    }
}

/// Normalize whitespace/case and validate a DNA sequence.
pub fn normalize_sequence(sequence: &str) -> Result<Vec<u8>, SequenceError> {
    let mut bases = Vec::new();
    for (position, character) in sequence.chars().enumerate() {
        if character.is_whitespace() {
            continue;
        }
        let upper = character.to_ascii_uppercase();
        if !matches!(upper, 'A' | 'C' | 'G' | 'T') {
            return Err(SequenceError::InvalidBase {
                position,
                base: character,
            });
        }
        bases.push(upper as u8);
    }
    if bases.is_empty() {
        return Err(SequenceError::Empty);
    }
    Ok(bases)
}

/// Reverse-complement a validated DNA sequence.
pub fn reverse_complement(sequence: &str) -> Result<String, SequenceError> {
    let bases = normalize_sequence(sequence)?;
    Ok(bases
        .iter()
        .rev()
        .map(|base| complement(*base) as char)
        .collect())
}

fn is_self_complementary(bases: &[u8]) -> bool {
    bases
        .iter()
        .zip(bases.iter().rev())
        .all(|(left, right)| complement(*left) == *right)
}

fn complement(base: u8) -> u8 {
    match base {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        _ => b'?',
    }
}

fn base_index(base: u8) -> Option<u8> {
    match base {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

fn step_index(step: &str) -> Option<usize> {
    let bytes = step.as_bytes();
    if bytes.len() != 2 {
        return None;
    }
    step_index_bytes(bytes).ok()
}

fn step_index_bytes(step: &[u8]) -> Result<usize, String> {
    if step.len() != 2 {
        return Err("dinucleotide step must have length two".into());
    }
    let first = base_index(step[0]).ok_or("invalid first dinucleotide base")? as usize;
    let second = base_index(step[1]).ok_or("invalid second dinucleotide base")? as usize;
    Ok(4 * first + second)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn normalizes_and_counts_sequence_features() {
        let features = SequenceFeatures::from_sequence(" acgT\n").unwrap();
        assert_eq!(features.base_counts, [1, 1, 1, 1]);
        assert_eq!(features.base_pairs, 4);
        assert!((features.gc_fraction - 0.5).abs() < 1e-12);
        assert_eq!(features.step_counts[0][1], 1);
        assert_eq!(features.step_counts[1][2], 1);
        assert_eq!(features.step_counts[2][3], 1);
    }

    #[test]
    fn reverse_complement_is_involutive() {
        let sequence = "ACGTTGCA";
        let reverse = reverse_complement(sequence).unwrap();
        assert_eq!(reverse_complement(&reverse).unwrap(), sequence);
    }

    #[test]
    fn nearest_neighbor_energy_is_reverse_complement_invariant() {
        let model = NearestNeighborModel::default();
        let conditions = ThermodynamicConditions::default();
        let sequence = "ACGTCAGTAC";
        let reverse = reverse_complement(sequence).unwrap();
        let first = model.estimate(sequence, conditions).unwrap();
        let second = model.estimate(&reverse, conditions).unwrap();
        assert!((first.free_energy_kcal_mol - second.free_energy_kcal_mol).abs() < 1e-12);
        assert!((first.free_energy_sd_kcal_mol - second.free_energy_sd_kcal_mol).abs() < 1e-12);
    }

    #[test]
    fn energy_interval_is_reproducible_and_temperature_sensitive() {
        let model = NearestNeighborModel::default();
        let cold = model
            .estimate(
                "ATGCATGC",
                ThermodynamicConditions {
                    temperature_k: 298.15,
                    ..Default::default()
                },
            )
            .unwrap();
        let warm = model
            .estimate(
                "ATGCATGC",
                ThermodynamicConditions {
                    temperature_k: 310.15,
                    ..Default::default()
                },
            )
            .unwrap();
        assert!(cold.free_energy_sd_kcal_mol > 0.0);
        assert!(cold.free_energy_ci_low_kcal_mol < cold.free_energy_kcal_mol);
        assert!(cold.free_energy_kcal_mol != warm.free_energy_kcal_mol);
    }

    #[test]
    fn self_complementary_symmetry_correction_is_explicit() {
        let model = NearestNeighborModel::default();
        let corrected = model
            .estimate("AT", ThermodynamicConditions::default())
            .unwrap();
        let uncorrected = model
            .estimate(
                "AT",
                ThermodynamicConditions {
                    apply_symmetry_correction: false,
                    ..Default::default()
                },
            )
            .unwrap();
        assert!(corrected.features.self_complementary);
        let expected = -ThermodynamicConditions::default().temperature_k
            * model.symmetry_entropy_cal_mol_k
            / 1000.0;
        assert!(
            (corrected.free_energy_kcal_mol - uncorrected.free_energy_kcal_mol - expected).abs()
                < 1e-12
        );
    }

    #[test]
    fn axial_profile_preserves_total_energy_for_unequal_spacing_and_reverse_order() {
        let model = NearestNeighborModel::default();
        let conditions = ThermodynamicConditions::default();
        let sequence = "ACGTA";
        let estimate = model.estimate(sequence, conditions).unwrap();
        let forward = model
            .axial_energy_profile(sequence, &[0.0, 3.2, 6.8, 10.0, 14.1], conditions)
            .unwrap();
        let reverse = model
            .axial_energy_profile(sequence, &[14.1, 10.0, 6.8, 3.2, 0.0], conditions)
            .unwrap();
        assert!(
            (forward.integrated_free_energy_kcal_mol() - estimate.free_energy_kcal_mol).abs()
                < 1e-12
        );
        assert!(
            (reverse.integrated_free_energy_kcal_mol() - estimate.free_energy_kcal_mol).abs()
                < 1e-12
        );
        assert_eq!(forward.points.len(), 4);
        assert!(
            forward
                .points
                .iter()
                .all(|point| point.interval_length > 0.0)
        );
    }

    #[test]
    fn axial_profile_rejects_non_monotone_heights() {
        let model = NearestNeighborModel::default();
        assert!(
            model
                .axial_energy_profile(
                    "ACGT",
                    &[0.0, 1.0, 0.5, 2.0],
                    ThermodynamicConditions::default()
                )
                .is_err()
        );
    }

    #[test]
    fn invalid_sequence_and_conditions_fail_closed() {
        assert!(SequenceFeatures::from_sequence("AX").is_err());
        assert!(
            NearestNeighborModel::default()
                .estimate(
                    "ACGT",
                    ThermodynamicConditions {
                        sodium_molar: 0.0,
                        ..Default::default()
                    },
                )
                .is_err()
        );
    }

    fn key(chain: &str, residue_id: i64) -> ResidueKey {
        ResidueKey::new(chain, residue_id, None)
    }

    #[test]
    fn alignment_keeps_missing_duplicate_unknown_and_height_states_explicit() {
        let sequence = vec![
            SequenceResidue::new(key("A", 1), Some('A')).unwrap(),
            SequenceResidue::unknown(key("A", 2)),
            SequenceResidue::new(key("A", 3), Some('G')).unwrap(),
            SequenceResidue::new(key("A", 5), Some('T')).unwrap(),
        ];
        let geometry = vec![
            GeometryResidue::new(key("A", 1), Some(0.0)).unwrap(),
            GeometryResidue::new(key("A", 2), Some(3.0)).unwrap(),
            GeometryResidue::new(key("A", 3), Some(6.0)).unwrap(),
            GeometryResidue::new(key("A", 3), Some(6.1)).unwrap(),
            GeometryResidue::new(key("A", 5), None).unwrap(),
            GeometryResidue::new(key("A", 6), Some(12.0)).unwrap(),
        ];
        let alignment = align_residues(&sequence, &geometry);
        assert_eq!(alignment.matched, 1);
        assert_eq!(alignment.ambiguous, 1);
        assert_eq!(alignment.unknown_base, 1);
        assert_eq!(alignment.missing_height, 1);
        assert_eq!(alignment.missing_sequence, 1);
        assert!(
            alignment
                .rows
                .iter()
                .any(|row| row.key.residue_id == 3 && row.status == MappingStatus::Ambiguous)
        );
        assert!(
            alignment
                .rows
                .iter()
                .any(|row| row.key.residue_id == 2 && row.status == MappingStatus::UnknownBase)
        );
    }

    #[test]
    fn joined_profile_conserves_complete_sequence_energy_and_orientation() {
        let model = NearestNeighborModel::default();
        let conditions = ThermodynamicConditions::default();
        let sequence_text = "ACGT";
        let sequence = sequence_text
            .chars()
            .enumerate()
            .map(|(index, base)| {
                SequenceResidue::new(key("A", index as i64 + 1), Some(base)).unwrap()
            })
            .collect::<Vec<_>>();
        let geometry = [0.0, 3.2, 6.8, 10.2]
            .into_iter()
            .enumerate()
            .map(|(index, height)| {
                GeometryResidue::new(key("A", index as i64 + 1), Some(height))
                    .unwrap()
                    .with_sht_source(ShtComponentRef::new(index, Some(index % 2), Some(index)))
            })
            .collect::<Vec<_>>();
        let joined = model
            .join_sequence_to_geometry(&sequence, &geometry, conditions)
            .unwrap();
        let estimate = model.estimate(sequence_text, conditions).unwrap();
        assert_eq!(joined.orientation, AxialOrientation::Increasing);
        assert_eq!(joined.mapped_step_count(), 3);
        assert_eq!(joined.alignment.matched, 4);
        assert!((joined.mapped_energy_kcal_mol() - estimate.free_energy_kcal_mol).abs() < 1e-12);
        assert_eq!(
            joined.steps[0].sht_source_start,
            Some(ShtComponentRef::new(0, Some(0), Some(0)))
        );
        assert_eq!(
            joined.alignment.rows[0].sht_source,
            Some(ShtComponentRef::new(0, Some(0), Some(0)))
        );
        assert!(
            joined
                .steps
                .iter()
                .all(|step| step.status == JoinedStepStatus::Mapped)
        );
    }

    #[test]
    fn reversed_join_supports_decreasing_orientation_and_interpolation() {
        let model = NearestNeighborModel::default();
        let conditions = ThermodynamicConditions::default();
        let sequence = "ACGT"
            .chars()
            .enumerate()
            .map(|(index, base)| {
                SequenceResidue::new(key("A", index as i64 + 1), Some(base)).unwrap()
            })
            .collect::<Vec<_>>();
        let geometry = [10.2, 6.8, 3.2, 0.0]
            .into_iter()
            .enumerate()
            .map(|(index, height)| {
                GeometryResidue::new(key("A", index as i64 + 1), Some(height)).unwrap()
            })
            .collect::<Vec<_>>();
        let joined = model
            .join_sequence_to_geometry(&sequence, &geometry, conditions)
            .unwrap();
        assert_eq!(joined.orientation, AxialOrientation::Decreasing);
        let points = interpolate_joined_energy(&joined, &[5.0, 3.3], 0.2).unwrap();
        assert_eq!(points[0].status, SliceInterpolationStatus::Exact);
        assert_eq!(points[1].status, SliceInterpolationStatus::Interpolated);
        let no_height_error = interpolate_joined_energy(&joined, &[3.3], 0.0).unwrap();
        assert!(
            points[1]
                .free_energy_sd_density_kcal_mol_per_angstrom
                .unwrap()
                > no_height_error[0]
                    .free_energy_sd_density_kcal_mol_per_angstrom
                    .unwrap()
        );
    }

    #[test]
    fn interpolation_does_not_bridge_a_missing_step() {
        let model = NearestNeighborModel::default();
        let sequence = "ACGTA"
            .chars()
            .enumerate()
            .map(|(index, base)| {
                SequenceResidue::new(key("A", index as i64 + 1), Some(base)).unwrap()
            })
            .collect::<Vec<_>>();
        let geometry = vec![
            GeometryResidue::new(key("A", 1), Some(0.0)).unwrap(),
            GeometryResidue::new(key("A", 2), Some(3.2)).unwrap(),
            GeometryResidue::new(key("A", 3), None).unwrap(),
            GeometryResidue::new(key("A", 4), Some(10.2)).unwrap(),
            GeometryResidue::new(key("A", 5), Some(13.4)).unwrap(),
        ];
        let joined = model
            .join_sequence_to_geometry(&sequence, &geometry, ThermodynamicConditions::default())
            .unwrap();
        assert_eq!(joined.steps[1].status, JoinedStepStatus::MissingHeight);
        let points = interpolate_joined_energy(&joined, &[6.7], 0.1).unwrap();
        assert_eq!(
            points[0].status,
            SliceInterpolationStatus::InsufficientCoverage
        );
        assert!(
            points[0]
                .free_energy_density_kcal_mol_per_angstrom
                .is_none()
        );
        assert!(joined.endpoint_free_energy_kcal_mol.is_none());
    }

    #[test]
    fn mixed_orientation_returns_all_monotone_branch_candidates() {
        let model = NearestNeighborModel::default();
        let sequence = "ACGTA"
            .chars()
            .enumerate()
            .map(|(index, base)| {
                SequenceResidue::new(key("A", index as i64 + 1), Some(base)).unwrap()
            })
            .collect::<Vec<_>>();
        let geometry = [0.0, 3.2, 6.4, 3.2, 0.0]
            .into_iter()
            .enumerate()
            .map(|(index, height)| {
                GeometryResidue::new(key("A", index as i64 + 1), Some(height)).unwrap()
            })
            .collect::<Vec<_>>();
        let joined = model
            .join_sequence_to_geometry(&sequence, &geometry, ThermodynamicConditions::default())
            .unwrap();
        assert_eq!(joined.orientation, AxialOrientation::Mixed);
        let candidates = interpolate_joined_energy_branches(&joined, &[3.2], 0.1).unwrap();
        assert_eq!(candidates.len(), 1);
        assert_eq!(candidates[0].len(), 2);
        assert_ne!(candidates[0][0].branch_index, candidates[0][1].branch_index);
        assert!(candidates[0].iter().all(|candidate| {
            candidate.point.status == SliceInterpolationStatus::Interpolated
                && candidate.sequence_end == candidate.sequence_start + 1
        }));
    }
}
