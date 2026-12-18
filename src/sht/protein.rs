//! DNA--protein interface features built from explicit coordinates.
//!
//! These descriptors are deliberately descriptive. They do not infer binding
//! affinity or biological function. A caller must provide a selected protein
//! atom set from `io::protein`; absent coordinates and unsupported element
//! charges remain explicit missing flags.

use crate::geom::vec3::{V3, norm, sub};
use crate::io::{Duplex, Nucleotide, ProteinAtom};
use std::fmt::Write;

#[derive(Clone, Copy, Debug)]
pub struct ProteinFeatureSettings {
    /// DNA--protein contact cutoff in Å.
    pub contact_cutoff_angstrom: f64,
    /// Probe radius used by the directional accessibility proxy in Å.
    pub probe_radius_angstrom: f64,
    /// Protein-neighbour cutoff for the local surface proxy in Å.
    pub neighbour_cutoff_angstrom: f64,
    /// Number of deterministic directions used for accessibility sampling.
    pub accessibility_directions: usize,
    /// Maximum distance for the element-charge proxy in Å.
    pub electrostatic_cutoff_angstrom: f64,
}

impl Default for ProteinFeatureSettings {
    fn default() -> Self {
        Self {
            contact_cutoff_angstrom: 4.0,
            probe_radius_angstrom: 1.4,
            neighbour_cutoff_angstrom: 8.0,
            accessibility_directions: 64,
            electrostatic_cutoff_angstrom: 12.0,
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct DnaProteinFeature {
    pub entry_id: String,
    pub dna_chain_id: String,
    pub residue_id: i64,
    pub insertion_code: Option<String>,
    pub nearest_protein_distance_angstrom: Option<f64>,
    pub contact_atom_count: usize,
    pub interface_occupancy: Option<f64>,
    /// Fraction of deterministic probe directions not blocked by a protein
    /// atom. This is a surface-accessibility proxy, not a full SASA value.
    pub surface_accessible_fraction: Option<f64>,
    pub local_protein_neighbour_count: Option<f64>,
    /// Distance-weighted element-charge proxy; units are arbitrary charge/Å.
    pub element_charge_proxy: Option<f64>,
    pub protein_atoms_missing: bool,
    pub electrostatic_proxy_missing: bool,
}

/// Derive one feature row per selected DNA residue using its C4' coordinate.
pub fn dna_protein_features(
    duplex: &Duplex,
    protein_atoms: &[ProteinAtom],
    settings: ProteinFeatureSettings,
) -> Result<Vec<DnaProteinFeature>, String> {
    validate_settings(settings)?;
    let protein_atoms_missing = protein_atoms.is_empty();
    let mut features = Vec::with_capacity(duplex.nucleotides.len());
    for nucleotide in &duplex.nucleotides {
        features.push(feature_for_residue(
            &duplex.entry_id,
            nucleotide,
            protein_atoms,
            settings,
            protein_atoms_missing,
        ));
    }
    Ok(features)
}

/// Export feature rows without hiding missing-data states.
pub fn features_csv(features: &[DnaProteinFeature]) -> String {
    let mut output = String::from(
        "entry,dna_chain,residue_id,insertion_code,nearest_protein_distance_angstrom,contact_atom_count,interface_occupancy,surface_accessible_fraction,local_protein_neighbour_count,element_charge_proxy,protein_atoms_missing,electrostatic_proxy_missing\n",
    );
    for feature in features {
        writeln!(
            output,
            "{},{},{},{},{},{},{},{},{},{},{},{}",
            csv_field(&feature.entry_id),
            csv_field(&feature.dna_chain_id),
            feature.residue_id,
            feature.insertion_code.as_deref().unwrap_or_default(),
            option_float(feature.nearest_protein_distance_angstrom),
            feature.contact_atom_count,
            option_float(feature.interface_occupancy),
            option_float(feature.surface_accessible_fraction),
            option_float(feature.local_protein_neighbour_count),
            option_float(feature.element_charge_proxy),
            feature.protein_atoms_missing,
            feature.electrostatic_proxy_missing,
        )
        .expect("writing String cannot fail");
    }
    output
}

fn feature_for_residue(
    entry_id: &str,
    nucleotide: &Nucleotide,
    protein_atoms: &[ProteinAtom],
    settings: ProteinFeatureSettings,
    protein_atoms_missing: bool,
) -> DnaProteinFeature {
    let distances: Vec<f64> = protein_atoms
        .iter()
        .map(|atom| norm(sub(atom.coordinate, nucleotide.coordinate)))
        .collect();
    let nearest = distances.iter().copied().min_by(f64::total_cmp);
    let contacts = distances
        .iter()
        .filter(|distance| **distance <= settings.contact_cutoff_angstrom)
        .count();
    let interface_occupancy =
        (!protein_atoms_missing).then(|| contacts as f64 / protein_atoms.len() as f64);
    let surface_accessible_fraction = (!protein_atoms_missing).then(|| {
        let accessible = accessibility_directions(nucleotide.coordinate, protein_atoms, settings);
        accessible as f64 / settings.accessibility_directions as f64
    });
    let local_neighbours = (!protein_atoms_missing).then(|| {
        protein_atoms
            .iter()
            .map(|atom| {
                protein_atoms
                    .iter()
                    .filter(|other| {
                        !std::ptr::eq(*other, atom)
                            && norm(sub(other.coordinate, atom.coordinate))
                                <= settings.neighbour_cutoff_angstrom
                    })
                    .count() as f64
            })
            .sum::<f64>()
            / protein_atoms.len() as f64
    });
    let mut charge_proxy = 0.0;
    let mut supported_charge_atoms = 0;
    for (atom, distance) in protein_atoms.iter().zip(&distances) {
        if *distance > settings.electrostatic_cutoff_angstrom || *distance <= 1e-9 {
            continue;
        }
        if let Some(charge) = element_charge_proxy(atom.element.as_deref()) {
            charge_proxy += charge / distance;
            supported_charge_atoms += 1;
        }
    }
    DnaProteinFeature {
        entry_id: entry_id.to_owned(),
        dna_chain_id: nucleotide.chain_id.clone(),
        residue_id: nucleotide.residue_id,
        insertion_code: nucleotide.insertion_code.clone(),
        nearest_protein_distance_angstrom: nearest,
        contact_atom_count: contacts,
        interface_occupancy,
        surface_accessible_fraction,
        local_protein_neighbour_count: local_neighbours,
        element_charge_proxy: (supported_charge_atoms > 0).then_some(charge_proxy),
        protein_atoms_missing,
        electrostatic_proxy_missing: supported_charge_atoms == 0,
    }
}

fn accessibility_directions(
    center: V3,
    protein_atoms: &[ProteinAtom],
    settings: ProteinFeatureSettings,
) -> usize {
    let count = settings.accessibility_directions;
    let golden_angle = std::f64::consts::PI * (3.0 - 5.0_f64.sqrt());
    (0..count)
        .filter(|index| {
            let z = 1.0 - 2.0 * (*index as f64 + 0.5) / count as f64;
            let radius = (1.0 - z * z).sqrt();
            let theta = golden_angle * *index as f64;
            let direction = [radius * theta.cos(), radius * theta.sin(), z];
            let probe = [
                center[0] + settings.probe_radius_angstrom * direction[0],
                center[1] + settings.probe_radius_angstrom * direction[1],
                center[2] + settings.probe_radius_angstrom * direction[2],
            ];
            protein_atoms
                .iter()
                .all(|atom| norm(sub(atom.coordinate, probe)) > settings.probe_radius_angstrom)
        })
        .count()
}

fn element_charge_proxy(element: Option<&str>) -> Option<f64> {
    match element.map(|value| value.to_ascii_uppercase()).as_deref() {
        Some("N") => Some(0.30),
        Some("O") => Some(-0.30),
        Some("P") => Some(0.50),
        Some("S") => Some(-0.20),
        Some("C") | Some("H") => Some(0.0),
        _ => None,
    }
}

fn validate_settings(settings: ProteinFeatureSettings) -> Result<(), String> {
    if !(settings.contact_cutoff_angstrom.is_finite()
        && settings.contact_cutoff_angstrom > 0.0
        && settings.probe_radius_angstrom.is_finite()
        && settings.probe_radius_angstrom > 0.0
        && settings.neighbour_cutoff_angstrom.is_finite()
        && settings.neighbour_cutoff_angstrom > 0.0
        && settings.electrostatic_cutoff_angstrom.is_finite()
        && settings.electrostatic_cutoff_angstrom > 0.0)
    {
        return Err("protein feature distances must be finite and positive".into());
    }
    if settings.accessibility_directions < 8 {
        return Err("protein accessibility needs at least eight directions".into());
    }
    Ok(())
}

fn option_float(value: Option<f64>) -> String {
    value.map(|value| format!("{value:.9}")).unwrap_or_default()
}

fn csv_field(value: &str) -> String {
    if value.contains(',') || value.contains('"') {
        format!("\"{}\"", value.replace('"', "\"\""))
    } else {
        value.to_owned()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn nucleotide() -> Nucleotide {
        Nucleotide {
            chain_id: "D".into(),
            strand_index: 0,
            residue_id: 1,
            insertion_code: None,
            component_id: "DA".into(),
            coordinate: [0.0, 0.0, 0.0],
            b_factor: None,
        }
    }

    #[test]
    fn features_keep_missing_and_supported_charge_states_explicit() {
        let duplex = Duplex {
            entry_id: "X".into(),
            chain_ids: ["D".into(), "E".into()],
            nucleotides: vec![nucleotide()],
        };
        let missing = dna_protein_features(&duplex, &[], Default::default()).unwrap();
        assert!(missing[0].protein_atoms_missing);
        assert!(missing[0].electrostatic_proxy_missing);
        let atom = ProteinAtom {
            chain_id: "P".into(),
            entity_id: Some("3".into()),
            residue_id: 1,
            insertion_code: None,
            component_id: "LYS".into(),
            atom_id: "NZ".into(),
            element: Some("N".into()),
            coordinate: [2.0, 0.0, 0.0],
            occupancy: Some(1.0),
            b_factor: None,
        };
        let present = dna_protein_features(&duplex, &[atom], Default::default()).unwrap();
        assert_eq!(present[0].contact_atom_count, 1);
        assert!(present[0].element_charge_proxy.is_some());
        assert!(!present[0].protein_atoms_missing);
        assert!(features_csv(&present).contains("surface_accessible_fraction"));
    }
}
