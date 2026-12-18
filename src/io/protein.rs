//! Deterministic first-model protein atom ingestion for DNA--protein features.
//!
//! This reader is intentionally separate from the C4' duplex reader. A caller
//! must select protein label chains and/or entity IDs explicitly; the parser
//! never guesses a protein partner from proximity. Alternate locations follow
//! the same contract as the duplex reader: blank is preferred, otherwise the
//! highest occupancy wins, with lexicographic altloc tie-breaking.

use super::mmcif::tokenize_mmcif;
use super::pdb::{looks_like_pdb, pdb_to_mmcif};
use crate::geom::vec3::V3;
use std::collections::BTreeMap;

const DNA_COMPONENTS: &[&str] = &["A", "C", "G", "T", "DA", "DC", "DG", "DT", "DI", "DU"];
type AtomKey = (String, i64, Option<String>, String);
type ChosenAtom = (ProteinAtom, String, usize);

#[derive(Clone, Debug, PartialEq)]
pub struct ProteinAtom {
    pub chain_id: String,
    pub entity_id: Option<String>,
    pub residue_id: i64,
    pub insertion_code: Option<String>,
    pub component_id: String,
    pub atom_id: String,
    pub element: Option<String>,
    pub coordinate: V3,
    pub occupancy: Option<f64>,
    pub b_factor: Option<f64>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct ProteinStructure {
    pub entry_id: String,
    pub model_id: String,
    pub atoms: Vec<ProteinAtom>,
}

#[derive(Clone, Debug, Default)]
pub struct ProteinSelection {
    /// Canonical `_atom_site.label_asym_id` values.
    pub chain_ids: Vec<String>,
    /// Canonical `_atom_site.label_entity_id` values.
    pub entity_ids: Vec<String>,
}

/// Read selected protein atoms from an mmCIF document or a legacy PDB file.
///
/// PDB input is normalized to an equivalent `_atom_site` loop first, so both
/// formats share one chain, altloc, and model selection path.
pub fn read_protein_file(
    contents: &str,
    path_hint: &str,
    selection: &ProteinSelection,
) -> Result<ProteinStructure, String> {
    if looks_like_pdb(contents) {
        let normalized = pdb_to_mmcif(contents)?;
        read_protein_atoms(&normalized, path_hint, selection)
    } else {
        read_protein_atoms(contents, path_hint, selection)
    }
}

/// Distinct label chains present on ATOM records, in file order.
///
/// Accepts the same inputs as `read_protein_file` (mmCIF or legacy PDB) so a
/// caller can discover the available chains before selecting. Alternate
/// locations and models do not multiply the listing.
pub fn protein_chains(contents: &str, _path_hint: &str) -> Result<Vec<String>, String> {
    let normalized;
    let source = if looks_like_pdb(contents) {
        normalized = pdb_to_mmcif(contents)?;
        normalized.as_str()
    } else {
        contents
    };
    let tokens = tokenize_mmcif(source)?;
    let (headers, rows) = atom_site_loop(&tokens)?;
    let c_group = headers
        .iter()
        .position(|h| h.eq_ignore_ascii_case("_atom_site.group_PDB"))
        .ok_or("missing group_PDB")?;
    let c_chain = headers
        .iter()
        .position(|h| h.eq_ignore_ascii_case("_atom_site.label_asym_id"))
        .ok_or("missing label_asym_id")?;
    let mut chains = Vec::new();
    for row in &rows {
        if row.get(c_group).is_none_or(|group| group != "ATOM") {
            continue;
        }
        let chain = row
            .get(c_chain)
            .ok_or("protein chain ID is absent")?
            .clone();
        if !chains.contains(&chain) {
            chains.push(chain);
        }
    }
    if chains.is_empty() {
        return Err("no protein ATOM chains found".into());
    }
    Ok(chains)
}

/// Read selected protein atoms from the first deposited model.
pub fn read_protein_atoms(
    contents: &str,
    path_hint: &str,
    selection: &ProteinSelection,
) -> Result<ProteinStructure, String> {
    if selection.chain_ids.is_empty() && selection.entity_ids.is_empty() {
        return Err("protein selection needs at least one chain or entity ID".into());
    }
    let tokens = tokenize_mmcif(contents)?;
    let (headers, rows) = atom_site_loop(&tokens)?;
    let col = |name: &str| headers.iter().position(|h| h.eq_ignore_ascii_case(name));
    let c_group = col("_atom_site.group_PDB").ok_or("missing group_PDB")?;
    let c_atom = col("_atom_site.label_atom_id").ok_or("missing label_atom_id")?;
    let c_comp = col("_atom_site.label_comp_id").ok_or("missing label_comp_id")?;
    let c_chain = col("_atom_site.label_asym_id").ok_or("missing label_asym_id")?;
    let c_entity = col("_atom_site.label_entity_id");
    if !selection.entity_ids.is_empty() && c_entity.is_none() {
        return Err("protein entity selection requested but label_entity_id is absent".into());
    }
    let c_model = col("_atom_site.pdbx_PDB_model_num");
    let c_x = col("_atom_site.Cartn_x").ok_or("missing Cartn_x")?;
    let c_y = col("_atom_site.Cartn_y").ok_or("missing Cartn_y")?;
    let c_z = col("_atom_site.Cartn_z").ok_or("missing Cartn_z")?;
    let c_occ = col("_atom_site.occupancy");
    let c_b = col("_atom_site.B_iso_or_equiv");
    let c_alt = col("_atom_site.label_alt_id");
    let c_seq = col("_atom_site.auth_seq_id").or_else(|| col("_atom_site.label_seq_id"));
    let c_icode = col("_atom_site.pdbx_PDB_ins_code");
    let c_element = col("_atom_site.type_symbol");
    let first_model = rows
        .iter()
        .filter(|row| row.get(c_group).is_some_and(|group| group == "ATOM"))
        .map(|row| {
            c_model
                .and_then(|index| row.get(index).cloned())
                .unwrap_or_else(|| "1".to_owned())
        })
        .next()
        .ok_or("no ATOM records")?;
    let selected_chain = |chain: &str| selection.chain_ids.iter().any(|wanted| wanted == chain);
    let selected_entity = |entity: Option<&str>| {
        entity.is_some_and(|value| selection.entity_ids.iter().any(|wanted| wanted == value))
    };
    let mut chosen: BTreeMap<AtomKey, ChosenAtom> = BTreeMap::new();
    for (row_index, row) in rows.iter().enumerate() {
        if row.get(c_group).is_none_or(|group| group != "ATOM") {
            continue;
        }
        let model = c_model
            .and_then(|index| row.get(index).cloned())
            .unwrap_or_else(|| "1".to_owned());
        if model != first_model {
            continue;
        }
        let chain = row[c_chain].clone();
        let entity = c_entity.and_then(|index| row.get(index)).cloned();
        if !selected_chain(&chain) && !selected_entity(entity.as_deref()) {
            continue;
        }
        if DNA_COMPONENTS.contains(&row[c_comp].to_ascii_uppercase().as_str()) {
            continue;
        }
        let residue_id = c_seq
            .and_then(|index| row.get(index))
            .ok_or("protein residue ID is absent")?
            .parse::<i64>()
            .map_err(|_| format!("bad protein residue ID at atom row {}", row_index + 1))?;
        let insertion_code = c_icode
            .and_then(|index| row.get(index))
            .filter(|value| !missing_id(value))
            .cloned();
        let atom_id = row[c_atom].clone();
        let altloc = c_alt
            .and_then(|index| row.get(index))
            .cloned()
            .unwrap_or_default();
        let occupancy = c_occ
            .and_then(|index| row.get(index))
            .and_then(|value| value.parse::<f64>().ok());
        let atom = ProteinAtom {
            chain_id: chain.clone(),
            entity_id: entity,
            residue_id,
            insertion_code: insertion_code.clone(),
            component_id: row[c_comp].clone(),
            atom_id: atom_id.clone(),
            element: c_element
                .and_then(|index| row.get(index))
                .filter(|value| !missing_id(value))
                .map(|value| value.to_ascii_uppercase()),
            coordinate: [
                parse_coordinate(&row[c_x], "x", row_index)?,
                parse_coordinate(&row[c_y], "y", row_index)?,
                parse_coordinate(&row[c_z], "z", row_index)?,
            ],
            occupancy,
            b_factor: c_b
                .and_then(|index| row.get(index))
                .and_then(|value| value.parse::<f64>().ok()),
        };
        let key = (chain, residue_id, insertion_code, atom_id);
        match chosen.get(&key) {
            None => {
                chosen.insert(key, (atom, altloc, row_index));
            }
            Some((current, current_alt, current_row))
                if prefer_altloc(
                    &altloc,
                    occupancy,
                    current_alt,
                    current.occupancy,
                    row_index,
                    *current_row,
                ) =>
            {
                chosen.insert(key, (atom, altloc, row_index));
            }
            _ => {}
        }
    }
    let mut atoms: Vec<ProteinAtom> = chosen.into_values().map(|(atom, _, _)| atom).collect();
    atoms.sort_by(|left, right| {
        left.chain_id
            .cmp(&right.chain_id)
            .then(left.residue_id.cmp(&right.residue_id))
            .then(left.insertion_code.cmp(&right.insertion_code))
            .then(left.atom_id.cmp(&right.atom_id))
    });
    if atoms.is_empty() {
        return Err("protein selection matched no non-DNA atoms".into());
    }
    let entry_id = path_hint
        .rsplit('/')
        .next()
        .unwrap_or(path_hint)
        .split('.')
        .next()
        .unwrap_or(path_hint)
        .to_ascii_uppercase();
    Ok(ProteinStructure {
        entry_id,
        model_id: first_model,
        atoms,
    })
}

fn atom_site_loop(tokens: &[String]) -> Result<(Vec<String>, Vec<Vec<String>>), String> {
    let mut cursor = 0;
    while cursor < tokens.len() {
        if tokens[cursor] != "loop_" {
            cursor += 1;
            continue;
        }
        cursor += 1;
        let start = cursor;
        while cursor < tokens.len() && tokens[cursor].starts_with("_atom_site.") {
            cursor += 1;
        }
        if cursor == start {
            continue;
        }
        let headers = tokens[start..cursor].to_vec();
        let mut rows = Vec::new();
        while cursor < tokens.len()
            && !tokens[cursor].starts_with("loop_")
            && !tokens[cursor].starts_with("data_")
            && !tokens[cursor].starts_with('_')
            && !tokens[cursor].starts_with('#')
        {
            let end = (cursor + headers.len()).min(tokens.len());
            if end - cursor == headers.len() {
                rows.push(tokens[cursor..end].to_vec());
            }
            cursor = end;
        }
        return Ok((headers, rows));
    }
    Err("no _atom_site loop found".into())
}

fn parse_coordinate(value: &str, axis: &str, row: usize) -> Result<f64, String> {
    let parsed = value
        .parse::<f64>()
        .map_err(|_| format!("bad protein {axis} coordinate at atom row {}", row + 1))?;
    if !parsed.is_finite() {
        return Err(format!(
            "non-finite protein {axis} coordinate at atom row {}",
            row + 1
        ));
    }
    Ok(parsed)
}

fn missing_id(value: &str) -> bool {
    value == "." || value == "?" || value.is_empty()
}

fn prefer_altloc(
    candidate_alt: &str,
    candidate_occupancy: Option<f64>,
    current_alt: &str,
    current_occupancy: Option<f64>,
    candidate_row: usize,
    current_row: usize,
) -> bool {
    let candidate_blank = missing_id(candidate_alt);
    let current_blank = missing_id(current_alt);
    if candidate_blank != current_blank {
        return candidate_blank;
    }
    let candidate_occupancy = candidate_occupancy.unwrap_or(0.0);
    let current_occupancy = current_occupancy.unwrap_or(0.0);
    if (candidate_occupancy - current_occupancy).abs() > f64::EPSILON {
        return candidate_occupancy > current_occupancy;
    }
    candidate_alt < current_alt || (candidate_alt == current_alt && candidate_row < current_row)
}

#[cfg(test)]
mod tests {
    use super::*;

    const MINI: &str = "data_X\n#\nloop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.label_entity_id\n_atom_site.pdbx_PDB_model_num\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.occupancy\n_atom_site.label_alt_id\n_atom_site.auth_seq_id\nATOM 1 N ALA P 3 1 0 0 0 1.00 . 1\nATOM 2 CA ALA P 3 1 1 0 0 0.40 B 1\nATOM 3 CA ALA P 3 1 2 0 0 0.90 A 1\nATOM 4 C ALA P 3 2 3 0 0 1.00 . 1\nATOM 5 N ALA P 3 2 0 0 0 1.00 . 1\nATOM 6 N ALA P 3 2 99 0 0 1.00 . 1\nATOM 7 C DA D 4 1 0 0 0 1.00 . 1\nATOM 8 N ALA Q 5 2 0 0 0 1.00 . 1\n#\n";

    #[test]
    fn first_model_entity_selection_and_altloc_are_deterministic() {
        let structure = read_protein_atoms(
            MINI,
            "x.cif",
            &ProteinSelection {
                entity_ids: vec!["3".into()],
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(structure.model_id, "1");
        assert_eq!(structure.atoms.len(), 2);
        let ca = structure
            .atoms
            .iter()
            .find(|atom| atom.atom_id == "CA")
            .unwrap();
        assert_eq!(ca.coordinate[0], 2.0);
        assert!(read_protein_atoms(MINI, "x.cif", &ProteinSelection::default()).is_err());
    }
}
