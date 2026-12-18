//! Fail-closed adapter for multi-model C4' DNA trajectories.
//!
//! Coarse-grained oxDNA beads, phosphate atoms, and arbitrary backbone
//! markers are not interchangeable with C4' coordinates.  This adapter only
//! accepts the existing mmCIF C4' reader, requires at least two models, and
//! verifies that residue identity/order is invariant across models before a
//! trajectory can enter SHT.

use super::mmcif::{EnsembleModel, read_mmcif_ensemble, tokenize_mmcif};
use super::pdb::{looks_like_pdb, pdb_to_mmcif};
use std::collections::BTreeMap;

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct TrajectoryResidueKey {
    pub strand_index: usize,
    pub chain_id: String,
    pub residue_id: i64,
    pub insertion_code: Option<String>,
    /// Canonical residue/base component (for example `DA` or `DT`).
    /// Sequence identity is part of the trajectory match contract: coordinates
    /// alone cannot certify that a fixed-sequence simulation stayed fixed.
    pub component_id: String,
}

#[derive(Clone, Debug)]
pub struct C4PrimeTrajectory {
    pub entry_id: String,
    pub chain_ids: [String; 2],
    pub models: Vec<EnsembleModel>,
}

impl C4PrimeTrajectory {
    pub fn validate(&self) -> Result<(), String> {
        if self.models.len() < 2 {
            return Err("C4' trajectory requires at least two models".into());
        }
        let reference = keys(&self.models[0])?;
        if reference.is_empty() {
            return Err("first trajectory model has no C4' residues".into());
        }
        for model in &self.models[1..] {
            let current = keys(model)?;
            if current != reference {
                return Err(format!(
                    "model {} changes C4' residue identity/order; trajectory is not matched",
                    model.model
                ));
            }
        }
        Ok(())
    }

    /// Return the canonical, residue-ordered sequence for each selected
    /// strand in the first model.  This is intentionally derived from the
    /// atom-labelled component IDs, never from coordinates or residue
    /// numbers.  The two strings retain the adapter's strand ordering.
    pub fn canonical_sequences(&self) -> Result<[String; 2], String> {
        let first = self.models.first().ok_or("trajectory has no models")?;
        let mut sequences = [String::new(), String::new()];
        for nucleotide in &first.nucleotides {
            let sequence = sequences
                .get_mut(nucleotide.strand_index)
                .ok_or("trajectory contains an invalid strand index")?;
            sequence.push(canonical_base(&nucleotide.component_id)?);
        }
        if sequences.iter().any(String::is_empty) {
            return Err("trajectory has an empty selected strand".into());
        }
        Ok(sequences)
    }
}

/// Read and validate a multi-model C4' DNA trajectory. The parser rejects a
/// file that contains only phosphate/bead coordinates before any geometry is
/// run, rather than silently treating them as C4'.
pub fn read_c4prime_trajectory(
    contents: &str,
    path_hint: &str,
    chains: Option<[String; 2]>,
) -> Result<C4PrimeTrajectory, String> {
    // Normalize PDB before both the C4'-inventory gate and the ensemble
    // reader, so the two formats cannot diverge in selection semantics.
    let normalized;
    let contents = if looks_like_pdb(contents) {
        normalized = pdb_to_mmcif(contents)?;
        normalized.as_str()
    } else {
        contents
    };
    reject_non_c4prime_only(contents)?;
    let models = read_mmcif_ensemble(contents, path_hint, chains.clone())?;
    let chain_ids = chains_from_models(&models)?;
    let entry_id = path_hint
        .rsplit('/')
        .next()
        .unwrap_or(path_hint)
        .split('.')
        .next()
        .unwrap_or(path_hint)
        .to_ascii_uppercase();
    let trajectory = C4PrimeTrajectory {
        entry_id,
        chain_ids,
        models,
    };
    trajectory.validate()?;
    Ok(trajectory)
}

fn keys(model: &EnsembleModel) -> Result<Vec<TrajectoryResidueKey>, String> {
    let mut keys = model
        .nucleotides
        .iter()
        .map(|nucleotide| {
            Ok(TrajectoryResidueKey {
                strand_index: nucleotide.strand_index,
                chain_id: nucleotide.chain_id.clone(),
                residue_id: nucleotide.residue_id,
                insertion_code: nucleotide.insertion_code.clone(),
                component_id: canonical_base(&nucleotide.component_id)?.to_string(),
            })
        })
        .collect::<Result<Vec<_>, String>>()?;
    keys.sort();
    Ok(keys)
}

fn canonical_base(component: &str) -> Result<char, String> {
    match component.to_ascii_uppercase().as_str() {
        "A" | "DA" => Ok('A'),
        "C" | "DC" => Ok('C'),
        "G" | "DG" => Ok('G'),
        "T" | "DT" => Ok('T'),
        other => Err(format!(
            "unsupported DNA component {other:?}; expected A/C/G/T or DA/DC/DG/DT"
        )),
    }
}

fn chains_from_models(models: &[EnsembleModel]) -> Result<[String; 2], String> {
    let first = models.first().ok_or("trajectory has no models")?;
    let mut chains = BTreeMap::new();
    for nucleotide in &first.nucleotides {
        chains.insert(nucleotide.strand_index, nucleotide.chain_id.clone());
    }
    if chains.len() != 2 || !chains.contains_key(&0) || !chains.contains_key(&1) {
        return Err("trajectory must contain exactly two selected DNA chains".into());
    }
    Ok([chains[&0].clone(), chains[&1].clone()])
}

fn reject_non_c4prime_only(contents: &str) -> Result<(), String> {
    let tokens = tokenize_mmcif(contents)?;
    let mut model_inventory: BTreeMap<String, (usize, usize)> = BTreeMap::new();
    let mut cursor = 0;
    while cursor < tokens.len() {
        if tokens[cursor] != "loop_" {
            cursor += 1;
            continue;
        }
        cursor += 1;
        let header_start = cursor;
        while cursor < tokens.len() && tokens[cursor].starts_with("_atom_site.") {
            cursor += 1;
        }
        if cursor == header_start {
            continue;
        }
        let headers = &tokens[header_start..cursor];
        let Some(group_column) = headers.iter().position(|h| h == "_atom_site.group_PDB") else {
            continue;
        };
        let Some(atom_column) = headers.iter().position(|h| h == "_atom_site.label_atom_id") else {
            continue;
        };
        let model_column = headers
            .iter()
            .position(|h| h == "_atom_site.pdbx_PDB_model_num");
        while cursor < tokens.len()
            && !tokens[cursor].starts_with("loop_")
            && !tokens[cursor].starts_with("data_")
            && !tokens[cursor].starts_with('_')
            && !tokens[cursor].starts_with('#')
        {
            let end = (cursor + headers.len()).min(tokens.len());
            let row = &tokens[cursor..end];
            if row.len() == headers.len() && row[group_column] == "ATOM" {
                let model = model_column
                    .map(|index| row[index].clone())
                    .unwrap_or_else(|| "1".into());
                let inventory = model_inventory.entry(model).or_insert((0, 0));
                // The tokenizer already removes mmCIF quote delimiters. Do
                // not trim apostrophes: C4' contains one by definition.
                if row[atom_column] == "C4'" {
                    inventory.0 += 1;
                }
                if matches!(
                    row[atom_column].as_str(),
                    "P" | "OP1" | "OP2" | "BB" | "C1'" | "C3'"
                ) {
                    inventory.1 += 1;
                }
            }
            cursor = end.max(cursor + 1);
        }
    }
    if model_inventory.is_empty() {
        return Err("trajectory contains no ATOM model records".into());
    }
    for (model, (c4prime, other_backbone)) in &model_inventory {
        if *c4prime == 0 {
            if *other_backbone > 0 {
                return Err(format!(
                    "model {model} has phosphate/bead/backbone markers but no C4' atoms; refusing coordinate substitution"
                ));
            }
            return Err(format!("model {model} contains no C4' atoms"));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    const TWO_MODELS: &str = "data_X\n#\nloop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.pdbx_PDB_model_num\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.auth_seq_id\nATOM 1 \"C4'\" DA A 1 0 0 0 1\nATOM 2 \"C4'\" DT B 1 0 1 0 1\nATOM 3 \"C4'\" DA A 1 0 0 3 2\nATOM 4 \"C4'\" DT B 1 0 1 3 2\nATOM 5 \"C4'\" DA A 2 0.1 0 0 1\nATOM 6 \"C4'\" DT B 2 0 1.1 0 1\nATOM 7 \"C4'\" DA A 2 0.1 0 3 2\nATOM 8 \"C4'\" DT B 2 0 1.1 3 2\n#\n";

    #[test]
    fn accepts_two_matched_c4prime_models() {
        let trajectory = read_c4prime_trajectory(TWO_MODELS, "x.cif", None).unwrap();
        assert_eq!(trajectory.models.len(), 2);
        assert_eq!(trajectory.chain_ids, ["A", "B"]);
        assert_eq!(trajectory.canonical_sequences().unwrap(), ["AA", "TT"]);
    }

    #[test]
    fn rejects_phosphate_only_coordinates() {
        let input = TWO_MODELS.replace("C4'", "P");
        let error = read_c4prime_trajectory(&input, "x.cif", None).unwrap_err();
        assert!(error.contains("no C4'") || error.contains("phosphate"));
    }

    #[test]
    fn rejects_residue_order_changes() {
        let input = TWO_MODELS.replace("A 2 0.1 0 0 1", "A 2 0.1 0 0 3");
        let error = read_c4prime_trajectory(&input, "x.cif", None).unwrap_err();
        assert!(error.contains("changes C4' residue"));
    }

    #[test]
    fn rejects_base_identity_changes() {
        let input = TWO_MODELS.replace("\"C4'\" DA A 2", "\"C4'\" DG A 2");
        let error = read_c4prime_trajectory(&input, "x.cif", None).unwrap_err();
        assert!(error.contains("changes C4' residue"));
    }

    #[test]
    fn accepts_equivalent_da_and_a_component_labels() {
        let input = TWO_MODELS.replace("\"C4'\" DA A 2", "\"C4'\" A A 2");
        let trajectory = read_c4prime_trajectory(&input, "x.cif", None).unwrap();
        assert_eq!(trajectory.canonical_sequences().unwrap()[0], "AA");
    }

    #[test]
    fn rejects_noncanonical_dna_components_before_sequence_join() {
        let input = TWO_MODELS.replace("\"C4'\" DA A 1", "\"C4'\" DI A 1");
        let error = read_c4prime_trajectory(&input, "x.cif", None).unwrap_err();
        assert!(error.contains("unsupported DNA component"));
    }

    #[test]
    fn rejects_a_model_that_switches_to_beads() {
        let input = TWO_MODELS
            .replace("\"C4'\" DA A 2", "\"P\" DA A 2")
            .replace("\"C4'\" DT B 2", "\"P\" DT B 2");
        let error = read_c4prime_trajectory(&input, "x.cif", None).unwrap_err();
        assert!(error.contains("model 2") && error.contains("no C4'"));
    }
}
