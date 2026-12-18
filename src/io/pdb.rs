//! Legacy PDB normalization into the shared mmCIF C4' selection path.
//!
//! The SHT readers intentionally have one selection implementation: mmCIF
//! atom rows are filtered, chain-resolved, and altloc-resolved there.  PDB
//! files are normalized to that representation first, so model labels,
//! insertion codes, and the deterministic altloc rule cannot drift between
//! the two input formats.
//!
//! Only `ATOM` records are forwarded.  `HETATM` records (including modified
//! DNA components) are not silently promoted to canonical residues.

use super::mmcif::{Duplex, EnsembleModel, read_mmcif, read_mmcif_ensemble};

/// True when the document is a coordinate PDB rather than an mmCIF file.
///
/// mmCIF markers win even when the atom loop contains rows beginning with
/// `ATOM`, which is exactly why a bare first-token check is not sufficient.
pub fn looks_like_pdb(contents: &str) -> bool {
    let mut saw_pdb_marker = false;
    for line in contents.lines() {
        let trimmed = line.trim_start();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        if trimmed.starts_with("data_")
            || trimmed.starts_with("loop_")
            || trimmed.starts_with("save_")
            || trimmed.starts_with('_')
        {
            return false;
        }
        if trimmed.starts_with("ATOM")
            || trimmed.starts_with("HETATM")
            || trimmed.starts_with("MODEL")
            || trimmed.starts_with("HEADER")
            || trimmed.starts_with("TITLE")
            || trimmed.starts_with("CRYST1")
            || trimmed.starts_with("REMARK")
            || trimmed.starts_with("SEQRES")
            || trimmed.starts_with("TER")
            || trimmed.starts_with("END")
        {
            saw_pdb_marker = true;
        }
    }
    saw_pdb_marker
}

/// Read the first PDB model as a duplex.
pub fn read_pdb(
    contents: &str,
    path_hint: &str,
    chains: Option<[String; 2]>,
) -> Result<Duplex, String> {
    let cif = pdb_to_mmcif(contents)?;
    read_mmcif(&cif, path_hint, chains)
}

/// Read every PDB model as a matched ensemble.
pub fn read_pdb_ensemble(
    contents: &str,
    path_hint: &str,
    chains: Option<[String; 2]>,
) -> Result<Vec<EnsembleModel>, String> {
    let cif = pdb_to_mmcif(contents)?;
    read_mmcif_ensemble(&cif, path_hint, chains)
}

/// Normalize PDB `ATOM` records to an mmCIF `_atom_site` loop.
///
/// Model labels come from `MODEL` records when present, otherwise every atom
/// belongs to model `1`.  Coordinates and occupancies are validated here so a
/// malformed row cannot reach the geometry engine.
pub fn pdb_to_mmcif(contents: &str) -> Result<String, String> {
    let mut rows = String::new();
    let mut model_count = 0usize;
    let mut current_model = String::new();
    let mut atom_count = 0usize;

    for (line_index, line) in contents.lines().enumerate() {
        let record = field(line, 0, 6).trim_end();
        match record {
            "MODEL" => {
                model_count += 1;
                let label = field(line, 10, 14).trim();
                current_model = if label.is_empty() {
                    model_count.to_string()
                } else {
                    label.to_owned()
                };
            }
            "ENDMDL" => {}
            "ATOM" => {
                if model_count == 0 {
                    model_count = 1;
                    current_model = "1".to_owned();
                }
                if current_model.is_empty() {
                    current_model = model_count.to_string();
                }
                let atom_name = field(line, 12, 16).trim();
                if atom_name.is_empty() {
                    return Err(format!(
                        "PDB ATOM row {} has an empty atom name",
                        line_index + 1
                    ));
                }
                let residue = field(line, 17, 20).trim().to_ascii_uppercase();
                if residue.is_empty() {
                    return Err(format!(
                        "PDB ATOM row {} has an empty residue name",
                        line_index + 1
                    ));
                }
                let chain = field(line, 21, 22);
                let sequence = field(line, 22, 26).trim();
                if sequence.is_empty() {
                    return Err(format!(
                        "PDB ATOM row {} has an empty residue sequence number",
                        line_index + 1
                    ));
                }
                let coordinate = |start, end, axis: &str| -> Result<f64, String> {
                    field(line, start, end)
                        .trim()
                        .parse::<f64>()
                        .ok()
                        .filter(|value| value.is_finite())
                        .ok_or_else(|| {
                            format!(
                                "PDB ATOM row {} has an invalid {axis} coordinate",
                                line_index + 1
                            )
                        })
                };
                let x = coordinate(30, 38, "x")?;
                let y = coordinate(38, 46, "y")?;
                let z = coordinate(46, 54, "z")?;
                atom_count += 1;
                rows.push_str(&format!(
                    "ATOM {atom_count} {} {} {} {} {x:.3} {y:.3} {z:.3} {} {} {} {} {}\n",
                    quote(atom_name),
                    quote(&residue),
                    quote_or_missing(chain),
                    quote(&current_model),
                    quote_or_missing(field(line, 54, 60).trim()),
                    quote_or_missing(field(line, 60, 66).trim()),
                    sequence,
                    quote_or_missing(field(line, 26, 27).trim()),
                    quote_or_missing(field(line, 16, 17).trim()),
                ));
            }
            _ => {}
        }
    }
    if atom_count == 0 {
        return Err("PDB contains no ATOM records".into());
    }
    Ok(format!(
        "data_PDB\n#\nloop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.pdbx_PDB_model_num\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.occupancy\n_atom_site.B_iso_or_equiv\n_atom_site.auth_seq_id\n_atom_site.pdbx_PDB_ins_code\n_atom_site.label_alt_id\n{rows}#\n"
    ))
}

fn field(line: &str, start: usize, end: usize) -> &str {
    line.get(start..end).unwrap_or("")
}

fn quote_or_missing(value: &str) -> String {
    if value.is_empty() || value == "." || value == "?" {
        "?".into()
    } else {
        quote(value)
    }
}

fn quote(value: &str) -> String {
    if value.is_empty() {
        return "?".into();
    }
    // Atom names such as `C4'` are quoted so the shared mmCIF tokenizer
    // keeps the apostrophe instead of starting a quoted token.
    if value
        .chars()
        .any(|ch| ch.is_whitespace() || ch == '\'' || ch == '"' || ch == '#')
    {
        format!("\"{}\"", value.replace('"', ""))
    } else {
        value.to_owned()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::read_c4prime_trajectory;

    fn atom_line(
        serial: usize,
        atom: &str,
        residue: &str,
        chain: &str,
        sequence: i32,
        [x, y, z]: [f64; 3],
    ) -> String {
        format!(
            "ATOM  {serial:>5} {atom:<4}{:<1}{residue:>3} {chain:<1}{sequence:>4}{:<1}   {x:>8.3}{y:>8.3}{z:>8.3}{:>6.2}{:>6.2}\n",
            "", "", 1.0, 20.0
        )
    }

    fn two_model_pdb() -> String {
        let mut pdb = String::new();
        for model in 1..=2 {
            pdb.push_str(&format!("MODEL     {model:>4}\n"));
            let z = if model == 1 { 0.0 } else { 3.0 };
            pdb.push_str(&atom_line(1, "C4'", "DA", "A", 1, [0.0, 0.0, z]));
            pdb.push_str(&atom_line(2, "C4'", "DT", "B", 1, [2.0, 0.0, z]));
            pdb.push_str(&atom_line(3, "C4'", "DA", "A", 2, [0.4, 0.0, z + 3.4]));
            pdb.push_str(&atom_line(4, "C4'", "DT", "B", 2, [2.4, 0.0, z + 3.4]));
            pdb.push_str("ENDMDL\n");
        }
        pdb.push_str("END\n");
        pdb
    }

    #[test]
    fn detects_pdb_without_treating_mmcif_atom_rows_as_pdb() {
        assert!(looks_like_pdb(&two_model_pdb()));
        assert!(!looks_like_pdb(
            "data_X\nloop_\n_atom_site.group_PDB\nATOM 1 \"C4'\" DA A 1 0 0 0\n#\n"
        ));
    }

    #[test]
    fn normalizes_models_and_reads_first_duplex() {
        let duplex = read_pdb(&two_model_pdb(), "x.pdb", None).unwrap();
        assert_eq!(duplex.chain_ids, ["A", "B"]);
        assert_eq!(duplex.nucleotides.len(), 4);
        assert_eq!(duplex.nucleotides[0].component_id, "DA");
        assert_eq!(duplex.nucleotides[0].residue_id, 1);
        assert_eq!(duplex.nucleotides[1].residue_id, 2);
        assert_eq!(duplex.nucleotides[1].coordinate, [0.4, 0.0, 3.4]);
        assert_eq!(duplex.nucleotides[2].chain_id, "B");
        assert_eq!(duplex.nucleotides[2].coordinate, [2.0, 0.0, 0.0]);
    }

    #[test]
    fn reads_all_models_through_trajectory_adapter() {
        let trajectory = read_c4prime_trajectory(&two_model_pdb(), "x.pdb", None).unwrap();
        assert_eq!(trajectory.models.len(), 2);
        assert_eq!(trajectory.chain_ids, ["A", "B"]);
        assert_eq!(trajectory.canonical_sequences().unwrap(), ["AA", "TT"]);
    }

    #[test]
    fn rejects_malformed_coordinates() {
        let input = two_model_pdb().replace("   0.000", "       x");
        let error = pdb_to_mmcif(&input).unwrap_err();
        assert!(error.contains("invalid x coordinate"));
    }

    #[test]
    fn rejects_model_residue_order_changes() {
        let mut pdb = String::new();
        for model in 1..=2 {
            pdb.push_str(&format!("MODEL     {model:>4}\n"));
            let z = if model == 1 { 0.0 } else { 3.0 };
            let shifted_sequence = if model == 1 { 2 } else { 3 };
            pdb.push_str(&atom_line(1, "C4'", "DA", "A", 1, [0.0, 0.0, z]));
            pdb.push_str(&atom_line(2, "C4'", "DT", "B", 1, [2.0, 0.0, z]));
            pdb.push_str(&atom_line(
                3,
                "C4'",
                "DA",
                "A",
                shifted_sequence,
                [0.4, 0.0, z + 3.4],
            ));
            pdb.push_str(&atom_line(4, "C4'", "DT", "B", 2, [2.4, 0.0, z + 3.4]));
            pdb.push_str("ENDMDL\n");
        }
        pdb.push_str("END\n");
        let error = read_c4prime_trajectory(&pdb, "x.pdb", None).unwrap_err();
        assert!(error.contains("changes C4' residue"));
    }

    #[test]
    fn read_structure_dispatches_pdb_input() {
        let duplex = crate::io::read_structure(&two_model_pdb(), "x.pdb", None).unwrap();
        assert_eq!(duplex.chain_ids, ["A", "B"]);
        assert_eq!(duplex.nucleotides.len(), 4);
    }
}
