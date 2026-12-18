//! Export explicit DNA--protein contact descriptors for one mmCIF structure.

use shtdna::io::{ProteinSelection, read_protein_atoms, read_structure};
use shtdna::sht::protein::{ProteinFeatureSettings, dna_protein_features, features_csv};
use std::fs;

fn main() {
    if let Err(error) = run(std::env::args().skip(1).collect()) {
        eprintln!("error: {error}");
        std::process::exit(2);
    }
}

fn run(args: Vec<String>) -> Result<(), String> {
    let path = args.first().ok_or_else(usage)?;
    let dna = option(&args, "--dna")?.ok_or_else(usage)?;
    let protein_chains = option(&args, "--protein-chains")?.unwrap_or_default();
    let protein_entities = option(&args, "--protein-entities")?.unwrap_or_default();
    if protein_chains.is_empty() && protein_entities.is_empty() {
        return Err("provide --protein-chains and/or --protein-entities".into());
    }
    let dna_chains: Vec<String> = dna.split(',').map(str::to_owned).collect();
    if dna_chains.len() != 2 {
        return Err("--dna must contain exactly two comma-separated label chains".into());
    }
    let contents = fs::read_to_string(path).map_err(|error| format!("{path}: {error}"))?;
    let duplex = read_structure(
        &contents,
        path,
        Some([dna_chains[0].clone(), dna_chains[1].clone()]),
    )?;
    let atoms = read_protein_atoms(
        &contents,
        path,
        &ProteinSelection {
            chain_ids: split_option(&protein_chains),
            entity_ids: split_option(&protein_entities),
        },
    )?;
    let features = dna_protein_features(&duplex, &atoms.atoms, ProteinFeatureSettings::default())?;
    print!("{}", features_csv(&features));
    Ok(())
}

fn option(args: &[String], name: &str) -> Result<Option<String>, String> {
    if let Some(index) = args.iter().position(|arg| arg == name) {
        return args
            .get(index + 1)
            .cloned()
            .map(Some)
            .ok_or_else(|| format!("missing value after {name}"));
    }
    Ok(args
        .iter()
        .find_map(|arg| arg.strip_prefix(&format!("{name}=")).map(str::to_owned)))
}

fn split_option(value: &str) -> Vec<String> {
    value
        .split(',')
        .filter(|part| !part.is_empty())
        .map(str::to_owned)
        .collect()
}

fn usage() -> String {
    "usage: protein-features file.cif|file.pdb --dna LABEL_A,LABEL_B [--protein-chains P,Q] [--protein-entities 3,4]".into()
}
