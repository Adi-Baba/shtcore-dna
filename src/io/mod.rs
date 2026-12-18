//! Structure input: coordinate readers producing duplexes.

pub mod dssp;
pub use dssp::{SsClass, SsRange, read_pdbe_labels};
pub mod mmcif;
pub mod pdb;
pub mod protein;
pub mod trajectory;

pub use mmcif::{Duplex, EnsembleModel, Nucleotide, read_mmcif, read_mmcif_ensemble};
pub use pdb::{read_pdb, read_pdb_ensemble};
pub use protein::{
    ProteinAtom, ProteinSelection, ProteinStructure, protein_chains, read_protein_atoms,
    read_protein_file,
};
pub use trajectory::{C4PrimeTrajectory, TrajectoryResidueKey, read_c4prime_trajectory};

/// Read a duplex from either an mmCIF document or a legacy PDB file.
///
/// PDB input is normalized to an equivalent `_atom_site` loop first, so both
/// formats share one chain, altloc, model, and C4' selection path.
pub fn read_structure(
    contents: &str,
    path_hint: &str,
    chains: Option<[String; 2]>,
) -> Result<Duplex, String> {
    if pdb::looks_like_pdb(contents) {
        pdb::read_pdb(contents, path_hint, chains)
    } else {
        mmcif::read_mmcif(contents, path_hint, chains)
    }
}
