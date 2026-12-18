//! Group identical pairs of ordered residue component IDs, without emitting sequences.
//! Evaluate complementarity only when both observed chains have equal length and are canonical.
use shtdna::io::read_structure;
use std::{collections::BTreeMap, fs, io::BufRead};

fn main() {
    let mut groups = BTreeMap::new();
    println!("entry_id,group,comparison,forward_matches,reverse_matches,length,numbering_jump");
    for line in std::io::stdin().lock().lines() {
        let id = line.unwrap();
        let path = format!("../PDB/dataset/hard_dataset/structures/{id}.cif");
        let duplex = read_structure(&fs::read_to_string(&path).unwrap(), &path, None).unwrap();
        let mut names = [Vec::new(), Vec::new()];
        let mut numbers = [Vec::new(), Vec::new()];
        for nt in duplex.nucleotides {
            numbers[nt.strand_index].push(nt.residue_id);
            names[nt.strand_index].push(nt.component_id);
        }
        let jumps = numbers
            .iter()
            .any(|x| x.windows(2).any(|w| w[1] != w[0] + 1));
        let n = names[0].len().min(names[1].len());
        let complement = |x: &String| match x.as_str() {
            "DA" => "DT",
            "DT" => "DA",
            "DC" => "DG",
            "DG" => "DC",
            _ => "",
        };
        let mut result = "excluded,,".to_owned();
        if names[0].len() == names[1].len() && names.iter().flatten().all(|x| complement(x) != "") {
            let score = |rev: bool| {
                (0..n)
                    .filter(|&i| {
                        complement(&names[0][i]) == names[1][if rev { n - 1 - i } else { i }]
                    })
                    .count()
            };
            result = format!("canonical,{},{}", score(false), score(true));
        }
        names.sort();
        let next = groups.len() + 1;
        let g = groups.entry(names).or_insert(next);
        println!("{id},{g},{result},{n},{jumps}");
    }
}
