//! Generate residue-to-SHT assignments, joined axial sequence-energy profiles,
//! and an external DNA-duplex calibration report.
//!
//! The residue-to-section correspondence is explicit and auditable. Residue
//! projected height is used as the numeric coordinate; nearest slice and
//! component IDs are retained as provenance only. No base identity is inferred
//! from C4' coordinates.

use shtdna::geom::vec3::dot;
use shtdna::io::{Nucleotide, read_structure};
use shtdna::sht::helical::{HelicalAxisChoice, HelicalProfile, HelicalSettings, analyze_helical};
use shtdna::sht::sequence::{
    GeometryResidue, NearestNeighborModel, ResidueKey, SequenceResidue, ShtResidueAssignment,
    ThermodynamicConditions,
};
use shtdna::sht::sequence::{
    JoinedEnergyProfile, SliceEnergyBranchCandidate, SliceInterpolationStatus,
};
use shtdna::sht::tube::RasterSettings;
use std::fmt::Write as FmtWrite;
use std::fs;
use std::path::{Path, PathBuf};

const DEFAULT_MANIFEST: &str = "results/sequence-sht-structures.tsv";
const DEFAULT_STRUCTURE_ROOT: &str = "../PDB/dataset/hard_dataset/structures";
const DEFAULT_BENCHMARK: &str = "results/external-dna-duplex-benchmark.csv";
const DEFAULT_OUTPUT_DIR: &str = "results";

#[derive(Clone, Debug)]
struct StructureSpec {
    entry: String,
    chains: [String; 2],
    description: String,
}

#[derive(Clone, Debug)]
struct Args {
    manifest: PathBuf,
    structure_root: PathBuf,
    benchmark: PathBuf,
    output_dir: PathBuf,
    slices: usize,
    cell_size: f64,
}

#[derive(Clone, Debug)]
struct ResidueMap {
    key: ResidueKey,
    residue_index: usize,
    residue_id: i64,
    insertion_code: Option<String>,
    component_id: String,
    base: Option<char>,
    projected_height: f64,
    slice_index: Option<usize>,
    slice_height: Option<f64>,
    slice_distance: Option<f64>,
    component_index: Option<usize>,
    component_distance: Option<f64>,
    lineage_node_id: Option<usize>,
    aggregate_status: &'static str,
    component_status: &'static str,
}

#[derive(Clone, Debug)]
struct BenchmarkRow {
    source: String,
    sequence: String,
    measured_free_energy: f64,
    measurement_sd: Option<f64>,
    source_id: Option<String>,
    temperature_k: f64,
    sodium_molar: f64,
    transition_class: String,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum NearestCandidate {
    None,
    Ambiguous,
    Unique(usize, f64),
}

fn main() {
    if let Err(error) = run() {
        eprintln!("error: {error}");
        std::process::exit(2);
    }
}

fn usage() -> String {
    "usage: sequence-sht [--manifest path] [--structure-root dir] [--benchmark csv] [--output-dir dir] [--slices N] [--cell-size A]".into()
}

fn run() -> Result<(), String> {
    let args = parse_args(std::env::args().skip(1).collect())?;
    let specs = read_manifest(&args.manifest)?;
    if specs.is_empty() {
        return Err("structure manifest has no entries".into());
    }
    fs::create_dir_all(&args.output_dir)
        .map_err(|error| format!("cannot create output directory: {error}"))?;

    let mut audit = String::from(
        "entry,chain,residue_index,residue_id,insertion_code,component_id,base,projected_height_angstrom,slice_index,slice_height_angstrom,slice_distance_angstrom,component_index,component_distance_angstrom,lineage_node_id,aggregate_status,component_status\n",
    );
    let mut joined = String::from(
        "entry,chain,level,sequence_index,key_start,key_end,height_start_angstrom,height_end_angstrom,slice_start,slice_end,lineage_start,lineage_end,status,free_energy_kcal_mol,free_energy_sd_kcal_mol,free_energy_density_kcal_mol_per_angstrom,free_energy_sd_density_kcal_mol_per_angstrom\n",
    );
    let mut slices = String::from(
        "entry,chain,level,slice_index,slice_height_angstrom,free_energy_density_kcal_mol_per_angstrom,free_energy_sd_density_kcal_mol_per_angstrom,status\n",
    );
    let mut branch_slices = String::from(
        "entry,chain,level,slice_index,slice_height_angstrom,branch_index,sequence_start,sequence_end,free_energy_density_kcal_mol_per_angstrom,free_energy_sd_density_kcal_mol_per_angstrom,status,candidate_count,sht_source_start,sht_source_end\n",
    );
    let mut summary = String::from(
        "entry,chain,level,residue_count,canonical_bases,unknown_bases,assignment_rows,assignment_component_rows,orientation,total_steps,mapped_steps,endpoint_energy_kcal_mol,mapped_energy_kcal_mol,exact_slices,interpolated_slices,out_of_range_slices,insufficient_slices,error\n",
    );
    let model = NearestNeighborModel::default();
    let structure_conditions = ThermodynamicConditions::default();

    for spec in &specs {
        let mut path = args.structure_root.join(format!("{}.cif", spec.entry));
        if !path.exists() {
            let pdb_path = args.structure_root.join(format!("{}.pdb", spec.entry));
            if pdb_path.exists() {
                path = pdb_path;
            }
        }
        let result = process_structure(
            spec,
            &path,
            &model,
            structure_conditions,
            args.slices,
            args.cell_size,
            &mut audit,
            &mut joined,
            &mut slices,
            &mut branch_slices,
            &mut summary,
        );
        if let Err(error) = result {
            eprintln!("{} failed: {error}", spec.entry);
            writeln!(
                summary,
                "{},{},,,,,,,,,,,,,,,,,{}",
                spec.entry,
                spec.chains.join("|"),
                csv_field(&error)
            )
            .expect("writing String cannot fail");
        }
    }

    write_output(
        &args.output_dir.join("sequence-sht-assignment-audit.csv"),
        &audit,
    )?;
    write_output(
        &args.output_dir.join("sequence-sht-joined-steps.csv"),
        &joined,
    )?;
    write_output(
        &args.output_dir.join("sequence-sht-slice-energy.csv"),
        &slices,
    )?;
    write_output(
        &args.output_dir.join("sequence-sht-slice-branches.csv"),
        &branch_slices,
    )?;
    write_output(&args.output_dir.join("sequence-sht-summary.csv"), &summary)?;

    let benchmark = read_benchmark(&args.benchmark)?;
    let (calibration_rows, calibration_summary) = calibrate(&model, &benchmark)?;
    write_output(
        &args.output_dir.join("sequence-energy-calibration.csv"),
        &calibration_rows,
    )?;
    write_output(
        &args
            .output_dir
            .join("sequence-energy-calibration-summary.csv"),
        &calibration_summary,
    )?;
    println!("structures\t{}", specs.len());
    println!(
        "assignment_audit\t{}",
        args.output_dir
            .join("sequence-sht-assignment-audit.csv")
            .display()
    );
    println!(
        "joined_steps\t{}",
        args.output_dir
            .join("sequence-sht-joined-steps.csv")
            .display()
    );
    println!(
        "calibration\t{}",
        args.output_dir
            .join("sequence-energy-calibration-summary.csv")
            .display()
    );
    Ok(())
}

fn parse_args(raw: Vec<String>) -> Result<Args, String> {
    let value = |name: &str, default: &str| -> Result<String, String> {
        let prefix = format!("{name}=");
        for (index, arg) in raw.iter().enumerate() {
            if let Some(value) = arg.strip_prefix(&prefix) {
                return Ok(value.to_owned());
            }
            if arg == name {
                return raw
                    .get(index + 1)
                    .cloned()
                    .ok_or_else(|| format!("missing value after {name}"));
            }
        }
        Ok(default.to_owned())
    };
    if raw.iter().any(|arg| arg == "--help" || arg == "-h") {
        return Err(usage());
    }
    let slices = value("--slices", "32")?
        .parse::<usize>()
        .map_err(|_| "--slices must be an unsigned integer".to_owned())?;
    if slices < 2 {
        return Err("--slices must be at least two".into());
    }
    let cell_size = value("--cell-size", "0.50")?
        .parse::<f64>()
        .map_err(|_| "--cell-size must be finite".to_owned())?;
    if !cell_size.is_finite() || cell_size <= 0.0 {
        return Err("--cell-size must be finite and positive".into());
    }
    Ok(Args {
        manifest: PathBuf::from(value("--manifest", DEFAULT_MANIFEST)?),
        structure_root: PathBuf::from(value("--structure-root", DEFAULT_STRUCTURE_ROOT)?),
        benchmark: PathBuf::from(value("--benchmark", DEFAULT_BENCHMARK)?),
        output_dir: PathBuf::from(value("--output-dir", DEFAULT_OUTPUT_DIR)?),
        slices,
        cell_size,
    })
}

fn read_manifest(path: &Path) -> Result<Vec<StructureSpec>, String> {
    let text = fs::read_to_string(path)
        .map_err(|error| format!("cannot read manifest {}: {error}", path.display()))?;
    let mut specs = Vec::new();
    for (line_number, line) in text.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let fields: Vec<&str> = if line.contains("\\t") {
            line.split("\\t").collect()
        } else {
            line.split('\t').collect()
        };
        if fields.len() < 3 {
            return Err(format!(
                "manifest line {} needs entry and two chains",
                line_number + 1
            ));
        }
        specs.push(StructureSpec {
            entry: fields[0].to_owned(),
            chains: [fields[1].to_owned(), fields[2].to_owned()],
            description: fields.get(3).copied().unwrap_or_default().to_owned(),
        });
    }
    Ok(specs)
}

#[allow(clippy::too_many_arguments)]
fn process_structure(
    spec: &StructureSpec,
    path: &Path,
    model: &NearestNeighborModel,
    conditions: ThermodynamicConditions,
    requested_slices: usize,
    cell_size: f64,
    audit: &mut String,
    joined_csv: &mut String,
    slices_csv: &mut String,
    branch_slices_csv: &mut String,
    summary_csv: &mut String,
) -> Result<(), String> {
    let contents = fs::read_to_string(path)
        .map_err(|error| format!("cannot read {}: {error}", path.display()))?;
    let duplex = read_structure(
        &contents,
        &path.to_string_lossy(),
        Some(spec.chains.clone()),
    )?;
    let profile = analyze_helical(
        &duplex,
        &HelicalSettings {
            requested_slices,
            axis: HelicalAxisChoice::Pca,
            raster: RasterSettings {
                cell_size,
                ..Default::default()
            },
            ..Default::default()
        },
    )?;
    let mut strands = [Vec::new(), Vec::new()];
    for nucleotide in &duplex.nucleotides {
        if nucleotide.strand_index < 2 {
            strands[nucleotide.strand_index].push(nucleotide.clone());
        }
    }
    for (strand_index, strand) in strands.iter().enumerate() {
        let chain = &spec.chains[strand_index];
        let maps = map_residues(&profile, strand);
        for map in &maps {
            write_audit_row(audit, &spec.entry, chain, map);
        }
        let sequence = maps
            .iter()
            .map(|map| match map.base {
                Some(base) => SequenceResidue::new(map.key.clone(), Some(base))
                    .expect("map base is canonical"),
                None => SequenceResidue::unknown(map.key.clone()),
            })
            .collect::<Vec<_>>();
        for level in ["aggregate", "component"] {
            let geometry = geometry_rows(&profile, &maps, level)?;
            let joined = model.join_sequence_to_geometry(&sequence, &geometry, conditions)?;
            write_joined_rows(joined_csv, &spec.entry, chain, level, &joined);
            let target_heights = profile
                .slices
                .iter()
                .map(|slice| slice.height)
                .collect::<Vec<_>>();
            let interpolated = shtdna::sht::sequence::interpolate_joined_energy(
                &joined,
                &target_heights,
                cell_size * 0.5,
            )?;
            write_slice_rows(
                slices_csv,
                &spec.entry,
                chain,
                level,
                &target_heights,
                &interpolated,
            );
            let branch_interpolated = shtdna::sht::sequence::interpolate_joined_energy_branches(
                &joined,
                &target_heights,
                cell_size * 0.5,
            )?;
            write_branch_slice_rows(
                branch_slices_csv,
                &spec.entry,
                chain,
                level,
                &target_heights,
                &profile.slices,
                &branch_interpolated,
            );
            write_summary_row(
                summary_csv,
                &spec.entry,
                chain,
                level,
                &maps,
                &joined,
                &interpolated,
            );
        }
    }
    eprintln!(
        "{}: {} ({}) slices={} nodes={}",
        spec.entry,
        spec.description,
        duplex.chain_ids.join("|"),
        profile.slices.len(),
        profile.lineage.nodes.len()
    );
    Ok(())
}

fn map_residues(profile: &HelicalProfile, strand: &[Nucleotide]) -> Vec<ResidueMap> {
    strand
        .iter()
        .enumerate()
        .map(|(residue_index, nucleotide)| {
            let key = ResidueKey::new(
                nucleotide.chain_id.clone(),
                nucleotide.residue_id,
                nucleotide.insertion_code.clone(),
            );
            let projected_height = dot(nucleotide.coordinate, profile.axis);
            let base = base_from_component(&nucleotide.component_id);
            let (slice_index, slice_height, slice_distance, aggregate_status) =
                nearest_slice(profile, projected_height);
            let (component_index, component_distance, lineage_node_id, component_status) =
                match slice_index {
                    None => (None, None, None, "no_slice"),
                    Some(index) => nearest_component(profile, index, nucleotide),
                };
            ResidueMap {
                key,
                residue_index,
                residue_id: nucleotide.residue_id,
                insertion_code: nucleotide.insertion_code.clone(),
                component_id: nucleotide.component_id.clone(),
                base,
                projected_height,
                slice_index,
                slice_height,
                slice_distance,
                component_index,
                component_distance,
                lineage_node_id,
                aggregate_status,
                component_status,
            }
        })
        .collect()
}

fn nearest_slice(
    profile: &HelicalProfile,
    height: f64,
) -> (Option<usize>, Option<f64>, Option<f64>, &'static str) {
    match nearest_unique(
        profile
            .slices
            .iter()
            .enumerate()
            .map(|(index, slice)| (index, (slice.height - height).abs())),
        1e-9,
    ) {
        NearestCandidate::None => (None, None, None, "no_slice"),
        NearestCandidate::Ambiguous => (None, None, None, "ambiguous_slice"),
        NearestCandidate::Unique(index, distance) => (
            Some(index),
            Some(profile.slices[index].height),
            Some(distance),
            "assigned",
        ),
    }
}

fn nearest_component(
    profile: &HelicalProfile,
    slice_index: usize,
    nucleotide: &Nucleotide,
) -> (Option<usize>, Option<f64>, Option<usize>, &'static str) {
    let slice = &profile.slices[slice_index];
    let x = dot(nucleotide.coordinate, profile.transverse_frame.0);
    let y = dot(nucleotide.coordinate, profile.transverse_frame.1);
    let candidates = slice
        .components
        .iter()
        .enumerate()
        .filter_map(|(index, component)| {
            component
                .centroid()
                .map(|centroid| (index, (centroid[0] - x).hypot(centroid[1] - y)))
        });
    let (component_index, distance) = match nearest_unique(candidates, 1e-9) {
        NearestCandidate::None => return (None, None, None, "no_component"),
        NearestCandidate::Ambiguous => return (None, None, None, "ambiguous_component"),
        NearestCandidate::Unique(index, distance) => (index, distance),
    };
    let matching_nodes =
        profile.lineage.nodes.iter().filter(|node| {
            node.slice_index == slice_index && node.component_index == component_index
        });
    let nodes = matching_nodes.collect::<Vec<_>>();
    if nodes.len() != 1 {
        return (
            Some(component_index),
            Some(distance),
            None,
            "missing_lineage",
        );
    }
    (
        Some(component_index),
        Some(distance),
        Some(nodes[0].id),
        "assigned",
    )
}

fn nearest_unique<I>(candidates: I, tie_tolerance: f64) -> NearestCandidate
where
    I: IntoIterator<Item = (usize, f64)>,
{
    let mut sorted = candidates.into_iter().collect::<Vec<_>>();
    sorted.sort_by(|left, right| {
        left.1
            .total_cmp(&right.1)
            .then_with(|| left.0.cmp(&right.0))
    });
    let Some(first) = sorted.first().copied() else {
        return NearestCandidate::None;
    };
    if sorted
        .get(1)
        .is_some_and(|second| (second.1 - first.1).abs() <= tie_tolerance)
    {
        NearestCandidate::Ambiguous
    } else {
        NearestCandidate::Unique(first.0, first.1)
    }
}

fn geometry_rows(
    profile: &HelicalProfile,
    maps: &[ResidueMap],
    level: &str,
) -> Result<Vec<GeometryResidue>, String> {
    let assignments = maps
        .iter()
        .filter_map(|map| {
            let (Some(slice_index), source) = (
                map.slice_index,
                if level == "component" {
                    (map.component_index, map.lineage_node_id)
                } else {
                    (None, None)
                },
            ) else {
                return None;
            };
            if level == "component" && map.component_status != "assigned" {
                return None;
            }
            Some(ShtResidueAssignment::new(
                map.key.clone(),
                slice_index,
                source.0,
                source.1,
            ))
        })
        .collect::<Vec<_>>();
    let mut rows = profile.geometry_residues_from_assignments(&assignments)?;
    let mut map_index = 0;
    for map in maps {
        if map.slice_index.is_none() || (level == "component" && map.component_status != "assigned")
        {
            continue;
        }
        rows[map_index].height = Some(map.projected_height);
        map_index += 1;
    }
    Ok(rows)
}

fn write_audit_row(output: &mut String, entry: &str, chain: &str, map: &ResidueMap) {
    writeln!(
        output,
        "{entry},{chain},{},{},{},{},{},{:.9},{},{},{},{},{},{},{},{}",
        map.residue_index,
        map.residue_id,
        csv_field(map.insertion_code.as_deref().unwrap_or("")),
        csv_field(&map.component_id),
        map.base.map(|base| base.to_string()).unwrap_or_default(),
        map.projected_height,
        map.slice_index
            .map(|value| value.to_string())
            .unwrap_or_default(),
        map.slice_height
            .map(|value| format!("{value:.9}"))
            .unwrap_or_default(),
        map.slice_distance
            .map(|value| format!("{value:.9}"))
            .unwrap_or_default(),
        map.component_index
            .map(|value| value.to_string())
            .unwrap_or_default(),
        map.component_distance
            .map(|value| format!("{value:.9}"))
            .unwrap_or_default(),
        map.lineage_node_id
            .map(|value| value.to_string())
            .unwrap_or_default(),
        map.aggregate_status,
        map.component_status,
    )
    .expect("writing String cannot fail");
}

fn write_joined_rows(
    output: &mut String,
    entry: &str,
    chain: &str,
    level: &str,
    profile: &JoinedEnergyProfile,
) {
    for step in &profile.steps {
        let key_start = csv_field(&format_key(&step.key_start));
        let key_end = csv_field(&format_key(&step.key_end));
        let status = format!("{:?}", step.status);
        writeln!(
            output,
            "{entry},{chain},{level},{},{},{},{},{},{},{},{},{},{},{},{},{},{}",
            step.sequence_index,
            key_start,
            key_end,
            option_float(step.height_start),
            option_float(step.height_end),
            option_usize(
                step.sht_source_start
                    .as_ref()
                    .map(|source| source.slice_index)
            ),
            option_usize(
                step.sht_source_end
                    .as_ref()
                    .map(|source| source.slice_index)
            ),
            option_usize(
                step.sht_source_start
                    .as_ref()
                    .and_then(|source| source.lineage_node_id)
            ),
            option_usize(
                step.sht_source_end
                    .as_ref()
                    .and_then(|source| source.lineage_node_id)
            ),
            status,
            option_float(step.free_energy_kcal_mol),
            option_float(step.free_energy_sd_kcal_mol),
            option_float(step.free_energy_density_kcal_mol_per_angstrom),
            option_float(step.free_energy_sd_density_kcal_mol_per_angstrom),
        )
        .expect("writing String cannot fail");
    }
}

fn write_slice_rows(
    output: &mut String,
    entry: &str,
    chain: &str,
    level: &str,
    heights: &[f64],
    points: &[shtdna::sht::sequence::SliceEnergyPoint],
) {
    for (index, (height, point)) in heights.iter().zip(points).enumerate() {
        writeln!(
            output,
            "{entry},{chain},{level},{index},{height:.9},{},{},{:?}",
            option_float(point.free_energy_density_kcal_mol_per_angstrom),
            option_float(point.free_energy_sd_density_kcal_mol_per_angstrom),
            point.status,
        )
        .expect("writing String cannot fail");
    }
}

fn write_branch_slice_rows(
    output: &mut String,
    entry: &str,
    chain: &str,
    level: &str,
    heights: &[f64],
    sht_slices: &[shtdna::sht::helical::HelicalSlice],
    candidates: &[Vec<SliceEnergyBranchCandidate>],
) {
    for (slice_index, slice_candidates) in candidates.iter().enumerate() {
        let candidate_count = slice_candidates.len();
        let k = sht_slices[slice_index].components.len();
        if candidate_count == 0 {
            writeln!(
                output,
                "{entry},{chain},{level},{slice_index},{:.9},,,,,,NoCandidate,0,,,{},{}",
                heights[slice_index], k, k,
            )
            .expect("writing String cannot fail");
            continue;
        }
        for candidate in slice_candidates {
            let point = &candidate.point;
            writeln!(
                output,
                "{entry},{chain},{level},{slice_index},{:.9},{},{},{},{},{},{:?},{},{},{},{},{}",
                point.height,
                candidate.branch_index,
                candidate.sequence_start,
                candidate.sequence_end,
                option_float(point.free_energy_density_kcal_mol_per_angstrom),
                option_float(point.free_energy_sd_density_kcal_mol_per_angstrom),
                point.status,
                candidate_count,
                csv_field(&format_sht_source(&candidate.sht_source_start)),
                csv_field(&format_sht_source(&candidate.sht_source_end)),
                k,
                k,
            )
            .expect("writing String cannot fail");
        }
    }
}

fn format_sht_source(source: &Option<shtdna::sht::sequence::ShtComponentRef>) -> String {
    source
        .as_ref()
        .map(|source| {
            format!(
                "slice={};component={};lineage={}",
                source.slice_index,
                source
                    .component_index
                    .map(|value| value.to_string())
                    .unwrap_or_else(|| "aggregate".to_owned()),
                source
                    .lineage_node_id
                    .map(|value| value.to_string())
                    .unwrap_or_else(|| "none".to_owned()),
            )
        })
        .unwrap_or_default()
}

#[allow(clippy::too_many_arguments)]
fn write_summary_row(
    output: &mut String,
    entry: &str,
    chain: &str,
    level: &str,
    maps: &[ResidueMap],
    joined: &JoinedEnergyProfile,
    points: &[shtdna::sht::sequence::SliceEnergyPoint],
) {
    let canonical = maps.iter().filter(|map| map.base.is_some()).count();
    let unknown = maps.len() - canonical;
    let component_rows = maps
        .iter()
        .filter(|map| map.component_status == "assigned")
        .count();
    let exact = points
        .iter()
        .filter(|point| point.status == SliceInterpolationStatus::Exact)
        .count();
    let interpolated = points
        .iter()
        .filter(|point| point.status == SliceInterpolationStatus::Interpolated)
        .count();
    let out_of_range = points
        .iter()
        .filter(|point| point.status == SliceInterpolationStatus::OutOfRange)
        .count();
    let insufficient = points
        .iter()
        .filter(|point| point.status == SliceInterpolationStatus::InsufficientCoverage)
        .count();
    writeln!(
        output,
        "{entry},{chain},{level},{},{},{},{},{},{:?},{},{},{},{},{},{},{},{},",
        maps.len(),
        canonical,
        unknown,
        maps.iter()
            .filter(|map| map.aggregate_status == "assigned")
            .count(),
        component_rows,
        joined.orientation,
        joined.steps.len(),
        joined.mapped_step_count(),
        option_float(joined.endpoint_free_energy_kcal_mol),
        option_float(Some(joined.mapped_energy_kcal_mol())),
        exact,
        interpolated,
        out_of_range,
        insufficient,
    )
    .expect("writing String cannot fail");
}

fn read_benchmark(path: &Path) -> Result<Vec<BenchmarkRow>, String> {
    let text = fs::read_to_string(path)
        .map_err(|error| format!("cannot read benchmark {}: {error}", path.display()))?;
    let mut rows = Vec::new();
    for (line_number, line) in text.lines().enumerate().skip(1) {
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let fields: Vec<&str> = line.split(',').collect();
        if fields.len() < 6 || fields.len() > 8 {
            return Err(format!(
                "benchmark line {} needs six to eight fields",
                line_number + 1
            ));
        }
        let (measurement_sd, temperature_index, sodium_index, class_index) = if fields.len() >= 7 {
            let sd = fields[3]
                .parse::<f64>()
                .map_err(|_| format!("bad measurement SD at line {}", line_number + 1))?;
            if !sd.is_finite() || sd < 0.0 {
                return Err(format!(
                    "measurement SD must be finite and non-negative at line {}",
                    line_number + 1
                ));
            }
            (Some(sd), 4, 5, 6)
        } else {
            (None, 3, 4, 5)
        };
        rows.push(BenchmarkRow {
            source: fields[0].to_owned(),
            sequence: fields[1].to_owned(),
            measured_free_energy: -fields[2]
                .parse::<f64>()
                .map_err(|_| format!("bad measured energy at line {}", line_number + 1))?,
            measurement_sd,
            source_id: fields.get(7).map(|value| (*value).to_owned()),
            temperature_k: fields[temperature_index]
                .parse::<f64>()
                .map_err(|_| format!("bad temperature at line {}", line_number + 1))?,
            sodium_molar: fields[sodium_index]
                .parse::<f64>()
                .map_err(|_| format!("bad sodium at line {}", line_number + 1))?,
            transition_class: fields[class_index].to_owned(),
        });
    }
    if rows.len() < 10 {
        return Err("benchmark has fewer than ten rows".into());
    }
    Ok(rows)
}

fn calibrate(
    model: &NearestNeighborModel,
    rows: &[BenchmarkRow],
) -> Result<(String, String), String> {
    let mut observations = Vec::new();
    for row in rows {
        let conditions = ThermodynamicConditions {
            temperature_k: row.temperature_k,
            sodium_molar: row.sodium_molar,
            ..Default::default()
        };
        let estimate = model.estimate(&row.sequence, conditions)?;
        observations.push((
            row,
            estimate.free_energy_kcal_mol,
            estimate.free_energy_sd_kcal_mol,
        ));
    }
    let mut output = String::from(
        "source,source_id,sequence,transition_class,fold,measured_free_energy_kcal_mol,measurement_sd_kcal_mol,raw_prediction_kcal_mol,raw_error_kcal_mol,parameter_sd_kcal_mol,combined_sd_kcal_mol,calibrated_prediction_kcal_mol,calibrated_error_kcal_mol\n",
    );
    let mut test_errors_raw = Vec::new();
    let mut test_errors_calibrated = Vec::new();
    let mut test_coverage = 0usize;
    let mut test_combined_coverage = 0usize;
    let mut test_combined_count = 0usize;
    let mut test_count = 0usize;
    for (index, (row, prediction, sd)) in observations.iter().enumerate() {
        let fold = index % 5;
        let train = observations
            .iter()
            .enumerate()
            .filter(|(other_index, _)| *other_index % 5 != fold)
            .map(|(_, (other_row, prediction, _))| (*prediction, other_row.measured_free_energy))
            .collect::<Vec<_>>();
        let (intercept, slope) = fit_affine(&train);
        let calibrated = intercept + slope * prediction;
        let raw_error = prediction - row.measured_free_energy;
        let calibrated_error = calibrated - row.measured_free_energy;
        if fold == index % 5 {
            test_errors_raw.push(raw_error);
            test_errors_calibrated.push(calibrated_error);
            test_count += 1;
            if raw_error.abs() <= 1.96 * sd {
                test_coverage += 1;
            }
            if let Some(measurement_sd) = row.measurement_sd {
                let combined_sd = (sd.powi(2) + measurement_sd.powi(2)).sqrt();
                if raw_error.abs() <= 1.96 * combined_sd {
                    test_combined_coverage += 1;
                }
                test_combined_count += 1;
            }
        }
        let measurement_sd = row.measurement_sd.unwrap_or(0.0);
        let combined_sd = (sd.powi(2) + measurement_sd.powi(2)).sqrt();
        writeln!(
            output,
            "{},{},{},{},{},{:.9},{},{:.9},{:.9},{:.9},{:.9},{:.9},{:.9}",
            csv_field(&row.source),
            csv_field(row.source_id.as_deref().unwrap_or_default()),
            row.sequence,
            row.transition_class,
            fold,
            row.measured_free_energy,
            option_float(row.measurement_sd),
            prediction,
            raw_error,
            sd,
            combined_sd,
            calibrated,
            calibrated_error,
        )
        .expect("writing String cannot fail");
    }
    let raw_mae = mean_abs(&test_errors_raw);
    let raw_rmse = rmse(&test_errors_raw);
    let calibrated_mae = mean_abs(&test_errors_calibrated);
    let calibrated_rmse = rmse(&test_errors_calibrated);
    let raw_bias = mean(&test_errors_raw);
    let calibrated_bias = mean(&test_errors_calibrated);
    let source = rows
        .iter()
        .map(|row| row.source.as_str())
        .collect::<std::collections::BTreeSet<_>>()
        .into_iter()
        .collect::<Vec<_>>()
        .join("+");
    let mut summary = String::from(
        "source,n,folds,n_with_measurement_sd,raw_test_bias_kcal_mol,raw_test_mae_kcal_mol,raw_test_rmse_kcal_mol,calibrated_test_bias_kcal_mol,calibrated_test_mae_kcal_mol,calibrated_test_rmse_kcal_mol,raw_parameter_interval_coverage,raw_combined_interval_coverage\n",
    );
    writeln!(
        summary,
        "{},{},{},{},{:.9},{:.9},{:.9},{:.9},{:.9},{:.9},{:.9},{}",
        source,
        observations.len(),
        5,
        test_combined_count,
        raw_bias,
        raw_mae,
        raw_rmse,
        calibrated_bias,
        calibrated_mae,
        calibrated_rmse,
        test_coverage as f64 / test_count as f64,
        if test_combined_count == 0 {
            String::new()
        } else {
            format!(
                "{:.9}",
                test_combined_coverage as f64 / test_combined_count as f64
            )
        },
    )
    .expect("writing String cannot fail");
    Ok((output, summary))
}

fn fit_affine(points: &[(f64, f64)]) -> (f64, f64) {
    if points.is_empty() {
        return (0.0, 1.0);
    }
    let x_mean = points.iter().map(|point| point.0).sum::<f64>() / points.len() as f64;
    let y_mean = points.iter().map(|point| point.1).sum::<f64>() / points.len() as f64;
    let denominator = points
        .iter()
        .map(|point| (point.0 - x_mean).powi(2))
        .sum::<f64>();
    if denominator <= f64::EPSILON {
        return (y_mean - x_mean, 1.0);
    }
    let numerator = points
        .iter()
        .map(|point| (point.0 - x_mean) * (point.1 - y_mean))
        .sum::<f64>();
    let slope = numerator / denominator;
    (y_mean - slope * x_mean, slope)
}

fn base_from_component(component: &str) -> Option<char> {
    match component.to_ascii_uppercase().as_str() {
        "A" | "DA" => Some('A'),
        "C" | "DC" => Some('C'),
        "G" | "DG" => Some('G'),
        "T" | "DT" => Some('T'),
        _ => None,
    }
}

fn format_key(key: &ResidueKey) -> String {
    format!(
        "{}:{}{}",
        key.chain_id,
        key.residue_id,
        key.insertion_code.as_deref().unwrap_or("")
    )
}

fn option_float(value: Option<f64>) -> String {
    value.map(|value| format!("{value:.9}")).unwrap_or_default()
}

fn option_usize(value: Option<usize>) -> String {
    value.map(|value| value.to_string()).unwrap_or_default()
}

fn csv_field(value: &str) -> String {
    if value.contains(',') || value.contains('"') {
        format!("\"{}\"", value.replace('"', "\"\""))
    } else {
        value.to_owned()
    }
}

fn mean(values: &[f64]) -> f64 {
    if values.is_empty() {
        0.0
    } else {
        values.iter().sum::<f64>() / values.len() as f64
    }
}

fn mean_abs(values: &[f64]) -> f64 {
    mean(&values.iter().map(|value| value.abs()).collect::<Vec<_>>())
}

fn rmse(values: &[f64]) -> f64 {
    mean(&values.iter().map(|value| value.powi(2)).collect::<Vec<_>>()).sqrt()
}

fn write_output(path: &Path, contents: &str) -> Result<(), String> {
    fs::write(path, contents).map_err(|error| format!("cannot write {}: {error}", path.display()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nearest_ties_are_not_silently_resolved() {
        assert_eq!(
            nearest_unique([(0, 1.0), (1, 1.0)], 1e-9),
            NearestCandidate::Ambiguous
        );
        assert_eq!(
            nearest_unique([(0, 1.0), (1, 1.1)], 1e-9),
            NearestCandidate::Unique(0, 1.0)
        );
    }

    #[test]
    fn only_canonical_deoxynucleotide_components_become_bases() {
        assert_eq!(base_from_component("DA"), Some('A'));
        assert_eq!(base_from_component("DG"), Some('G'));
        assert_eq!(base_from_component("UNK"), None);
    }
}
