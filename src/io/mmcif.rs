/// Minimal mmCIF/PDB C4' duplex reader.
///
/// Contract: first model in file order, deterministic altloc
/// (blank preferred, else highest occupancy, lexicographic then row
/// ties), exactly two DNA chains unless explicit IDs given.
/// Canonical DNA components only for chain discovery; coordinates of
/// modified residues on selected chains are kept (geometry preserved,
/// sequence stats must filter separately).
use crate::geom::vec3::V3;

const DNA_COMPONENTS: &[&str] = &["A", "C", "G", "T", "DA", "DC", "DG", "DT", "DI", "DU"];

#[derive(Clone, Debug)]
pub struct Nucleotide {
    pub chain_id: String,
    pub strand_index: usize,
    pub residue_id: i64,
    pub insertion_code: Option<String>,
    pub component_id: String,
    pub coordinate: V3,
    pub b_factor: Option<f64>,
}

#[derive(Clone, Debug)]
pub struct Duplex {
    pub entry_id: String,
    pub chain_ids: [String; 2],
    pub nucleotides: Vec<Nucleotide>,
}

fn is_dna(component: &str) -> bool {
    DNA_COMPONENTS.contains(&component)
}

/// Entity IDs the file declares as deoxyribonucleotide polymers.
/// Returns whether ANY `_entity_poly` loop exists (gating strict
/// enforcement) plus the DNA entity set.
fn dna_polymer_entities(tokens: &[String]) -> (bool, std::collections::BTreeSet<String>) {
    let mut found_loop = false;
    let mut dna = std::collections::BTreeSet::new();
    let mut cursor = 0;
    while cursor < tokens.len() {
        if tokens[cursor] != "loop_" {
            cursor += 1;
            continue;
        }
        cursor += 1;
        let start = cursor;
        while cursor < tokens.len() && tokens[cursor].starts_with("_entity_poly.") {
            cursor += 1;
        }
        if cursor == start || tokens[start] != "_entity_poly.entity_id" {
            continue;
        }
        found_loop = true;
        let headers = &tokens[start..cursor];
        let id_pos = headers.iter().position(|h| h == "_entity_poly.entity_id");
        let type_pos = headers.iter().position(|h| h == "_entity_poly.type");
        let (Some(id_pos), Some(type_pos)) = (id_pos, type_pos) else {
            continue;
        };
        while cursor < tokens.len()
            && !tokens[cursor].starts_with("loop_")
            && !tokens[cursor].starts_with("data_")
            && !tokens[cursor].starts_with("save_")
            && !tokens[cursor].starts_with('_')
            && !tokens[cursor].starts_with('#')
        {
            let end = (cursor + headers.len()).min(tokens.len());
            let row = &tokens[cursor..end];
            if row.len() == headers.len()
                && row
                    .get(type_pos)
                    .is_some_and(|kind| kind.to_ascii_lowercase().contains("deoxyribonucleotide"))
                && let Some(entity_id) = row.get(id_pos)
            {
                dna.insert(entity_id.clone());
            }
            cursor = end.max(cursor + 1);
        }
    }
    (found_loop, dna)
}

/// Whether any `_entity_poly.type` value declares a polypeptide.
///
/// The protein label in `docs/kink-lineage-study.md` is defined by this
/// file-level declaration, not by atom presence or a manual judgement.
/// Both loop form (`loop_` + `_entity_poly.type` column) and direct
/// key/value form are accepted. Unparseable input is an error, so a
/// malformed file cannot silently be labelled DNA-only.
pub fn declares_polypeptide(contents: &str) -> Result<bool, String> {
    let tokens = tokenize_mmcif(contents)?;
    let mut cursor = 0;
    while cursor < tokens.len() {
        if tokens[cursor].eq_ignore_ascii_case("_entity_poly.type")
            && let Some(value) = tokens.get(cursor + 1)
        {
            let control = value == "loop_"
                || value.starts_with('_')
                || value.starts_with('#')
                || value.starts_with("data_")
                || value.starts_with("save_");
            if !control && value.to_ascii_lowercase().contains("polypeptide") {
                return Ok(true);
            }
        }
        if tokens[cursor] != "loop_" {
            cursor += 1;
            continue;
        }
        cursor += 1;
        let start = cursor;
        while cursor < tokens.len() && tokens[cursor].starts_with("_entity_poly.") {
            cursor += 1;
        }
        if cursor == start {
            continue;
        }
        let headers = &tokens[start..cursor];
        let Some(type_pos) = headers
            .iter()
            .position(|header| header.eq_ignore_ascii_case("_entity_poly.type"))
        else {
            continue;
        };
        while cursor < tokens.len() && !is_loop_terminator(&tokens[cursor]) {
            if tokens.len() - cursor < headers.len() {
                break;
            }
            if tokens[cursor + type_pos]
                .to_ascii_lowercase()
                .contains("polypeptide")
            {
                return Ok(true);
            }
            cursor += headers.len();
        }
    }
    Ok(false)
}

#[derive(Clone, Debug)]
struct AtomSiteTable {
    headers: Vec<String>,
    rows: Vec<Vec<String>>,
}

fn is_loop_terminator(token: &str) -> bool {
    token == "loop_"
        || token.starts_with("data_")
        || token.starts_with("save_")
        || token.starts_with('_')
        || token.starts_with('#')
}

/// Return one cell after the table parser has validated row widths.
/// The `get` fallback keeps this helper panic-free even if a future
/// caller constructs an `AtomSiteTable` by hand.
fn cell(row: &[String], index: usize) -> &str {
    row.get(index).map(String::as_str).unwrap_or("")
}

fn remap_atom_site_row(
    row: &[String],
    from: &[String],
    to: &[String],
    loop_index: usize,
) -> Result<Vec<String>, String> {
    let mut out = Vec::with_capacity(to.len());
    for name in to {
        let index = from
            .iter()
            .position(|header| header.eq_ignore_ascii_case(name))
            .ok_or_else(|| format!("_atom_site loop {loop_index} is missing column {name:?}"))?;
        out.push(
            row.get(index)
                .cloned()
                .ok_or_else(|| format!("_atom_site loop {loop_index} row is too short"))?,
        );
    }
    Ok(out)
}

/// Read every `_atom_site` loop in file order. Loops with the same
/// column set are merged; column order may differ because rows are
/// remapped onto the first loop's header order. A truncated row is a
/// hard error: silently slicing a short row would later panic on
/// `row[column]`.
fn parse_atom_site_table(tokens: &[String]) -> Result<AtomSiteTable, String> {
    let mut base_headers: Option<Vec<String>> = None;
    let mut base_rows: Vec<Vec<String>> = Vec::new();
    let mut loop_index = 0usize;
    let mut cursor = 0usize;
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
        loop_index += 1;
        let headers = tokens[start..cursor].to_vec();
        let mut rows: Vec<Vec<String>> = Vec::new();
        while cursor < tokens.len() && !is_loop_terminator(&tokens[cursor]) {
            let remaining = tokens.len() - cursor;
            if remaining < headers.len() {
                return Err(format!(
                    "truncated _atom_site loop {loop_index} row starting at token {cursor}: expected {} columns, found {remaining}",
                    headers.len()
                ));
            }
            if let Some(short) = tokens[cursor..cursor + headers.len()]
                .iter()
                .position(|token| is_loop_terminator(token))
            {
                return Err(format!(
                    "truncated _atom_site loop {loop_index} row starting at token {cursor}: expected {} columns, found {short}",
                    headers.len()
                ));
            }
            rows.push(tokens[cursor..cursor + headers.len()].to_vec());
            cursor += headers.len();
        }
        match &base_headers {
            None => {
                base_headers = Some(headers);
                base_rows = rows;
            }
            Some(base) => {
                if base.len() != headers.len() {
                    return Err(format!(
                        "_atom_site loop {loop_index} has {} columns; first loop has {}. Multiple loops with different column sets are not mergeable",
                        headers.len(),
                        base.len()
                    ));
                }
                for row in rows {
                    base_rows.push(remap_atom_site_row(&row, &headers, base, loop_index)?);
                }
            }
        }
    }
    let headers = base_headers.ok_or("no _atom_site loop found")?;
    Ok(AtomSiteTable {
        headers,
        rows: base_rows,
    })
}

/// Parse a minimal mmCIF subset. Handles quoted tokens (`"C4'"`) and
/// `.`/`?` missing values.
pub fn read_mmcif(
    contents: &str,
    path_hint: &str,
    chains: Option<[String; 2]>,
) -> Result<Duplex, String> {
    let tokens = tokenize_mmcif(contents)?;
    let entry_id = path_hint
        .rsplit('/')
        .next()
        .unwrap_or(path_hint)
        .split('.')
        .next()
        .unwrap_or(path_hint)
        .to_ascii_uppercase();
    let table = parse_atom_site_table(&tokens)?;
    let headers = &table.headers;
    let rows = &table.rows;
    let col = |name: &str| headers.iter().position(|h| h.eq_ignore_ascii_case(name));
    let c_group = col("_atom_site.group_PDB").ok_or("missing group_PDB")?;
    let c_atom = col("_atom_site.label_atom_id").ok_or("missing label_atom_id")?;
    let c_comp = col("_atom_site.label_comp_id").ok_or("missing label_comp_id")?;
    let c_chain = col("_atom_site.label_asym_id").ok_or("missing label_asym_id")?;
    let c_auth_chain = col("_atom_site.auth_asym_id");
    let c_model = col("_atom_site.pdbx_PDB_model_num");
    let c_x = col("_atom_site.Cartn_x").ok_or("missing Cartn_x")?;
    let c_y = col("_atom_site.Cartn_y").ok_or("missing Cartn_y")?;
    let c_z = col("_atom_site.Cartn_z").ok_or("missing Cartn_z")?;
    let c_occ = col("_atom_site.occupancy");
    let c_b = col("_atom_site.B_iso_or_equiv");
    let c_alt = col("_atom_site.label_alt_id");
    let c_seq = col("_atom_site.auth_seq_id").or_else(|| col("_atom_site.label_seq_id"));
    let c_icode = col("_atom_site.pdbx_PDB_ins_code");

    // Polymer-entity membership, mirroring legacy semantics: a chain
    // counts as DNA when the file declares its entity a
    // deoxyribonucleotide polymer AND the atom carries a canonical
    // DNA component. Files without any _entity_poly loop (e.g.
    // writer-generated fixtures) fall back to component-only
    // discovery. There is deliberately NO residue-count minimum:
    // legacy accepts single-nucleotide chains (1I8M, 1O55, ...).
    let c_entity = col("_atom_site.label_entity_id");
    let (has_entity_loop, dna_entities) = dna_polymer_entities(&tokens);
    let entity_qualifies = |row: &[String]| -> bool {
        if !has_entity_loop {
            return true;
        }
        c_entity.is_some_and(|i| {
            row.get(i)
                .is_some_and(|entity| dna_entities.contains(entity))
        })
    };
    // `label_asym_id` is the canonical internal identity. Curated PDB
    // manifests commonly use `auth_asym_id` instead (for example an
    // author chain C may be label chain A), so collect a one-to-many
    // alias map while discovering actual DNA chains. An ambiguous author
    // alias is rejected later rather than selecting a crystal copy by
    // accident.
    let mut dna_chains: std::collections::BTreeSet<String> = Default::default();
    let mut auth_aliases: std::collections::BTreeMap<String, std::collections::BTreeSet<String>> =
        Default::default();
    // Discover the first model and the DNA chains in one pass. The
    // earlier separate "first model" loop only assigned a variable and
    // never filtered anything, so it was dead code.
    let mut first_model: Option<String> = None;
    {
        for row in rows {
            if cell(row, c_group) != "ATOM" {
                continue;
            }
            let model = c_model
                .map(|i| cell(row, i).to_owned())
                .unwrap_or_else(|| "1".into());
            match &first_model {
                None => first_model = Some(model.clone()),
                Some(current) if current != &model => continue,
                _ => {}
            }
            if cell(row, c_atom) != "C4'" || !is_dna(&cell(row, c_comp).to_ascii_uppercase()) {
                continue;
            }
            if !entity_qualifies(row) {
                continue;
            }
            let label_chain = cell(row, c_chain).to_owned();
            dna_chains.insert(label_chain.clone());
            if let Some(auth_column) = c_auth_chain {
                let auth_chain = cell(row, auth_column);
                if !missing_id(auth_chain) {
                    auth_aliases
                        .entry(auth_chain.to_owned())
                        .or_default()
                        .insert(label_chain);
                }
            }
        }
    }
    let first_model = first_model.ok_or("no ATOM records")?;
    let chain_ids = resolve_chain_pair(chains, dna_chains, auth_aliases)?;
    let cols = Cols {
        group: c_group,
        atom: c_atom,
        comp: c_comp,
        chain: c_chain,
        model: c_model,
        x: c_x,
        y: c_y,
        z: c_z,
        occ: c_occ,
        b: c_b,
        alt: c_alt,
        seq: c_seq,
        icode: c_icode,
    };
    let nucleotides = select_model_nucleotides(rows, &cols, &first_model, &chain_ids)?;
    Ok(Duplex {
        entry_id,
        chain_ids,
        nucleotides,
    })
}

fn missing_id(value: &str) -> bool {
    value.is_empty() || value == "." || value == "?"
}

/// Resolve externally supplied author or label chain IDs to the unique
/// canonical `label_asym_id` pair used by downstream atom selection.
fn resolve_chain_pair(
    requested: Option<[String; 2]>,
    label_chains: std::collections::BTreeSet<String>,
    auth_aliases: std::collections::BTreeMap<String, std::collections::BTreeSet<String>>,
) -> Result<[String; 2], String> {
    match requested {
        None => {
            if label_chains.len() != 2 {
                return Err(format!(
                    "automatic selection requires exactly two DNA chains; found {}",
                    label_chains.len()
                ));
            }
            let mut ids = label_chains.into_iter();
            Ok([
                ids.next().expect("checked exact chain count"),
                ids.next().expect("checked exact chain count"),
            ])
        }
        Some(requested) => {
            // Resolve pair as a whole. If both IDs are canonical labels,
            // preserve that explicit label request even when one label is
            // also used as another chain's author alias. Otherwise prefer
            // unique author aliases; this handles common pairs such as
            // author B,D mapping to labels A,B.
            let exact_label_pair = requested.iter().all(|id| label_chains.contains(id));
            let resolve = |requested_id: &String| -> Result<String, String> {
                if exact_label_pair {
                    return Ok(requested_id.clone());
                }
                if let Some(labels) = auth_aliases.get(requested_id) {
                    if labels.len() != 1 {
                        return Err(format!(
                            "author chain {requested_id:?} maps to {} DNA label chains; pass explicit label_asym_id values instead",
                            labels.len()
                        ));
                    }
                    return Ok(labels.iter().next().expect("checked unique alias").clone());
                }
                if label_chains.contains(requested_id) {
                    return Ok(requested_id.clone());
                }
                Err(format!(
                    "chain {requested_id:?} is not a DNA label_asym_id or auth_asym_id in first model"
                ))
            };
            let resolved = [resolve(&requested[0])?, resolve(&requested[1])?];
            if resolved[0] == resolved[1] {
                return Err("selected chain IDs resolve to the same DNA chain".into());
            }
            Ok(resolved)
        }
    }
}

/// One deposited model of a duplex: model label plus its selected
/// C4' nucleotides. Cross-model residue matching is the caller's job,
/// keyed on `(strand_index, residue_id, insertion_code)`.
#[derive(Clone, Debug)]
pub struct EnsembleModel {
    pub model: String,
    pub nucleotides: Vec<Nucleotide>,
}

/// All-model C4' selection. Chain discovery runs on the FIRST model
/// exactly like [`read_mmcif`]; every model (including the first) is
/// then selected with the same chains and altloc rule. Models with
/// no selected C4' atoms are skipped, not fatal.
pub fn read_mmcif_ensemble(
    contents: &str,
    path_hint: &str,
    chains: Option<[String; 2]>,
) -> Result<Vec<EnsembleModel>, String> {
    let tokens = tokenize_mmcif(contents)?;
    let entry_id = path_hint
        .rsplit('/')
        .next()
        .unwrap_or(path_hint)
        .split('.')
        .next()
        .unwrap_or(path_hint)
        .to_ascii_uppercase();
    let _ = entry_id;
    let table = parse_atom_site_table(&tokens)?;
    let headers = &table.headers;
    let rows = &table.rows;
    let col = |name: &str| headers.iter().position(|h| h.eq_ignore_ascii_case(name));
    let c_group = col("_atom_site.group_PDB").ok_or("missing group_PDB")?;
    let c_model = col("_atom_site.pdbx_PDB_model_num");
    // Discovery on the first model, identical rules to read_mmcif.
    let mut model_order: Vec<String> = Vec::new();
    for row in rows {
        if cell(row, c_group) != "ATOM" {
            continue;
        }
        let model = c_model
            .map(|i| cell(row, i).to_owned())
            .unwrap_or_else(|| "1".into());
        if !model_order.contains(&model) {
            model_order.push(model);
        }
    }
    if model_order.is_empty() {
        return Err("no ATOM records".into());
    }
    // Reuse the single-model path for discovery to guarantee
    // identical chain semantics.
    let first = read_mmcif(contents, path_hint, chains.clone())?;
    let cols = Cols::from_headers(headers)?;
    let mut out = Vec::new();
    for model in model_order {
        match select_model_nucleotides(rows, &cols, &model, &first.chain_ids) {
            Ok(nucleotides) if !nucleotides.is_empty() => {
                out.push(EnsembleModel { model, nucleotides });
            }
            _ => continue,
        }
    }
    if out.is_empty() {
        return Err("no model yielded C4' atoms for selected chains".into());
    }
    Ok(out)
}

#[derive(Clone, Copy)]
struct Cols {
    group: usize,
    atom: usize,
    comp: usize,
    chain: usize,
    model: Option<usize>,
    x: usize,
    y: usize,
    z: usize,
    occ: Option<usize>,
    b: Option<usize>,
    alt: Option<usize>,
    seq: Option<usize>,
    icode: Option<usize>,
}

impl Cols {
    fn from_headers(headers: &[String]) -> Result<Self, String> {
        let col = |name: &str| headers.iter().position(|h| h.eq_ignore_ascii_case(name));
        Ok(Self {
            group: col("_atom_site.group_PDB").ok_or("missing group_PDB")?,
            atom: col("_atom_site.label_atom_id").ok_or("missing label_atom_id")?,
            comp: col("_atom_site.label_comp_id").ok_or("missing label_comp_id")?,
            chain: col("_atom_site.label_asym_id").ok_or("missing label_asym_id")?,
            model: col("_atom_site.pdbx_PDB_model_num"),
            x: col("_atom_site.Cartn_x").ok_or("missing Cartn_x")?,
            y: col("_atom_site.Cartn_y").ok_or("missing Cartn_y")?,
            z: col("_atom_site.Cartn_z").ok_or("missing Cartn_z")?,
            occ: col("_atom_site.occupancy"),
            b: col("_atom_site.B_iso_or_equiv"),
            alt: col("_atom_site.label_alt_id"),
            seq: col("_atom_site.auth_seq_id").or_else(|| col("_atom_site.label_seq_id")),
            icode: col("_atom_site.pdbx_PDB_ins_code"),
        })
    }
}

/// Shared per-model selection core: highest-occupancy altloc with
/// blank preference, deterministic ties. Used by both the
/// single-model reader and the ensemble reader so their atom sets
/// cannot drift apart.
fn select_model_nucleotides(
    rows: &[Vec<String>],
    cols: &Cols,
    model: &str,
    chain_ids: &[String; 2],
) -> Result<Vec<Nucleotide>, String> {
    type AltlocCandidate = (Vec<String>, f64, usize);
    type ResidueKey = (usize, String, String);
    let mut best: std::collections::BTreeMap<ResidueKey, AltlocCandidate> = Default::default();
    for (row_idx, row) in rows.iter().enumerate() {
        if cell(row, cols.group) != "ATOM" {
            continue;
        }
        let row_model = cols
            .model
            .map(|i| cell(row, i).to_owned())
            .unwrap_or_else(|| "1".into());
        if row_model != model {
            continue;
        }
        if cell(row, cols.atom) != "C4'" {
            continue;
        }
        let Some(strand) = chain_ids.iter().position(|c| *c == cell(row, cols.chain)) else {
            continue;
        };
        let seq = cols
            .seq
            .map(|i| cell(row, i).to_owned())
            .unwrap_or_default();
        let icode = cols
            .icode
            .map(|i| cell(row, i).to_owned())
            .unwrap_or_default();
        let key = (strand, seq, icode);
        let alt = cols
            .alt
            .map(|i| cell(row, i).to_owned())
            .unwrap_or_default();
        let occ: f64 = cols
            .occ
            .map(|i| cell(row, i).parse().unwrap_or(f64::NAN))
            .unwrap_or(f64::NAN);
        let replace = match best.get(&key) {
            None => true,
            Some((prev_row, prev_occ, _)) => {
                let prev_alt = cols
                    .alt
                    .map(|i| cell(prev_row, i).to_owned())
                    .unwrap_or_default();
                let blank = |a: &str| a == "." || a == "?" || a.is_empty();
                if blank(&alt) && !blank(&prev_alt) {
                    true
                } else if !blank(&alt) && blank(&prev_alt) {
                    false
                } else if occ.is_finite() && prev_occ.is_finite() {
                    occ > *prev_occ || (occ == *prev_occ && alt < prev_alt)
                } else {
                    alt < prev_alt
                }
            }
        };
        if replace {
            best.insert(key, (row.clone(), occ, row_idx));
        }
    }
    if best.is_empty() {
        return Err("no C4' atoms for selected chains".into());
    }
    let mut nucleotides = Vec::new();
    let mut keys: Vec<_> = best.keys().cloned().collect();
    keys.sort_by(|left, right| {
        left.0
            .cmp(&right.0)
            .then_with(|| match (left.1.parse::<i64>(), right.1.parse::<i64>()) {
                (Ok(a), Ok(b)) => a.cmp(&b).then_with(|| left.1.cmp(&right.1)),
                (Ok(_), Err(_)) => std::cmp::Ordering::Less,
                (Err(_), Ok(_)) => std::cmp::Ordering::Greater,
                (Err(_), Err(_)) => left.1.cmp(&right.1),
            })
            .then_with(|| left.2.cmp(&right.2))
    });
    for key in keys {
        let (row, _, _) = &best[&key];
        let parse = |i: usize| {
            cell(row, i)
                .parse::<f64>()
                .ok()
                .filter(|v| v.is_finite())
                .ok_or_else(|| {
                    format!(
                        "invalid coordinate at row {}",
                        row.get(1).unwrap_or(&"?".to_owned())
                    )
                })
        };
        let coordinate = [parse(cols.x)?, parse(cols.y)?, parse(cols.z)?];
        let b_factor = cols
            .b
            .and_then(|i| cell(row, i).parse::<f64>().ok())
            .filter(|v| v.is_finite() && *v >= 0.0);
        nucleotides.push(Nucleotide {
            chain_id: chain_ids[key.0].clone(),
            strand_index: key.0,
            residue_id: key.1.parse().unwrap_or(0),
            insertion_code: if key.2 == "." || key.2 == "?" || key.2.is_empty() {
                None
            } else {
                Some(key.2.clone())
            },
            component_id: cell(row, cols.comp).to_owned(),
            coordinate,
            b_factor,
        });
    }
    Ok(nucleotides)
}

pub(crate) fn tokenize_mmcif(contents: &str) -> Result<Vec<String>, String> {
    // Line-oriented tokenizer: mmCIF `;`-delimited multiline text
    // fields (e.g. entity sequences) start with `;` at a line start
    // and run to a line starting with `;`. A naive whitespace split
    // shreds them and misaligns every later loop row — this bit
    // antibody-DNA complexes like 4Z8F whose entity loop carries
    // full sequences.
    let mut tokens = Vec::new();
    let mut lines = contents.lines().peekable();
    while let Some(line) = lines.next() {
        let trimmed = line.trim_start();
        if let Some(first) = trimmed.strip_prefix(';') {
            let mut text = first.to_owned();
            for continuation in lines.by_ref() {
                if let Some(rest) = continuation.strip_prefix(';') {
                    text.push('\n');
                    text.push_str(rest);
                    break;
                }
                text.push('\n');
                text.push_str(continuation);
            }
            tokens.push(text);
            continue;
        }
        let mut chars = line.chars().peekable();
        while let Some(&c) = chars.peek() {
            if c.is_whitespace() {
                chars.next();
            } else if c == '\'' || c == '"' {
                let quote = c;
                chars.next();
                let mut token = String::new();
                for ch in chars.by_ref() {
                    if ch == quote {
                        break;
                    }
                    token.push(ch);
                }
                tokens.push(token);
            } else if c == '#' {
                break;
            } else {
                let mut token = String::new();
                while let Some(&ch) = chars.peek() {
                    if ch.is_whitespace() {
                        break;
                    }
                    token.push(ch);
                    chars.next();
                }
                tokens.push(token);
            }
        }
    }
    if tokens.is_empty() {
        return Err("empty file".into());
    }
    Ok(tokens)
}

#[cfg(test)]
mod tests {
    use super::*;

    const MINI: &str = "data_X\n#\nloop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.pdbx_PDB_model_num\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.occupancy\n_atom_site.B_iso_or_equiv\n_atom_site.auth_seq_id\nATOM 1 \"C4'\" DA A 1 1.0 0.0 0.0 1.00 20.0 1\nATOM 2 \"C4'\" DT B 1 2.0 0.0 0.0 1.00 40.0 1\nATOM 3 \"C4'\" DA A 1 1.0 0.0 3.0 1.00 22.0 2\nATOM 4 \"C4'\" DT B 1 2.0 0.0 3.0 1.00 42.0 2\n#\n";

    #[test]
    fn reads_two_chain_duplex_with_b_factors() {
        let duplex = read_mmcif(MINI, "x.cif", None).unwrap();
        assert_eq!(duplex.chain_ids, ["A", "B"]);
        assert_eq!(duplex.nucleotides.len(), 4);
        let factors: Vec<f64> = duplex
            .nucleotides
            .iter()
            .filter_map(|n| n.b_factor)
            .collect();
        assert_eq!(factors.len(), 4);
    }

    #[test]
    fn orders_numeric_residue_ids_not_lexicographic_text() {
        const OUT_OF_ORDER: &str = "data_X\n#\nloop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.pdbx_PDB_model_num\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.occupancy\n_atom_site.B_iso_or_equiv\n_atom_site.auth_seq_id\nATOM 1 \"C4'\" DA A 1 1.0 0.0 1.0 1.00 20.0 10\nATOM 2 \"C4'\" DT B 1 2.0 0.0 1.0 1.00 40.0 10\nATOM 3 \"C4'\" DA A 1 1.0 0.0 0.0 1.00 20.0 1\nATOM 4 \"C4'\" DT B 1 2.0 0.0 0.0 1.00 40.0 1\nATOM 5 \"C4'\" DA A 1 1.0 0.0 2.0 1.00 20.0 2\nATOM 6 \"C4'\" DT B 1 2.0 0.0 2.0 1.00 40.0 2\n#\n";
        let duplex = read_mmcif(OUT_OF_ORDER, "x.cif", None).unwrap();
        let ids: Vec<i64> = duplex
            .nucleotides
            .iter()
            .filter(|n| n.strand_index == 0)
            .map(|n| n.residue_id)
            .collect();
        assert_eq!(ids, [1, 2, 10]);
    }

    #[test]
    fn rejects_single_chain() {
        const ONE: &str = "data_X\n#\nloop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.pdbx_PDB_model_num\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.occupancy\n_atom_site.B_iso_or_equiv\n_atom_site.auth_seq_id\nATOM 1 \"C4'\" DA A 1 1.0 0.0 0.0 1.00 20.0 1\n#\n";
        assert!(read_mmcif(ONE, "x.cif", None).is_err());
    }

    #[test]
    fn accepts_single_nucleotide_chains_like_legacy() {
        // Legacy has no residue-count minimum: 1I8M/1O55-style
        // single-nucleotide chains still count for discovery.
        const TWO_SINGLE: &str = "data_X\n#\nloop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.pdbx_PDB_model_num\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.occupancy\n_atom_site.B_iso_or_equiv\n_atom_site.auth_seq_id\nATOM 1 \"C4'\" DA A 1 1.0 0.0 0.0 1.00 20.0 1\nATOM 2 \"C4'\" DT B 1 2.0 0.0 0.0 1.00 40.0 1\n#\n";
        let duplex = read_mmcif(TWO_SINGLE, "x.cif", None).unwrap();
        assert_eq!(duplex.chain_ids, ["A", "B"]);
    }

    #[test]
    fn semicolon_text_fields_do_not_misalign_loops() {
        // 4Z8F class: entity_poly carries multiline `;`-quoted
        // sequences. A whitespace-only split shreds them and shifts
        // every later loop row, silently dropping DNA entities.
        const SEMI: &str = "data_X\n#\nloop_\n_entity_poly.entity_id\n_entity_poly.type\n1 polypeptide(L)\n2 polydeoxyribonucleotide\n3 polydeoxyribonucleotide\n#\nloop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.label_entity_id\n_atom_site.pdbx_PDB_model_num\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.occupancy\n_atom_site.B_iso_or_equiv\n_atom_site.auth_seq_id\nATOM 1 \"C4'\" DA A 2 1 1.0 0.0 0.0 1.00 20.0 1\nATOM 2 \"C4'\" DT B 3 1 2.0 0.0 0.0 1.00 40.0 1\n#\n";
        let with_seq = SEMI.replacen(
            "3 polydeoxyribonucleotide\n",
            "3 polydeoxyribonucleotide\n;\nEVQLVESGGGLVQPGGSLRLSCAASGFTFNTYAMN\nWVRQAPGKGLEWVARI\n;\n",
            1,
        );
        let duplex = read_mmcif(&with_seq, "x.cif", None).unwrap();
        assert_eq!(duplex.chain_ids, ["A", "B"]);
    }

    #[test]
    fn explicit_author_chain_ids_resolve_to_canonical_label_ids() {
        const AUTH_IDS: &str = "data_X\n#\nloop_\n_entity_poly.entity_id\n_entity_poly.type\n1 polydeoxyribonucleotide\n#\nloop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.label_entity_id\n_atom_site.pdbx_PDB_model_num\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.occupancy\n_atom_site.B_iso_or_equiv\n_atom_site.auth_seq_id\n_atom_site.auth_asym_id\nATOM 1 \"C4'\" DA A 1 1 1.0 0.0 0.0 1.00 20.0 1 C\nATOM 2 \"C4'\" DT B 1 1 2.0 0.0 0.0 1.00 40.0 1 D\n#\n";
        let duplex = read_mmcif(AUTH_IDS, "x.cif", Some(["C".to_owned(), "D".to_owned()])).unwrap();
        assert_eq!(duplex.chain_ids, ["A", "B"]);
        assert_eq!(duplex.nucleotides[0].chain_id, "A");
        assert_eq!(duplex.nucleotides[1].chain_id, "B");
    }

    #[test]
    fn ambiguous_author_chain_alias_is_rejected() {
        let labels: std::collections::BTreeSet<String> =
            ["A".to_owned(), "B".to_owned()].into_iter().collect();
        let aliases = std::collections::BTreeMap::from([(
            "C".to_owned(),
            ["A".to_owned(), "B".to_owned()].into_iter().collect(),
        )]);
        let error = resolve_chain_pair(Some(["C".to_owned(), "A".to_owned()]), labels, aliases)
            .unwrap_err();
        assert!(error.contains("maps to 2 DNA label chains"));
    }

    #[test]
    fn author_alias_wins_when_it_collides_with_a_label_id() {
        let labels: std::collections::BTreeSet<String> =
            ["A".to_owned(), "B".to_owned()].into_iter().collect();
        let aliases = std::collections::BTreeMap::from([
            ("B".to_owned(), ["A".to_owned()].into_iter().collect()),
            ("D".to_owned(), ["B".to_owned()].into_iter().collect()),
        ]);
        let resolved =
            resolve_chain_pair(Some(["B".to_owned(), "D".to_owned()]), labels, aliases).unwrap();
        assert_eq!(resolved, ["A", "B"]);
    }

    #[test]
    fn entity_loop_excludes_non_polymer_atoms() {
        // Chain L carries a DNA component atom but its entity is a
        // polypeptide: it must not count as a DNA chain. Chains M/N
        // are declared deoxyribonucleotide polymers.
        const ENTITIES: &str = "data_X\n#\nloop_\n_entity_poly.entity_id\n_entity_poly.type\n1 polypeptide(L)\n2 polydeoxyribonucleotide\n#\nloop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.label_entity_id\n_atom_site.pdbx_PDB_model_num\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.occupancy\n_atom_site.B_iso_or_equiv\n_atom_site.auth_seq_id\nATOM 1 \"C4'\" DA L 1 1 0.0 0.0 0.0 1.00 20.0 1\nATOM 2 \"C4'\" DA M 2 1 2.0 0.0 0.0 1.00 21.0 1\nATOM 3 \"C4'\" DT N 2 1 3.0 0.0 0.0 1.00 22.0 1\n#\n";
        let duplex = read_mmcif(ENTITIES, "x.cif", None).unwrap();
        assert_eq!(duplex.chain_ids, ["M", "N"]);
    }

    #[test]
    fn ensemble_reads_all_models_with_same_chains() {
        // Two models; model 2 shifted +2.0 in x. Discovery runs on
        // model 1; both models must yield the same residues.
        const TWO: &str = "data_X\n#\nloop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.pdbx_PDB_model_num\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.occupancy\n_atom_site.B_iso_or_equiv\n_atom_site.auth_seq_id\nATOM 1 \"C4'\" DA A 1 1.0 0.0 0.0 1.00 20.0 1\nATOM 2 \"C4'\" DT B 1 2.0 0.0 0.0 1.00 40.0 1\nATOM 3 \"C4'\" DA A 2 3.0 0.0 0.0 1.00 20.0 1\nATOM 4 \"C4'\" DT B 2 4.0 0.0 0.0 1.00 40.0 1\n#\n";
        let models = read_mmcif_ensemble(TWO, "x.cif", None).unwrap();
        assert_eq!(models.len(), 2);
        assert_eq!(models[0].model, "1");
        assert_eq!(models[1].model, "2");
        assert_eq!(models[0].nucleotides.len(), 2);
        assert_eq!(models[1].nucleotides.len(), 2);
        for m in &models {
            assert_eq!(m.nucleotides[0].residue_id, 1);
        }
        // Single-model path agrees with model 1 of the ensemble.
        let single = read_mmcif(TWO, "x.cif", None).unwrap();
        assert_eq!(single.nucleotides.len(), models[0].nucleotides.len());
        assert_eq!(
            single.nucleotides[0].coordinate,
            models[0].nucleotides[0].coordinate
        );
    }

    #[test]
    fn polypeptide_declaration_is_detected_in_loop_and_direct_forms() {
        const LOOPED: &str = "data_X\nloop_\n_entity_poly.entity_id\n_entity_poly.type\n1 polydeoxyribonucleotide\n2 'polypeptide(L)'\n#\n";
        const DIRECT: &str = "data_X\n_entity_poly.type 'polypeptide(L)'\n";
        const DNA_ONLY: &str = "data_X\nloop_\n_entity_poly.entity_id\n_entity_poly.type\n1 polydeoxyribonucleotide\n#\n";
        assert!(declares_polypeptide(LOOPED).unwrap());
        assert!(declares_polypeptide(DIRECT).unwrap());
        assert!(!declares_polypeptide(DNA_ONLY).unwrap());
        assert!(!declares_polypeptide(MINI).unwrap());
    }

    #[test]
    fn truncated_atom_site_row_is_rejected_with_explicit_error() {
        const TRUNCATED: &str = "data_X\n#\nloop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.pdbx_PDB_model_num\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.occupancy\n_atom_site.B_iso_or_equiv\n_atom_site.auth_seq_id\nATOM 1 \"C4'\" DA A 1 1.0 0.0 0.0 1.00 20.0 1\nATOM 2 \"C4'\" DT B\n#\n";
        let error = read_mmcif(TRUNCATED, "x.cif", None).unwrap_err();
        assert!(error.contains("truncated _atom_site loop 1 row"), "{error}");
        assert!(error.contains("expected 12 columns, found 5"), "{error}");
    }

    #[test]
    fn multiple_atom_site_loops_are_merged_in_file_order() {
        // Same columns in two loops. The first loop carries chain A,
        // the second carries chain B; dropping either loop would leave
        // a single-chain file and fail automatic selection.
        const MULTI: &str = "data_X\n#\nloop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.pdbx_PDB_model_num\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.occupancy\n_atom_site.B_iso_or_equiv\n_atom_site.auth_seq_id\nATOM 1 \"C4'\" DA A 1 1.0 0.0 0.0 1.00 20.0 1\n#\nloop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.pdbx_PDB_model_num\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.occupancy\n_atom_site.B_iso_or_equiv\n_atom_site.auth_seq_id\nATOM 2 \"C4'\" DT B 1 2.0 0.0 0.0 1.00 40.0 1\n#\n";
        let duplex = read_mmcif(MULTI, "x.cif", None).unwrap();
        assert_eq!(duplex.chain_ids, ["A", "B"]);
        assert_eq!(duplex.nucleotides.len(), 2);
    }

    #[test]
    fn incompatible_atom_site_loops_fail_instead_of_silently_dropping_data() {
        const MIXED: &str = "data_X\n#\nloop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n_atom_site.pdbx_PDB_model_num\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.occupancy\n_atom_site.B_iso_or_equiv\n_atom_site.auth_seq_id\nATOM 1 \"C4'\" DA A 1 1.0 0.0 0.0 1.00 20.0 1\n#\nloop_\n_atom_site.group_PDB\n_atom_site.label_atom_id\n_atom_site.Cartn_x\nATOM \"C4'\" 2.0\n#\n";
        let error = read_mmcif(MIXED, "x.cif", None).unwrap_err();
        assert!(error.contains("not mergeable"), "{error}");
    }
}
