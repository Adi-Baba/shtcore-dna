//! Fail-closed intake for raw replicate thermodynamic measurements.
//!
//! Aggregate benchmark rows are not treated as replicate uncertainty. A
//! modern duplex cohort must provide at least two raw replicate values for each
//! sequence/condition before this module emits a mean and sample SD.

use std::collections::BTreeMap;

#[derive(Clone, Debug)]
pub struct ReplicateEnergy {
    pub source: String,
    pub sequence: String,
    pub replicate_id: String,
    pub free_energy_kcal_mol: f64,
    pub temperature_k: f64,
    pub sodium_molar: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct ReplicateAggregate {
    pub source: String,
    pub sequence: String,
    pub replicate_count: usize,
    pub mean_free_energy_kcal_mol: f64,
    pub measurement_sd_kcal_mol: f64,
    pub temperature_k: f64,
    pub sodium_molar: f64,
}

/// Aggregate raw replicate measurements using the sample SD (`n-1`). Values
/// with mismatched conditions or duplicate replicate IDs are rejected rather
/// than silently pooled.
pub fn aggregate_replicates(rows: &[ReplicateEnergy]) -> Result<Vec<ReplicateAggregate>, String> {
    if rows.is_empty() {
        return Err("replicate intake needs at least one row".into());
    }
    let mut groups: BTreeMap<(String, String), Vec<&ReplicateEnergy>> = BTreeMap::new();
    for row in rows {
        if row.sequence.is_empty()
            || row.replicate_id.is_empty()
            || !row.free_energy_kcal_mol.is_finite()
            || !row.temperature_k.is_finite()
            || !row.sodium_molar.is_finite()
            || row.sodium_molar < 0.0
        {
            return Err("replicate rows contain an invalid value or empty key".into());
        }
        groups
            .entry((row.source.clone(), row.sequence.clone()))
            .or_default()
            .push(row);
    }
    let mut aggregates = Vec::with_capacity(groups.len());
    for ((source, sequence), group) in groups {
        if group.len() < 2 {
            return Err(format!(
                "sequence {sequence} has fewer than two raw replicates"
            ));
        }
        let first = group[0];
        let mut replicate_ids = std::collections::BTreeSet::new();
        for row in &group {
            if !replicate_ids.insert(row.replicate_id.as_str()) {
                return Err(format!(
                    "sequence {sequence} repeats replicate ID {}",
                    row.replicate_id
                ));
            }
            if (row.temperature_k - first.temperature_k).abs() > 1e-9
                || (row.sodium_molar - first.sodium_molar).abs() > 1e-12
            {
                return Err(format!(
                    "sequence {sequence} mixes thermodynamic conditions"
                ));
            }
        }
        let mean = group
            .iter()
            .map(|row| row.free_energy_kcal_mol)
            .sum::<f64>()
            / group.len() as f64;
        let variance = group
            .iter()
            .map(|row| (row.free_energy_kcal_mol - mean).powi(2))
            .sum::<f64>()
            / (group.len() - 1) as f64;
        aggregates.push(ReplicateAggregate {
            source,
            sequence,
            replicate_count: group.len(),
            mean_free_energy_kcal_mol: mean,
            measurement_sd_kcal_mol: variance.sqrt(),
            temperature_k: first.temperature_k,
            sodium_molar: first.sodium_molar,
        });
    }
    Ok(aggregates)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn row(id: &str, value: f64) -> ReplicateEnergy {
        ReplicateEnergy {
            source: "modern".into(),
            sequence: "ACGTAC".into(),
            replicate_id: id.into(),
            free_energy_kcal_mol: value,
            temperature_k: 310.15,
            sodium_molar: 0.063,
        }
    }

    #[test]
    fn aggregate_reports_sample_sd_and_rejects_singletons() {
        let aggregate = aggregate_replicates(&[row("r1", -1.0), row("r2", -2.0)]).unwrap();
        assert_eq!(aggregate[0].replicate_count, 2);
        assert!((aggregate[0].mean_free_energy_kcal_mol + 1.5).abs() < 1e-12);
        assert!(
            (aggregate[0].measurement_sd_kcal_mol - std::f64::consts::FRAC_1_SQRT_2).abs() < 1e-8
        );
        assert!(aggregate_replicates(&[row("r1", -1.0)]).is_err());
    }

    #[test]
    fn mixed_conditions_and_duplicate_ids_fail_closed() {
        let mut second = row("r2", -2.0);
        second.sodium_molar = 0.1;
        assert!(aggregate_replicates(&[row("r1", -1.0), second]).is_err());
        assert!(aggregate_replicates(&[row("r1", -1.0), row("r1", -2.0)]).is_err());
    }
}
