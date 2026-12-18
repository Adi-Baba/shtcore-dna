//! Stable CSV exports for the paper tube-section profile.
//!
//! Aggregate slice values alone cannot preserve `K(h)` or the lineage
//! graph.  These serializers deliberately keep components, graph nodes,
//! graph edges, and graph events in distinct tables so a consumer never
//! has to infer a split or merge from an averaged centroid.
use crate::sht::helical::HelicalProfile;
use crate::sht::lineage::ComponentEventKind;

/// One row per valid tube section; retained for backwards-compatible
/// `analyze --csv` output.
pub fn slice_csv(profile: &HelicalProfile) -> String {
    let mut out = String::from(
        "entry_id,axis_choice,cell_size_angstrom,slice_index,height_angstrom,k,area,mx,my,qxx_raw,qyy_raw,qxy_raw,centroid_x,centroid_y,psi_rad,theta_rad,rho_twist,rho_axis_winding,psi_raw_rad,theta_raw_rad,rho_twist_raw\n",
    );
    for (slice_index, slice) in profile.slices.iter().enumerate() {
        out.push_str(&format!(
            "{},{:?},{:.9},{slice_index},{:.9},{},{:.9},{:.9},{:.9},{:.9},{:.9},{:.9},{:.9},{:.9},{:.9},{:.9},{:.9e},{:.9e},{:.9},{:.9},{:.9e}\n",
            profile.entry_id,
            profile.axis_choice,
            profile.cell_size,
            slice.height,
            slice.components.len(),
            slice.aggregate.area,
            slice.aggregate.mx,
            slice.aggregate.my,
            slice.aggregate.qxx,
            slice.aggregate.qyy,
            slice.aggregate.qxy,
            slice.centroid[0],
            slice.centroid[1],
            slice.psi,
            slice.theta,
            slice.rho_twist,
            slice.rho_axis_winding,
            slice.psi_raw,
            slice.theta_raw,
            slice.rho_twist_raw,
        ));
    }
    out
}

/// One row for every connected component in every actual tube section.
/// `component_index` is the deterministic transverse-centroid ordering
/// produced by `TubeSlicer`; lineage identity is carried separately by
/// `lineage_nodes_csv`.
pub fn component_csv(profile: &HelicalProfile) -> String {
    let mut out = String::from(
        "entry_id,axis_choice,cell_size_angstrom,slice_index,height_angstrom,component_index,area,mx,my,qxx_raw,qyy_raw,qxy_raw,centroid_x,centroid_y\n",
    );
    for (slice_index, slice) in profile.slices.iter().enumerate() {
        for (component_index, component) in slice.components.iter().enumerate() {
            let centroid = component.centroid().unwrap_or([f64::NAN, f64::NAN]);
            out.push_str(&format!(
                "{},{:?},{:.9},{slice_index},{:.9},{component_index},{:.9},{:.9},{:.9},{:.9},{:.9},{:.9},{:.9},{:.9}\n",
                profile.entry_id,
                profile.axis_choice,
                profile.cell_size,
                slice.height,
                component.area,
                component.mx,
                component.my,
                component.qxx,
                component.qyy,
                component.qxy,
                centroid[0],
                centroid[1],
            ));
        }
    }
    out
}

/// One row per lineage node. `node_id` is the referential identity used
/// by both edge and event tables.
pub fn lineage_nodes_csv(profile: &HelicalProfile) -> String {
    let mut out = String::from(
        "entry_id,axis_choice,cell_size_angstrom,node_id,slice_index,component_index,height_angstrom,area,centroid_x,centroid_y\n",
    );
    for node in &profile.lineage.nodes {
        out.push_str(&format!(
            "{},{:?},{:.9},{},{},{},{:.9},{:.9},{:.9},{:.9}\n",
            profile.entry_id,
            profile.axis_choice,
            profile.cell_size,
            node.id,
            node.slice_index,
            node.component_index,
            node.height,
            node.area,
            node.centroid[0],
            node.centroid[1],
        ));
    }
    out
}

/// One row per admissible cross-height edge. A retained edge is evidence,
/// not an arbitrary matching decision: branch structure remains visible.
pub fn lineage_edges_csv(profile: &HelicalProfile) -> String {
    let mut out = String::from(
        "entry_id,axis_choice,cell_size_angstrom,from_node_id,to_node_id,from_slice_index,to_slice_index,from_height_angstrom,to_height_angstrom,centroid_distance_angstrom,abs_log_area_change,score\n",
    );
    for edge in &profile.lineage.edges {
        let from = profile
            .lineage
            .node(edge.from)
            .expect("lineage edge references an existing source node");
        let to = profile
            .lineage
            .node(edge.to)
            .expect("lineage edge references an existing target node");
        out.push_str(&format!(
            "{},{:?},{:.9},{},{},{},{},{:.9},{:.9},{:.9},{:.9},{:.9}\n",
            profile.entry_id,
            profile.axis_choice,
            profile.cell_size,
            edge.from,
            edge.to,
            from.slice_index,
            to.slice_index,
            from.height,
            to.height,
            edge.centroid_distance,
            edge.log_area_change,
            edge.score,
        ));
    }
    out
}

/// One row per lineage node's classified local graph event. This makes
/// births, deaths, continuations, merges, splits, ambiguity, and isolated
/// components queryable without recomputing degrees from the edge table.
pub fn lineage_events_csv(profile: &HelicalProfile) -> String {
    let mut out = String::from(
        "entry_id,axis_choice,cell_size_angstrom,node_id,event_kind,incoming_edges,outgoing_edges\n",
    );
    for event in &profile.lineage.events {
        out.push_str(&format!(
            "{},{:?},{:.9},{},{},{},{}\n",
            profile.entry_id,
            profile.axis_choice,
            profile.cell_size,
            event.node,
            event_name(event.kind),
            event.incoming,
            event.outgoing,
        ));
    }
    out
}

fn event_name(kind: ComponentEventKind) -> &'static str {
    match kind {
        ComponentEventKind::Isolated => "isolated",
        ComponentEventKind::Birth => "birth",
        ComponentEventKind::Death => "death",
        ComponentEventKind::Continuation => "continuation",
        ComponentEventKind::Split => "split",
        ComponentEventKind::Merge => "merge",
        ComponentEventKind::Ambiguous => "ambiguous",
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::{Duplex, Nucleotide};
    use crate::sht::helical::{HelicalSettings, analyze_helical};
    use crate::sht::tube::RasterSettings;

    fn two_tube_duplex() -> Duplex {
        let mut nucleotides = Vec::new();
        for residue_id in 0..4 {
            for strand_index in 0..2 {
                nucleotides.push(Nucleotide {
                    chain_id: if strand_index == 0 {
                        "A".into()
                    } else {
                        "B".into()
                    },
                    strand_index,
                    residue_id,
                    insertion_code: None,
                    component_id: "DA".into(),
                    coordinate: [
                        if strand_index == 0 { -3.0 } else { 3.0 },
                        0.0,
                        residue_id as f64,
                    ],
                    b_factor: None,
                });
            }
        }
        Duplex {
            entry_id: "CSV_FIXTURE".into(),
            chain_ids: ["A".into(), "B".into()],
            nucleotides,
        }
    }

    fn profile() -> HelicalProfile {
        analyze_helical(
            &two_tube_duplex(),
            &HelicalSettings {
                requested_slices: 4,
                raster: RasterSettings {
                    tube_radius: 0.5,
                    cell_size: 0.25,
                    ..Default::default()
                },
                ..Default::default()
            },
        )
        .unwrap()
    }

    fn data_rows(csv: &str) -> Vec<&str> {
        csv.lines().skip(1).collect()
    }

    #[test]
    fn component_export_retains_all_components_and_raw_moments() {
        let profile = profile();
        let csv = component_csv(&profile);
        let rows = data_rows(&csv);
        assert_eq!(
            rows.len(),
            profile.slices.iter().map(|s| s.components.len()).sum()
        );
        assert!(csv.starts_with("entry_id,axis_choice,cell_size_angstrom"));
        assert!(csv.contains(",0,"));
        assert!(csv.contains(",1,"));
    }

    #[test]
    fn lineage_exports_are_referential_and_event_labels_are_stable() {
        let profile = profile();
        let nodes = lineage_nodes_csv(&profile);
        let edges = lineage_edges_csv(&profile);
        let events = lineage_events_csv(&profile);
        assert_eq!(data_rows(&nodes).len(), profile.lineage.nodes.len());
        assert_eq!(data_rows(&edges).len(), profile.lineage.edges.len());
        assert_eq!(data_rows(&events).len(), profile.lineage.events.len());
        assert!(events.contains(",birth,") || events.contains(",continuation,"));
        for edge in &profile.lineage.edges {
            assert!(edges.contains(&format!(",{},{}", edge.from, edge.to)));
        }
    }

    #[test]
    fn slice_export_has_one_row_per_valid_section() {
        let profile = profile();
        assert_eq!(data_rows(&slice_csv(&profile)).len(), profile.slices.len());
    }
}
