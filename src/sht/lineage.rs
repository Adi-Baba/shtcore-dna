//! Cross-height component lineage for paper-model tube sections.
//!
//! A value of `K(h)` is useful only if component births, deaths, merges,
//! and splits are retained rather than silently averaged into one centroid.
//! This module builds the admissible directed graph between components in
//! consecutive sections. It deliberately reports ambiguity rather than
//! forcing a one-to-one greedy assignment at a branch point.
use crate::sht::tube::{PlanarComponent, TubeSection};

#[derive(Clone, Copy, Debug)]
pub struct LineageSettings {
    /// Allowed transverse displacement per Å of height.
    pub max_transverse_speed: f64,
    /// Distance allowance independent of slice separation; normally one
    /// tube radius covers raster and section-boundary uncertainty.
    pub base_distance: f64,
    /// Maximum allowed `abs(ln(A_next / A_previous))` for an edge.
    pub max_log_area_change: f64,
}

impl Default for LineageSettings {
    fn default() -> Self {
        Self {
            max_transverse_speed: 2.0,
            base_distance: 1.0,
            max_log_area_change: 2.0,
        }
    }
}

#[derive(Clone, Debug)]
pub struct ComponentNode {
    pub id: usize,
    pub slice_index: usize,
    pub component_index: usize,
    pub height: f64,
    pub centroid: [f64; 2],
    pub area: f64,
}

#[derive(Clone, Debug)]
pub struct ComponentEdge {
    pub from: usize,
    pub to: usize,
    pub centroid_distance: f64,
    pub log_area_change: f64,
    /// Dimensionless deterministic ranking score, not a probability.
    pub score: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ComponentEventKind {
    /// The component has neither an admissible predecessor nor successor.
    Isolated,
    Birth,
    Death,
    Continuation,
    Split,
    Merge,
    Ambiguous,
}

#[derive(Clone, Debug)]
pub struct ComponentEvent {
    pub node: usize,
    pub kind: ComponentEventKind,
    pub incoming: usize,
    pub outgoing: usize,
}

#[derive(Clone, Debug, Default)]
pub struct LineageGraph {
    pub nodes: Vec<ComponentNode>,
    pub edges: Vec<ComponentEdge>,
    pub events: Vec<ComponentEvent>,
}

impl LineageGraph {
    pub fn node(&self, id: usize) -> Option<&ComponentNode> {
        self.nodes.get(id)
    }

    pub fn incoming(&self, node: usize) -> impl Iterator<Item = &ComponentEdge> {
        self.edges.iter().filter(move |edge| edge.to == node)
    }

    pub fn outgoing(&self, node: usize) -> impl Iterator<Item = &ComponentEdge> {
        self.edges.iter().filter(move |edge| edge.from == node)
    }

    /// Unbranched paths only. Branching remains explicit in `events`;
    /// this function must not invent a thread through a split or merge.
    pub fn unbranched_paths(&self) -> Vec<Vec<usize>> {
        let degrees = degrees(self);
        let mut visited = vec![false; self.nodes.len()];
        let mut paths = Vec::new();
        for node in &self.nodes {
            let (incoming, _) = degrees[node.id];
            if incoming == 1 {
                continue;
            }
            let mut path = vec![node.id];
            visited[node.id] = true;
            let mut current = node.id;
            loop {
                let (_, outgoing) = degrees[current];
                if outgoing != 1 {
                    break;
                }
                let next = self.outgoing(current).next().map(|e| e.to);
                let Some(next) = next else { break };
                let (next_incoming, _) = degrees[next];
                if next_incoming != 1 || visited[next] {
                    break;
                }
                path.push(next);
                visited[next] = true;
                current = next;
            }
            paths.push(path);
        }
        // A fully cyclic graph is impossible for increasing heights, but
        // retain every isolated node even if a malformed graph reaches here.
        for node in &self.nodes {
            if !visited[node.id] {
                paths.push(vec![node.id]);
            }
        }
        paths
    }
}

/// Construct a component graph from adjacent height sections.
///
/// A candidate edge is retained when both motion and area gates pass.
/// Multiple candidates are evidence of an observed topological event,
/// never resolved by an arbitrary tie-break.
pub fn track_sections(
    sections: &[TubeSection],
    settings: LineageSettings,
) -> Result<LineageGraph, String> {
    validate_settings(settings)?;
    let mut graph = LineageGraph::default();
    let mut ids: Vec<Vec<usize>> = Vec::with_capacity(sections.len());
    for (slice_index, section) in sections.iter().enumerate() {
        if !section.height.is_finite() {
            return Err("non-finite section height in lineage".into());
        }
        let mut section_ids = Vec::with_capacity(section.components.len());
        for (component_index, component) in section.components.iter().enumerate() {
            let centroid = checked_centroid(component)?;
            let id = graph.nodes.len();
            graph.nodes.push(ComponentNode {
                id,
                slice_index,
                component_index,
                height: section.height,
                centroid,
                area: component.area,
            });
            section_ids.push(id);
        }
        ids.push(section_ids);
    }
    for pair in 0..sections.len().saturating_sub(1) {
        let h0 = sections[pair].height;
        let h1 = sections[pair + 1].height;
        let dh = h1 - h0;
        if !dh.is_finite() || dh <= 0.0 {
            return Err("section heights must be strictly increasing for lineage".into());
        }
        let distance_limit = settings.base_distance + settings.max_transverse_speed * dh;
        for (&from, previous) in ids[pair].iter().zip(&sections[pair].components) {
            let pc = checked_centroid(previous)?;
            for (&to, current) in ids[pair + 1].iter().zip(&sections[pair + 1].components) {
                let cc = checked_centroid(current)?;
                let distance = (pc[0] - cc[0]).hypot(pc[1] - cc[1]);
                let area_change = (current.area / previous.area).ln().abs();
                if distance <= distance_limit && area_change <= settings.max_log_area_change {
                    graph.edges.push(ComponentEdge {
                        from,
                        to,
                        centroid_distance: distance,
                        log_area_change: area_change,
                        score: distance / distance_limit
                            + area_change / settings.max_log_area_change.max(1e-12),
                    });
                }
            }
        }
    }
    graph.edges.sort_by(|a, b| {
        a.from
            .cmp(&b.from)
            .then(a.to.cmp(&b.to))
            .then(a.score.total_cmp(&b.score))
    });
    graph.events = events_for(&graph);
    Ok(graph)
}

fn validate_settings(settings: LineageSettings) -> Result<(), String> {
    if !settings.max_transverse_speed.is_finite() || settings.max_transverse_speed < 0.0 {
        return Err("max_transverse_speed must be finite and non-negative".into());
    }
    if !settings.base_distance.is_finite() || settings.base_distance < 0.0 {
        return Err("base_distance must be finite and non-negative".into());
    }
    if !settings.max_log_area_change.is_finite() || settings.max_log_area_change <= 0.0 {
        return Err("max_log_area_change must be positive".into());
    }
    Ok(())
}

fn checked_centroid(component: &PlanarComponent) -> Result<[f64; 2], String> {
    if !component.area.is_finite() || component.area <= 0.0 {
        return Err("component area must be finite and positive".into());
    }
    let centroid = component
        .centroid()
        .ok_or("component has no finite centroid")?;
    if !centroid[0].is_finite() || !centroid[1].is_finite() {
        return Err("component centroid must be finite".into());
    }
    Ok(centroid)
}

fn degrees(graph: &LineageGraph) -> Vec<(usize, usize)> {
    let mut out = vec![(0, 0); graph.nodes.len()];
    for edge in &graph.edges {
        if edge.from < out.len() && edge.to < out.len() {
            out[edge.from].1 += 1;
            out[edge.to].0 += 1;
        }
    }
    out
}

fn events_for(graph: &LineageGraph) -> Vec<ComponentEvent> {
    let degrees = degrees(graph);
    graph
        .nodes
        .iter()
        .map(|node| {
            let (incoming, outgoing) = degrees[node.id];
            let kind = match (incoming, outgoing) {
                (0, 0) => ComponentEventKind::Isolated,
                (0, 0..=1) => ComponentEventKind::Birth,
                (1, 0) => ComponentEventKind::Death,
                (1, 1) => ComponentEventKind::Continuation,
                (_, 2..) if incoming <= 1 => ComponentEventKind::Split,
                (2.., _) if outgoing <= 1 => ComponentEventKind::Merge,
                _ => ComponentEventKind::Ambiguous,
            };
            ComponentEvent {
                node: node.id,
                kind,
                incoming,
                outgoing,
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn component(x: f64, y: f64, area: f64) -> PlanarComponent {
        PlanarComponent {
            area,
            mx: x * area,
            my: y * area,
            qxx: (x * x + 1.0) * area,
            qyy: (y * y + 1.0) * area,
            qxy: x * y * area,
        }
    }

    fn section(h: f64, components: Vec<PlanarComponent>) -> TubeSection {
        TubeSection {
            height: h,
            components,
        }
    }

    #[test]
    fn parallel_components_form_two_unbranched_paths() {
        let sections = vec![
            section(
                0.0,
                vec![component(-3.0, 0.0, 1.0), component(3.0, 0.0, 1.0)],
            ),
            section(
                1.0,
                vec![component(-2.9, 0.1, 1.0), component(3.1, -0.1, 1.0)],
            ),
            section(
                2.0,
                vec![component(-2.8, 0.2, 1.0), component(3.2, -0.2, 1.0)],
            ),
        ];
        let graph = track_sections(
            &sections,
            LineageSettings {
                base_distance: 0.5,
                max_transverse_speed: 0.5,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(graph.nodes.len(), 6);
        assert_eq!(graph.edges.len(), 4);
        assert_eq!(graph.unbranched_paths(), vec![vec![0, 2, 4], vec![1, 3, 5]]);
        assert!(
            graph
                .events
                .iter()
                .all(|e| e.kind != ComponentEventKind::Ambiguous)
        );
    }

    #[test]
    fn split_is_recorded_not_forced_into_a_thread() {
        let sections = vec![
            section(0.0, vec![component(0.0, 0.0, 2.0)]),
            section(
                1.0,
                vec![component(-0.4, 0.0, 1.0), component(0.4, 0.0, 1.0)],
            ),
        ];
        let graph = track_sections(
            &sections,
            LineageSettings {
                base_distance: 0.5,
                max_transverse_speed: 0.5,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(graph.edges.len(), 2);
        assert_eq!(graph.events[0].kind, ComponentEventKind::Split);
        assert_eq!(graph.events[0].outgoing, 2);
    }

    #[test]
    fn merge_is_recorded_not_forced_into_a_thread() {
        let sections = vec![
            section(
                0.0,
                vec![component(-0.4, 0.0, 1.0), component(0.4, 0.0, 1.0)],
            ),
            section(1.0, vec![component(0.0, 0.0, 2.0)]),
        ];
        let graph = track_sections(
            &sections,
            LineageSettings {
                base_distance: 0.5,
                max_transverse_speed: 0.5,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(graph.edges.len(), 2);
        assert_eq!(graph.events[2].kind, ComponentEventKind::Merge);
        assert_eq!(graph.events[2].incoming, 2);
    }

    #[test]
    fn disconnected_component_birth_and_death_are_explicit() {
        let sections = vec![
            section(0.0, vec![component(0.0, 0.0, 1.0)]),
            section(1.0, vec![component(10.0, 0.0, 1.0)]),
        ];
        let graph = track_sections(
            &sections,
            LineageSettings {
                base_distance: 0.1,
                max_transverse_speed: 0.1,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(graph.edges.is_empty());
        assert_eq!(graph.events[0].kind, ComponentEventKind::Isolated);
        assert_eq!(graph.events[1].kind, ComponentEventKind::Isolated);
    }

    #[test]
    fn bad_settings_and_geometry_fail_closed() {
        assert!(
            track_sections(
                &[],
                LineageSettings {
                    max_log_area_change: 0.0,
                    ..Default::default()
                }
            )
            .is_err()
        );
        let bad = section(0.0, vec![component(0.0, 0.0, 0.0)]);
        assert!(track_sections(&[bad], LineageSettings::default()).is_err());
    }
}
