//! Rasterized transverse sections of a union of polyline tubes.
//!
//! This is the geometric object defined in the helical SHT paper: for
//! a centerline polyline `gamma` and radius `r`, the solid is
//! `{x : dist(x, gamma) <= r}`.  A section is its intersection with a
//! plane normal to the selected height axis.  The raster is a numerical
//! quadrature of that set.
use crate::geom::vec3::{V3, dot, sub};

#[derive(Clone, Copy, Debug)]
pub struct RasterSettings {
    /// Radius of each strand tube, in Å.
    pub tube_radius: f64,
    /// Square-cell side length in the transverse plane, in Å.
    pub cell_size: f64,
    /// Fail closed instead of allocating an unexpectedly huge section grid.
    pub max_cells: usize,
}

impl Default for RasterSettings {
    fn default() -> Self {
        Self {
            tube_radius: 1.0,
            // Empirical default from curated-structure convergence:
            // 0.125 -> 0.0625 Å runs reduced moment/centroid drift
            // materially versus the former 0.25 Å starting grid.
            cell_size: 0.125,
            // 7PEV required 1,203,796 cells at empirical 0.125 Å
            // resolution; retain finite allocation guard with headroom.
            max_cells: 2_000_000,
        }
    }
}

/// Raw (not centroid-centred) planar invariants of one connected section.
#[derive(Clone, Debug)]
pub struct PlanarComponent {
    pub area: f64,
    pub mx: f64,
    pub my: f64,
    pub qxx: f64,
    pub qyy: f64,
    pub qxy: f64,
}

impl PlanarComponent {
    pub fn centroid(&self) -> Option<[f64; 2]> {
        (self.area > 0.0).then(|| [self.mx / self.area, self.my / self.area])
    }

    /// Translation-invariant second moments about this component's centroid.
    ///
    /// The stored `qxx/qyy/qxy` are raw moments about the slice-frame origin.
    /// Raw moments are not invariant under a global translation, so they
    /// cannot define the paper's orientation/anisotropy phase or the
    /// Theorem-5 axis objective.  These central moments are the invariant
    /// quantities used for twist and for the centered axis search.
    ///
    /// For an aggregate component this subtracts the aggregate centroid, so
    /// the between-component separation term is retained.
    pub fn central_second_moments(&self) -> Option<[f64; 3]> {
        let [cx, cy] = self.centroid()?;
        Some([
            self.qxx - self.area * cx * cx,
            self.qyy - self.area * cy * cy,
            self.qxy - self.area * cx * cy,
        ])
    }
}

#[derive(Clone, Debug)]
pub struct TubeSection {
    pub height: f64,
    pub components: Vec<PlanarComponent>,
}

impl TubeSection {
    pub fn aggregate(&self) -> Option<PlanarComponent> {
        let mut out = PlanarComponent {
            area: 0.0,
            mx: 0.0,
            my: 0.0,
            qxx: 0.0,
            qyy: 0.0,
            qxy: 0.0,
        };
        for c in &self.components {
            out.area += c.area;
            out.mx += c.mx;
            out.my += c.my;
            out.qxx += c.qxx;
            out.qyy += c.qyy;
            out.qxy += c.qxy;
        }
        (out.area > 0.0).then_some(out)
    }
}

#[derive(Clone, Copy)]
struct Segment {
    a: V3,
    b: V3,
    lo: f64,
    hi: f64,
}

/// A fixed union of strand tubes in one transverse coordinate system.
pub struct TubeSlicer {
    axis: V3,
    u: V3,
    v: V3,
    segments: Vec<Segment>,
    min_x: f64,
    max_x: f64,
    min_y: f64,
    max_y: f64,
    settings: RasterSettings,
}

impl TubeSlicer {
    pub fn new(
        strands: [&[V3]; 2],
        axis: V3,
        u: V3,
        v: V3,
        settings: RasterSettings,
    ) -> Result<Self, String> {
        if !settings.tube_radius.is_finite() || settings.tube_radius <= 0.0 {
            return Err("tube_radius must be positive".into());
        }
        if !settings.cell_size.is_finite() || settings.cell_size <= 0.0 {
            return Err("cell_size must be positive".into());
        }
        if settings.max_cells == 0 {
            return Err("max_cells must be positive".into());
        }
        let mut segments = Vec::new();
        let mut min_x = f64::INFINITY;
        let mut max_x = f64::NEG_INFINITY;
        let mut min_y = f64::INFINITY;
        let mut max_y = f64::NEG_INFINITY;
        for points in strands {
            if points.len() < 2 {
                return Err(
                    "paper tube model needs at least two ordered C4' points per strand".into(),
                );
            }
            for p in points {
                let x = dot(*p, u);
                let y = dot(*p, v);
                min_x = min_x.min(x);
                max_x = max_x.max(x);
                min_y = min_y.min(y);
                max_y = max_y.max(y);
            }
            for pair in points.windows(2) {
                let ha = dot(pair[0], axis);
                let hb = dot(pair[1], axis);
                segments.push(Segment {
                    a: pair[0],
                    b: pair[1],
                    lo: ha.min(hb),
                    hi: ha.max(hb),
                });
            }
        }
        if !min_x.is_finite() || !min_y.is_finite() {
            return Err("non-finite tube coordinates".into());
        }
        let pad = settings.tube_radius + settings.cell_size;
        Ok(Self {
            axis,
            u,
            v,
            segments,
            min_x: min_x - pad,
            max_x: max_x + pad,
            min_y: min_y - pad,
            max_y: max_y + pad,
            settings,
        })
    }

    /// Numerically integrate the true union-of-tubes intersection at `height`.
    /// Components use four-neighbour connectivity; increasing resolution gives
    /// a direct convergence check for all reported moments.
    pub fn section(&self, height: f64) -> Result<TubeSection, String> {
        if !height.is_finite() {
            return Err("non-finite section height".into());
        }
        let d = self.settings.cell_size;
        let nx = ((self.max_x - self.min_x) / d).ceil() as usize;
        let ny = ((self.max_y - self.min_y) / d).ceil() as usize;
        let cells = nx.checked_mul(ny).ok_or("section grid size overflow")?;
        if cells > self.settings.max_cells {
            return Err(format!(
                "section grid has {cells} cells, above configured limit {}",
                self.settings.max_cells
            ));
        }
        let r2 = self.settings.tube_radius * self.settings.tube_radius;
        let mut inside = vec![false; cells];
        for iy in 0..ny {
            let y = self.min_y + (iy as f64 + 0.5) * d;
            for ix in 0..nx {
                let x = self.min_x + (ix as f64 + 0.5) * d;
                let p = [
                    self.u[0] * x + self.v[0] * y + self.axis[0] * height,
                    self.u[1] * x + self.v[1] * y + self.axis[1] * height,
                    self.u[2] * x + self.v[2] * y + self.axis[2] * height,
                ];
                let hit = self.segments.iter().any(|s| {
                    height >= s.lo - self.settings.tube_radius
                        && height <= s.hi + self.settings.tube_radius
                        && point_segment_distance2(p, s.a, s.b) <= r2
                });
                inside[iy * nx + ix] = hit;
            }
        }
        let mut seen = vec![false; cells];
        let mut components = Vec::new();
        let cell_area = d * d;
        for start in 0..cells {
            if !inside[start] || seen[start] {
                continue;
            }
            let mut stack = vec![start];
            seen[start] = true;
            let mut c = PlanarComponent {
                area: 0.0,
                mx: 0.0,
                my: 0.0,
                qxx: 0.0,
                qyy: 0.0,
                qxy: 0.0,
            };
            while let Some(index) = stack.pop() {
                let ix = index % nx;
                let iy = index / nx;
                let x = self.min_x + (ix as f64 + 0.5) * d;
                let y = self.min_y + (iy as f64 + 0.5) * d;
                c.area += cell_area;
                c.mx += x * cell_area;
                c.my += y * cell_area;
                c.qxx += x * x * cell_area;
                c.qyy += y * y * cell_area;
                c.qxy += x * y * cell_area;
                for neighbor in neighbors(index, nx, ny) {
                    if inside[neighbor] && !seen[neighbor] {
                        seen[neighbor] = true;
                        stack.push(neighbor);
                    }
                }
            }
            components.push(c);
        }
        components.sort_by(|a, b| {
            let ac = a.centroid().unwrap_or([0.0, 0.0]);
            let bc = b.centroid().unwrap_or([0.0, 0.0]);
            ac[0].total_cmp(&bc[0]).then(ac[1].total_cmp(&bc[1]))
        });
        Ok(TubeSection { height, components })
    }
}

fn neighbors(index: usize, nx: usize, ny: usize) -> Vec<usize> {
    let x = index % nx;
    let y = index / nx;
    let mut out = Vec::with_capacity(4);
    if x > 0 {
        out.push(index - 1);
    }
    if x + 1 < nx {
        out.push(index + 1);
    }
    if y > 0 {
        out.push(index - nx);
    }
    if y + 1 < ny {
        out.push(index + nx);
    }
    out
}

fn point_segment_distance2(p: V3, a: V3, b: V3) -> f64 {
    let ab = sub(b, a);
    let ap = sub(p, a);
    let denom = dot(ab, ab);
    if !denom.is_finite() || denom <= 1e-18 {
        return dot(ap, ap);
    }
    let t = (dot(ap, ab) / denom).clamp(0.0, 1.0);
    let d = [ap[0] - t * ab[0], ap[1] - t * ab[1], ap[2] - t * ab[2]];
    dot(d, d)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn central_moments_are_translation_invariant() {
        // A 2 x 3 rectangle with unit weight, offset far from the origin.
        let component = PlanarComponent {
            area: 6.0,
            mx: 6.0 * 40.0,
            my: 6.0 * (-25.0),
            qxx: 6.0 * (40.0 * 40.0 + 1.0 / 3.0),
            qyy: 6.0 * (25.0 * 25.0 + 3.0 / 4.0),
            qxy: 6.0 * (40.0 * -25.0),
        };
        let [qxx, qyy, qxy] = component.central_second_moments().unwrap();
        assert!((qxx - 2.0).abs() < 1e-12, "qxx={qxx}");
        assert!((qyy - 4.5).abs() < 1e-12, "qyy={qyy}");
        assert!(qxy.abs() < 1e-12, "qxy={qxy}");
    }

    #[test]
    fn aggregate_central_moments_include_component_separation() {
        let left = PlanarComponent {
            area: 1.0,
            mx: -2.0,
            my: 0.0,
            qxx: 4.0,
            qyy: 0.0,
            qxy: 0.0,
        };
        let right = PlanarComponent {
            area: 1.0,
            mx: 2.0,
            my: 0.0,
            qxx: 4.0,
            qyy: 0.0,
            qxy: 0.0,
        };
        let mut aggregate = left;
        aggregate.area += right.area;
        aggregate.mx += right.mx;
        aggregate.my += right.my;
        aggregate.qxx += right.qxx;
        aggregate.qyy += right.qyy;
        aggregate.qxy += right.qxy;
        let [qxx, qyy, qxy] = aggregate.central_second_moments().unwrap();
        // Two unit masses at x = -2 and x = +2: about the aggregate
        // centroid the separation term contributes 2 * 2^2 = 8.
        assert!((qxx - 8.0).abs() < 1e-12, "qxx={qxx}");
        assert!(qyy.abs() < 1e-12, "qyy={qyy}");
        assert!(qxy.abs() < 1e-12, "qxy={qxy}");
    }

    #[test]
    fn straight_two_tubes_have_two_sections_and_disk_area() {
        let a = [[-3.0, 0.0, -5.0], [-3.0, 0.0, 5.0]];
        let b = [[3.0, 0.0, -5.0], [3.0, 0.0, 5.0]];
        let slicer = TubeSlicer::new(
            [&a, &b],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            RasterSettings {
                tube_radius: 1.0,
                cell_size: 0.05,
                ..Default::default()
            },
        )
        .unwrap();
        let section = slicer.section(0.0).unwrap();
        assert_eq!(section.components.len(), 2);
        let area = section.aggregate().unwrap().area;
        assert!(
            (area - 2.0 * std::f64::consts::PI).abs() < 0.08,
            "area={area}"
        );
    }
}
