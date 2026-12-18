"""Build isolated verification tools. Run from shtdna-core with Python 3."""
from pathlib import Path
import shutil
import subprocess
import json

core = Path.cwd()
work = core/'target/tmp/verification'
work.mkdir(parents=True, exist_ok=True)
source = work/'src'
shutil.copytree(core/'src', source, dirs_exist_ok=True)
data = core.parent/'PDB/dataset/hard_dataset'
metadata = json.loads((data/'curated_nonredundant_duplex_metadata.json').read_text())
(work/'curated.tsv').write_text(''.join(k+'\t'+'\t'.join(v['chain_ids'])+'\n' for k,v in metadata.items()))
# Only change the list of cells considered for each segment. Axis, cell centers,
# 3D distance predicate, grid dimensions, flood fill and summation order stay fixed.
path = source/'sht/tube.rs'
buf = path.read_text()
i = buf.index('        for iy in 0..ny {')
j = buf.index('        let mut seen =',i)
buf = buf[:i]+'''        for s in &self.segments {
            let r = self.settings.tube_radius;
            if height < s.lo - r || height > s.hi + r {continue;}
            let bounds = |axis: V3, min:f64, n:usize| {
                let a=dot(s.a,axis);
                let b=dot(s.b,axis);
                let lo=(((a.min(b)-r-min)/d).floor() as usize).saturating_sub(1);
                let hi=(((a.max(b)+r-min)/d).ceil() as usize + 1).min(n);
                lo..hi
            };
            let xs=bounds(self.u,self.min_x,nx);
            for iy in bounds(self.v,self.min_y,ny) {
                let y = self.min_y + (iy as f64 + 0.5) * d;
                for ix in xs.clone() {
                    if inside[iy*nx+ix] {continue;}
                    let x = self.min_x + (ix as f64 + 0.5) * d;
                    let p = [
                        self.u[0] * x + self.v[0] * y + self.axis[0] * height,
                        self.u[1] * x + self.v[1] * y + self.axis[1] * height,
                        self.u[2] * x + self.v[2] * y + self.axis[2] * height,
                    ];
                    if point_segment_distance2(p, s.a, s.b) <= r2 {inside[iy*nx+ix]=true;}
                }
            }
        }
''' + buf[j:]
path.write_text(buf)

# Emit extra diagnostic rows in the same pass, without changing baseline rows.
path = source/'bin/kink-lineage.rs'
buf=path.read_text()
pos=buf.index('    let (slice_lo, slice_hi)')
buf=buf[:pos]+'''    let n = centerline.len();
    let mut oriented = [strands[0][..n].to_vec(),strands[1][..n].to_vec()];
    let distance = |other:&[shtdna::geom::vec3::V3]| strands[0][..n].iter().zip(other)
        .map(|(a,b)| shtdna::geom::vec3::norm(shtdna::geom::vec3::sub(*a,*b))).sum::<f64>()/n as f64;
    let same = distance(&oriented[1]);
    oriented[1].reverse();
    let reversed = distance(&oriented[1]);
    if same<=reversed {oriented[1].reverse();}
    let oriented_mid = paired_centerline(&oriented).unwrap();
    let alt = analyze_kink(&oriented,DEFAULT_SMOOTHING_WINDOW).unwrap();
    let stats = match shtdna::sht::primitives::analyze_primitives(&oriented,3) {
      Ok(p)=>format!("{:.9},{:.9},{:.9},{:.9},{:.9},{:.9},{:.9}",p.mean_curvature,p.max_curvature,p.median_curvature,p.curvature_sd,p.prominence,p.torsion_abs_mean,p.bend_direction_coherence),
      Err(_)=>"NaN,NaN,NaN,NaN,NaN,NaN,NaN".to_owned(),
    };
    println!("S,{entry_id},{protein_complexed},{n},{},{},{same:.9},{reversed:.9},{},{},{},{:.9},{stats}",
            strands[0].len(),strands[1].len(),reversed<same,alt.kink_present,alt.kink_residue,alt.prominence);
''' + buf[pos:]
pos=buf.index('        let distance_residues =')
buf=buf[:pos]+'''        let alt_loc = nearest_section_residue(&oriented_mid,profile.axis,profile.transverse_frame,
                node.height,node.centroid).unwrap();
        println!("E,{entry_id},{},{alt_loc}",event.node);
''' + buf[pos:]
path.write_text(buf)
# A private working folder keeps hardcoded study paths away from stored results.
for name in ('wrapped','linker-closure'):
    path=source/'bin'/f'{name}.rs'
    path.write_text(path.read_text().replace('../PDB/dataset/hard_dataset/structures/',str(data/'structures')+'/'))
def build(args):
    subprocess.run(['rustc','--edition=2024','-O',*args],cwd=work,check=True)
build(['--crate-name','shtdna','--crate-type=lib','src/lib.rs','-o','libshtdna.rlib'])
for b in ('kink-lineage','wrapped','sequence-sht','analyze','linker-closure'):
    build(['--extern','shtdna=libshtdna.rlib',f'src/bin/{b}.rs','-o',b])
