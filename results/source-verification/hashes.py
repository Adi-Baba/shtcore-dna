"""Digest inputs separately from scientific results. Paths relative to shtdna-core."""
from pathlib import Path
import hashlib

data=Path('../PDB/dataset/hard_dataset')
def write(name,paths):
    with (Path('results/source-verification')/name).open('w') as f:
        for p in sorted(paths):
            with p.open('rb') as raw:
                f.write(hashlib.file_digest(raw,'sha256').hexdigest()+'  '+str(p)+'\n')
write('sources.sha256',[
    *Path('../SHT_DNA').glob('*.pdf'),*data.glob('*metadata.json'),data/'download_log.txt',
    data.parent/'filter_and_prepare.py',data.parent/'create_nonredundant_set.py',
    *Path('src').rglob('*.rs'),Path('Cargo.toml'),Path('Cargo.lock'),
    Path('scripts/hard_apex_cohort.py'),Path('scripts/incremental_validity_analysis.py'),
    Path('scripts/kink_lineage_analysis.py'),Path('results/external-dna-duplex-benchmark.csv')])
write('coordinates.sha256',list((data/'structures').glob('*.cif')))
