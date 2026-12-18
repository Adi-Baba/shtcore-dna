# Atomistic trajectory candidate audit

Audit date: 2026-11-19. This is a candidate-source audit, not a trajectory
validation. The archive must pass the Rust C4′ adapter before any SHT result is
allowed.

The public DataCite records were also queried directly. Both records expose a
York landing-page URL, archive MIME type/size, and CC-BY rights, but neither
contains an alternate `contentUrl` or mirror. This rules out a metadata-only
alternate download path; it does not establish that either archive contains
C4′ coordinates.

Direct access was re-probed on 2026-11-19 with repository file URLs for all
three York archives. Each returned HTTP 403 with an HTML Cloudflare challenge
(5.6–5.7 KB), including the 480-MB IHF tar. No archive bytes were obtained;
therefore no adapter attempt or SHT result is allowed.

## York all-atom plectoneme dataset

The University of York also deposits **Plectoneme simulations** (DOI
`10.15124/fd0eb563-9a9f-4c0d-82dc-27a4bf071660`) as
`simulation_trajs_and_inputs.tar.gz`. The record describes all-atom linear
supercoiled-DNA simulations and links them to the 2024 single-molecule/
optical-magnetic-tweezers study. The archive is listed as 2.09 GB and CC BY.
A direct header probe of the repository file
(`/portal/files/101048762/simulation_trajs_and_inputs.tar.gz`) returned HTTP
403/Cloudflare in this environment. The archive has therefore not been
downloaded or inspected; its C4' atom content, sequence labels, model
ordering, linking-number/force metadata, and trajectory format remain
unverified. It is a higher-priority candidate for the plectoneme comparison,
but it cannot be passed to SHT on the basis of the landing page alone.

## York AMBER dataset

The University of York deposits **Simulations of Linear Supercoiled DNA**
(DOI `10.15124/6e19b09d-04cd-4472-b448-e4e18d2a6024`) as
`SimDataBase.tar.gz`. The dataset page reports an atomistic simulation archive;
the linked paper's supplementary methods specify a 300-bp sequence surrounded
by 2 fixed-end and 60 mobile-end GC buffer base pairs (362 bp total), σ = 0,
±0.02, ±0.04, ±0.06, ±0.08, ±0.1, and tensions of 0, 0.3, 0.7, and 1 pN.
Those conditions match the fixed-sequence/fixed-superhelical-density/fixed-
force handoff needed by this project.

The archive is listed as 619 MB by DOI metadata (the repository page displays
8.61 GB for the expanded file). A direct download probe in this environment
returns HTTP 403 from the repository's Cloudflare challenge. Therefore the
archive contents, coordinate format, C4′ atom presence, and per-model residue
ordering remain **unverified**. We do not classify it as a usable C4′
trajectory until a successful download and adapter run occur.

## York IHF minicircle dataset

The York repository also exposes **Simulations of supercoiled minicircles
bound to IHF** (DOI `10.15124/dfc206ca-f6e1-43af-b677-8dd316d3dcf0`) as
`SupercoiledIHF_MD.tar` (480 MB). The associated paper describes one fixed
336-bp sequence, six topoisomers (`ΔLk = -2 … +3`), and independent replicas
with and without IHF. This makes it a useful protein/bending-vs-supercoiling
candidate. The archive was not downloaded in this environment; C4′ atom
presence, model ordering, and a force-field/force metadata handoff remain
unverified. Representative PDBs or paper figures cannot substitute for the
trajectory gate.

## Public oxDNA trajectory archives (rejected for the C4′ gate)

The newer Zenodo record `10.5281/zenodo.16423113` exposes a downloadable
`oxDNA-simulation_ver2.zip` (2.0 GB) for negatively supercoiled plasmid
trajectories. The related earlier record `10.5281/zenodo.14082680` exposes an
`oxDNA-simulation.zip` (781 MB) with the same class of supplementary
simulations. These are useful leads because they provide actual supercoiling
trajectories, but oxDNA stores coarse-grained nucleotide sites, not atom-
labelled C4′ coordinates. The current adapter must reject them. A future
coarse-grained route would require a separately validated mapping to C4′-like
frames, with sequence/order, condition, and uncertainty tests; no such mapping
is silently inferred here.

## Required next action

Obtain the York plectoneme archive first (or the AMBER/IHF archive if one
becomes available) through the repository page or an author/institution mirror,
inspect its topology/coordinate files, and convert only if the source has
actual atom-labeled C4′ coordinates with invariant base identity/order. AMBER
atomistic coordinates are promising, but the adapter—not the paper description—
is the authority.

Sources:

- <https://pure.york.ac.uk/portal/en/datasets/plectoneme-simulations/>
- <https://doi.org/10.15124/fd0eb563-9a9f-4c0d-82dc-27a4bf071660>
- <https://api.datacite.org/dois/10.15124/fd0eb563-9a9f-4c0d-82dc-27a4bf071660>
- <https://pure.york.ac.uk/portal/en/datasets/simulations-of-linear-supercoiled-dna/>
- <https://doi.org/10.15124/6e19b09d-04cd-4472-b448-e4e18d2a6024>
- <https://api.datacite.org/dois/10.15124/6e19b09d-04cd-4472-b448-e4e18d2a6024>
- <https://journals.aps.org/prl/supplemental/10.1103/PhysRevLett.134.038403/SM_v2.pdf>
- <https://zenodo.org/records/16423113>
- <https://zenodo.org/records/14082680>
- <https://pure.york.ac.uk/portal/en/datasets/simulations-of-supercoiled-minicircles-bound-to-ihf/>
- <https://doi.org/10.15124/dfc206ca-f6e1-43af-b677-8dd316d3dcf0>
