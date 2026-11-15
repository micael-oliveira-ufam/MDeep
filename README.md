<p align="center">
  <img src="assets/mdeep-logo.png" alt="MDeep logo" width="180">
</p>

<h1 align="center">MDeep</h1>
<p align="center"><b>Automated molecular dynamics tool with the GROMACS package</b></p>

<p align="center">
  Version 2.0.0 · 2026 · last update 2026-11-15<br>
  Developed by Micael Davi Lima de Oliveira<br>
  Faculty of Pharmaceutical Sciences, Federal University of Amazonas (UFAM), Brazil
</p>

<p align="center">
  <a href="README.pt-BR.md">Leia em português</a>
</p>

---

MDeep runs GROMACS molecular dynamics simulations end to end: it cleans and
repairs the structure, assigns protonation states at a chosen pH, builds the
solvated system, equilibrates it, runs production, and produces analyses, a
PDF report, and an interactive 3D viewer. It runs inside Docker, so the same
code works on Windows, Linux, and macOS.

## Features

- **Interaction modes:** protein–ligand, protein–protein, or protein only (apo).
  Ligands are parametrised with GAFF2 and AM1-BCC charges (AmberTools / acpype).
- **Force fields:** AMBER (AMBER99SB-ILDN and others), CHARMM36 (jul2022, protein
  only), OPLS-AA, CHARMM27, and GROMOS variants; several water models; and box
  shapes (dodecahedron, octahedron, cubic, triclinic).
- **Protonation at pH:** pKa values are predicted with **PROPKA 3** (the tool
  used by PDB2PQR), and each titratable residue is assigned a state at the chosen
  pH. The full table is written to `protonacao_propka.tsv`.
- **Structure repair:** missing side-chain heavy atoms are completed with
  PDBFixer; missing loops can be modelled as an experimental option.
- **Ensembles:** NPT (default) or NVT for production.
- **Replicas:** single runs or automated triplicates, queued on the GPU one at a time.
- **Binding free energy:** MM-PBSA and MM-GBSA through gmx_MMPBSA, with per-frame
  convergence and block-averaged standard errors.
- **Analyses:** RMSD, RMSF, radius of gyration, SASA, hydrogen bonds, residue
  contacts with the ligand, PCA (essential dynamics), and a free-energy-like landscape.
- **Report:** a detailed PDF and Markdown report in English or Portuguese, with
  explanations for every chart and the full simulation settings.
- **Web panel:** progress, a live run log, a 3D viewer (NGL) with trajectory
  playback, a time slider, and WebM/MP4 export.
- **Pause and resume:** runs checkpoint and can be resumed after an interruption,
  including a power failure.
- **Download:** all results of a replica (inputs, trajectory, charts, reports,
  logs) as one `.zip`, with a README that records the version.

## Requirements

MDeep needs **Docker**. A **NVIDIA GPU** is optional; without one, simulations
run on the CPU.

| System | Install | Start the panel | GPU |
|---|---|---|---|
| **Windows** 10/11 | Docker Desktop with WSL2 | double-click `iniciar_painel.bat` | NVIDIA driver on Windows |
| **Linux** | Docker Engine; your user in the `docker` group | `./iniciar_painel.sh` | NVIDIA driver + NVIDIA Container Toolkit |
| **macOS** | Docker Desktop | `./iniciar_painel.sh` | not available (CPU only) |

On Apple Silicon the images are x86_64 and run under emulation, which makes the
first build and the simulations slower. On Linux, the panel and simulations run
with your user ID, so result files are not owned by root.

## Quick start

### Web panel (recommended)

```bash
./iniciar_painel.sh          # Linux / macOS
```

```bat
iniciar_painel.bat           :: Windows (or double-click)
```

Open <http://localhost:8787>. The first start builds the Docker images, which
takes a while because GROMACS is compiled from source.

To stop the panel:

```bash
docker stop gromacs-webapp
```

### Command line

```bash
./executar_md.sh /path/to/folder        # Linux / macOS
```

```powershell
.\executar_dinamica.ps1 -Pdb 1AKI       # Windows
```

Parameters are environment variables (Linux/macOS) or PowerShell parameters
(Windows). See the comments at the top of each script.

## Using the panel

1. **Structure:** upload a `.pdb` file or type an RCSB code (e.g. `3HTB`), then
   press *Inspect structure*. The chains and non-water HETATM groups are listed,
   and the starting structure is shown with the ligand in ball-and-stick.
2. **Interaction:** auto-detect, protein–ligand, protein–protein (requires exactly
   two chains), or protein only. Unchecked chains are left out of the simulation.
3. **Preparation:** pH for protonation, completion of missing side chains, and
   the experimental loop modelling.
4. **Simulation:** production ensemble (NPT or NVT), replicas, duration, and the
   advanced force field, water, box, and equilibration parameters.

The interface is in English by default; the **EN / PT** switch at the top changes
the whole interface and the report language.

Results appear under *Simulations*. Each replica shows the starting structure,
the live log, the final structure and trajectory, the charts, and the report.

## Compatibility notes

- **CHARMM36** does not accept ligands in this pipeline. Ligands use GAFF2, which
  belongs to the AMBER family, and there is no consistent parameter set to mix
  it with CHARMM proteins (CHARMM requires CGenFF for ligands). Use CHARMM36 for
  protein-only and protein–protein runs, and AMBER for protein–ligand runs.
- **pH** uses PROPKA 3 pKa predictions with a pH-versus-pKa rule. It is not a
  full constant-pH titration. Disulfide cysteines and the N/C termini keep the
  pdb2gmx defaults.

## Outputs

Each replica has its own folder, `md_<name>/`, containing:

- `relatorio_analise.pdf` and `relatorio_analise.md`: the report.
- `analise/`: the charts (PNG) and the raw XVG data.
- `mmpbsa/`: the binding free energy results (when computed).
- `protonacao_propka.tsv`: pKa values and protonation states.
- `trajetoria_visual.pdb`: a reduced trajectory for the 3D viewer.
- The GROMACS files (`md.tpr`, `md.xtc`, `md.edr`, ...) and `pipeline.log`.

## Pipeline configuration

The pipeline (`run_md.sh`) reads these environment variables:

| Variable | Default | Meaning |
|---|---|---|
| `PDB` | the only `.pdb` in the folder | input structure |
| `MODE` | `auto` | `auto`, `ligand`, `protein-protein`, or `apo` |
| `LIGAND` | auto-detected | 3-letter code of the ligand |
| `CHAINS` | all | comma-separated chains to keep (`-` = no chain ID) |
| `FF` | `amber99sb-ildn` | force field (e.g. `charmm36-jul2022`) |
| `WATER` | `tip3p` | water model |
| `BOX_TYPE` | `dodecahedron` | `dodecahedron`, `octahedron`, `cubic`, `triclinic` |
| `ENSEMBLE` | `npt` | production ensemble: `npt` or `nvt` |
| `PH` | `7.0` | pH for protonation |
| `ADD_SIDECHAINS` | `1` | complete missing side-chain heavy atoms |
| `ADD_LOOPS` | `0` | model missing loops (experimental) |
| `MD_NS`, `NVT_PS`, `NPT_PS` | `1`, `100`, `100` | durations |
| `TEMP`, `PRESS`, `SALT_CONC` | `300`, `1.0`, `0.15` | temperature (K), pressure (bar), NaCl (mol/L) |
| `GPU` | auto-detected | use the GPU (`1`) or CPU (`0`) |
| `REPORT_LANG` | `en` | report language: `en` or `pt` |

## Repository layout

| Path | Contents |
|---|---|
| `Dockerfile` | GROMACS 2025.5 (CUDA) plus AmberTools, acpype, gmx_MMPBSA, PDBFixer, OpenMM, PROPKA, MDAnalysis |
| `run_md.sh` | the pipeline (entry point of the container) |
| `reparar_pdb.py` | structure repair and pH protonation |
| `analise_md.py` | charts, Markdown report, and PDF report |
| `combinar_gro.py` | merges protein and ligand coordinates |
| `webapp/` | the web panel (Flask server and static interface) |
| `webapp/versao.json` | version, year, and last update |
| `charmm36-jul2022.ff/` | CHARMM36 force field files |
| `iniciar_painel.*`, `executar_*` | launchers for each system |
| `assets/mdeep-logo.png` | official logo |

## Citing MDeep and the methods

MDeep wraps the following tools. Please cite them, along with MDeep, when you
publish results:

- **GROMACS:** Abraham et al., *SoftwareX* 1–2:19–25, 2015.
- **AMBER99SB-ILDN:** Lindorff-Larsen et al., *Proteins* 78:1950–1958, 2010.
- **CHARMM36:** Huang & MacKerell, *J Comput Chem* 34:2135–2145, 2013.
- **GAFF:** Wang et al., *J Comput Chem* 25:1157–1174, 2004; **AM1-BCC:** Jakalian et al., *J Comput Chem* 21:132–146, 2000.
- **PROPKA 3:** Olsson et al., *J Chem Theory Comput* 7:525–537, 2011; Søndergaard et al., *J Chem Theory Comput* 7:2284–2295, 2011.
- **PDBFixer / OpenMM:** Eastman et al., *PLoS Comput Biol* 13:e1005659, 2017.
- **gmx_MMPBSA:** Valdés-Tresanco et al., *J Chem Theory Comput* 17:6281–6291, 2021.
- **PCA:** Amadei, Linssen & Berendsen, *Proteins* 17:412–425, 1993.

## Limitations

- Results depend on the force field, the protonation model, and simulation time.
  Short production runs sample mainly local motion.
- Contact counts and MM-PBSA/MM-GBSA values are estimates, not measurements.
- The Linux and macOS workflows are implemented, but the full workflow has been
  validated only on Windows with an NVIDIA GPU.

## Author and license

Developed by **Micael Davi Lima de Oliveira**, Faculty of Pharmaceutical Sciences,
Federal University of Amazonas (UFAM), Brazil.

The CHARMM36 force field files are distributed by the MacKerell Lab and are
subject to their own terms; check them before redistributing this repository.
