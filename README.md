# MagLightPy

[![PyPI version](https://img.shields.io/pypi/v/maglightpy)](https://pypi.org/project/maglightpy/)

**MagLightPy** is a Python command-line tool for constructing cosmological light-cones from cosmological simulations. It is based on an original IDL implementation developed by Prof. Klaus Dolag at the University Observatory Munich (USM). The current Python implementation generates light-cone catalogs of clusters, galaxies, black holes, and stars, and supports optional statistical analysis and the preparation for the projected map products using [SMAC](https://gitlab.lrz.de/AstroCodes/smac)/PHOX.

For questions or further information: Amirhossein Masoudnezhad [amirhos.masoudnezhad@studio.unibo.it](mailto:amirhos.masoudnezhad@studio.unibo.it) ([personal page](https://amirosein.github.io/))

### Table of Contents

- [Project Features](#project-features)
- [Requirements and Dependencies](#requirements-and-dependencies)
- [Installation Guide](#installation-guide)
- [Running MagLightPy](#running-maglightpy)
- [Configuration and Parameters](#configuration-and-parameters)
  - [Main parameters to configure](#main-parameters-to-configure)
  - [Map configuration](#map-configuration)
- [Output Products and Examples](#output-products-and-examples)
  - [Sample outputs](#sample-outputs)
- [License](#license)

## Project Features

- Construction of cosmological light-cones from Magneticum/Gadget simulation data.
- Generation of cluster, galaxy, black-hole, and stellar catalogs.
- Configurable light-cone geometry, redshift range, and opening angle.
- Optional two-point correlation function (2PCF) calculations.
- Preparation of PHOX and SMAC parameter files and job scripts.
- Generation and visualization of light-cone geometry and catalog distributions.

## Requirements and Dependencies

- Python ≥ 3.11
- NumPy
- SciPy
- Astropy
- Matplotlib
- [g3read](https://github.com/aragagnin/g3read)
- TreeCorr

PHOX, SMAC, and Slurm are external tools and are only required for the corresponding optional processing workflows.

## Installation Guide

### Option 1: Install from PyPI (Recommended)

Install MagLightPy directly from PyPI:

```bash
pip install maglightpy
```

This installs MagLightPy and its required Python dependencies.

### Option 2: Install from GitHub

Clone the repository:

```bash
git clone https://github.com/Amirosein/MagLightPy.git
cd MagLightPy
```

Install MagLightPy and its Python dependencies:

```bash
pip install .
```

## Running MagLightPy

After installation, the command-line application is available as:

```bash
maglightpy
```

To run MagLightPy with your configuration file:

```bash
maglightpy --config /path/to/your/parameters.toml
```

Use `--debug` to enable additional diagnostic output:

```bash
maglightpy --config /path/to/your/parameters.toml --debug
```

If no configuration path is provided, MagLightPy looks for `config/parameters.toml` in the project directory.

## Configuration and Parameters

MagLightPy is configured through a TOML file. Users must provide their own TOML configuration file. It can be stored anywhere on their system; it does not need to be inside the MagLightPy repository. An example configuration is provided in:

```text
config/parameters.toml
```

Before running the pipeline, create or edit a configuration file and adjust the parameters according to your simulation and analysis requirements.

The configuration file contains seven sections:

| Section        | Description                                                                                            |
| -------------- | ------------------------------------------------------------------------------------------------------ |
| `[simulation]` | Simulation properties, input data directories, snapshot list, and output location.                     |
| `[cosmology]`  | Cosmological parameters, including the Hubble parameter and matter and dark-energy density parameters. |
| `[lightcone]`  | Light-cone geometry, redshift range, opening angle, line-of-sight direction, and random seed.          |
| `[catalogs]`   | Selection of object catalogs to generate and the minimum cluster mass.                                 |
| `[overwrite]`  | Options for retrieving simulation parameters automatically from group catalogs or snapshots.           |
| `[processing]` | Optional PHOX and SMAC processing settings and executable paths.                                       |
| `[maps]`       | Map type and its associated parameters.                                                                |

### Main parameters to configure

In the `[simulation]` section, specify the locations of your simulation data:

- `groups_directories`: directory containing the simulation group catalogs.
- `snapshots_directories`: directory containing the simulation snapshots.
- `snaps_list`: snapshot list used to select simulation outputs.
- `box` and `res`: simulation box and resolution identifiers.
- `output_root`: directory where the generated products will be stored.

In `[cosmology]`, specify the cosmological parameters of your simulation. The `w_param` parameter accepts either a constant numerical value or a path to a table describing the redshift dependence of the dark-energy equation-of-state parameter.

In `[lightcone]`, specify the redshift range, opening angle, line-of-sight axis, and random seed. Set `nthreads` to control the number of threads used for parallel snapshot and group catalog reading, as well as 2PCF computations.

In `[catalogs]`, enable the object components you want to process:

- `clusters`: halos/clusters.
- `galaxies`: subhalos/galaxies.
- `bhs`: black holes.
- `stars`: stars.

Set `two_pcf = true` to enable two-point correlation function calculations.

In `[overwrite]`, set `ow_from = "SN"` to retrieve simulation parameters from snapshots or `ow_from = "GR"` to retrieve them from group catalogs.

### Safe starting configuration

The following settings are suitable for an initial catalog-generation run:

```toml
[overwrite]
overwrite = false

[processing]
run_phox = false
run_smac = false
```

These settings disable automatic parameter retrieval for PHOX/SMAC processing. Make sure the required simulation paths, cosmological parameters, and snapshot list are correctly specified.

### Map configuration

If you want to generate SMAC parameter files, select exactly one map configuration under `[maps]`.

For example, the following configuration selects the thermal Sunyaev–Zel'dovich (tSZ) map:

```toml
[maps.tsz]
map_id = 0
mdist = 1
msub = 1
mtype = 7
```

Other example configurations are included in `parameters.toml`, such as kSZ, mass, electron density, and related maps. Only one map subsection should be active at a time.

**Note:** MagLightPy prepares PHOX and SMAC parameter files and job scripts. It does not execute these external programs or submit jobs to Slurm automatically.

## Output Products and Examples

All run products are organized under:

```text
<output_root>/<box>/<res>/<seed>/
```

Depending on the enabled options, outputs include:

- Light-cone catalogs for the selected object components.
- Light-cone geometry data and visualizations.
- Catalog coordinate distributions and plots.
- Two-point correlation function data and plots.
- PHOX and SMAC parameter files and job scripts.
- Available summed map products in FITS and PNG formats.

### Sample outputs

The following figures illustrate some of the products generated by MagLightPy from Magneticum simulations.

**Light-cone geometry**

<img src="docs/images/LightCone.png" width="650">

**Angular distribution of objects:**
The angular distribution of objects in the constructed light-cone.

<img src="docs/images/polar.png" width="650">

**Thermal Sunyaev–Zel'dovich map:**
Example of a projected tSZ map generated using SMAC, with cluster positions overlaid.

<img src="docs/images/Smac_TSZ_o.png" width="650">

## License

This project is distributed under the MIT License. See [LICENSE](LICENSE) for details.
