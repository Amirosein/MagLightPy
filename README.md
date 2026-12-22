# MagLightPy

**MagLightPy** is a Python command-line tool for constructing cosmological light-cones from Magneticum simulations. It generates light-cone catalogs of halos, galaxies, black holes, and stars, and supports optional statistical analysis and the preparation of X-ray and projected map products using external tools.

## Features

- Construction of cosmological light-cones from Magneticum/Gadget simulation data.
- Generation of halo, galaxy, black-hole, and stellar catalogs.
- Configurable light-cone geometry, redshift range, and opening angle.
- Optional two-point correlation function (2PCF) calculations.
- Preparation of PHOX and SMAC parameter files and job scripts.
- Generation and visualization of light-cone geometry and catalog distributions.

## Requirements

- Python ≥ 3.11
- NumPy
- SciPy
- Astropy
- Matplotlib
- [g3read](https://github.com/aragagnin/g3read)
- TreeCorr

PHOX, SMAC, and Slurm are external tools and are only required for the corresponding optional processing workflows.

## Installation

Clone the repository:

```bash
git clone https://github.com/Amirosein/MagLightPy.git
cd MagLightPy
```

Install MagLightPy and its Python dependencies:

```bash
pip install .
```

After installation, the command-line application is available as:

```bash
maglightpy
```

## Configuration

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
| `[catalogs]`   | Selection of object catalogs to generate and the minimum halo mass.                                    |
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

In `[lightcone]`, set the desired redshift range, opening angle, line-of-sight axis, and random seed.

In `[catalogs]`, enable the object components you want to process:

- `clusters`: halos and clusters.
- `galaxies`: subhalos and galaxies.
- `bhs`: black holes.
- `stars`: stars.

Set `two_pcf = true` to enable two-point correlation function calculations.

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

## Usage

Run MagLightPy using the example configuration:

```bash
maglightpy --config config/parameters.toml
```

You can also provide a configuration file from another location:

```bash
maglightpy --config /path/to/your/parameters.toml
```

To enable additional diagnostic output, use:

```bash
maglightpy --config config/parameters.toml --debug
```

If no configuration path is provided, MagLightPy looks for `config/parameters.toml` in the project directory.

## Output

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
- Available summed map products in FITS format.

## License

This project is distributed under the MIT License. See [LICENSE](LICENSE) for details.
