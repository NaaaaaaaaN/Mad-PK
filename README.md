# Mad-PK

Multi-condition probing assisted detection of pseudoknotted RNA structure.

---

## Prerequisites

[Miniconda](https://docs.conda.io/en/latest/miniconda.html) must be installed on your system.

---

## Installation

### 1. Clone the repository and set up the environment

```bash
git clone git@github.com:NaaaaaaaaN/Mad-PK.git
cd Mad-PK
conda env create -f conda-env.yml
conda activate Mad-PK
```

### 2. Install the package

**Linux and macOS (x64)**

```bash
pip install -e .
```

**macOS (ARM64 / Apple Silicon)**

VARNA is not available as a Python package on ARM64. Follow these steps:

1. Open `pyproject.toml` and remove `"varna"` from the dependencies list.
2. Install the package:
   ```bash
   pip install -e .
   ```
3. Download `VARNAv3-93.jar` from the [VARNA downloads page](https://varna.lisn.upsaclay.fr/index.php?lang=en&page=downloads&css=varna).
4. Create a folder named `varna` and place `VARNAv3-93.jar` inside it.
5. Move the `varna` folder into your Conda environment's `lib` directory:
   ```
   miniconda3/envs/Mad-PK/lib/varna/
   ```

---

## Input files

### With replicate probing data

~~~
project/
   └── input_data/
            ├── condition1/
            │       ├── rep1/
            │       │    └── *.map or *.shape + *.fasta
            │       ├── rep2/
            │       │    └── *.map or *.shape + *.fasta
            │       └── repN/
            │            └── *.map or *.shape + *.fasta
            └── condition2/
                    ├── rep1/
                    │    └── *.map or *.shape + *.fasta
                    ├── rep2/
                    │    └── *.map or *.shape + *.fasta
                    └── repN/
                         └── *.map or *.shape + *.fasta


~~~

### Without replicate probing data

~~~
project/
   └── input_data/
            ├── condition1/
            │       └── *.map or *.shape + *.fasta
            └── condition2/
                    └── *.map or *.shape + *.fasta


~~~

## Usage

```bash
Mad_PK -h
```
### Examples

Basic modelling (default settings, no validated pseudoknot, no figure output) with replicate probing data:
```bash
Mad_PK -data_folder input_data -noPK condition1 -PK condition2
```

Basic modelling (default settings, no validated pseudoknot, no figure output) without replicate probing data:
```bash
Mad_PK -data_folder input_data -noPK condition1 -PK condition2 -multireplicate False
```

### Required arguments

| Argument | Description |
|---|---|
| `-data_folder` | Path to the folder containing all probing data. |
| `-noPK` | Folder containing probing data generated under conditions **unfavorable** to pseudoknot formation. |
| `-PK` | Folder containing probing data generated under conditions **favorable** to pseudoknot formation. |

### Optional arguments

| Argument | Default | Description |
|---|---|---|
| `-output_folder` | `results` | Path to the folder where output files will be saved. |
| `-probe` | `SHAPE` | Probing reagent used in experiments. Options: `SHAPE`, `DMS`. |
| `footprint_filter` | `False` | Set to `True` to consider only candidate pseudoknots that contain at least one nucleotide identified by footprinting analysis. |
| `-dgm` | `1.8` | SHAPE slope (Deigan strategy). |
| `-dgb` | `-0.6` | SHAPE intercept (Deigan strategy). |
| `-diff_threshold` | `0.1` | Threshold on the absolute difference in reactivity values between conditions, used for footprinting analysis. |
| `-corr_threshold` | `0.6` | Spearman correlation threshold for data quality verification. |
| `-figure` | `False` | Set to `True` to generate `.VARNA` files, including a `*_footprint.VARNA` file with footprinting signal highlighted, and another one without. |
| `-min_helix` | `3` | Minimum length of a pseudoknot. |
| `-data_clean` | `True` | Whether to clean the probing data. Set to `False` to disable. |
| `-multireplicate` | `True` | Set to `False` if replicate probing data is not available. |
| `-maxbpspan` | `None` | Maximum base pair span. |
| `-temperature` | `37` | Temperature of `-PK` probing data in Celsius, used for energy parameter rescaling. |
| `-pk_constraint` | `None` | Validated pseudoknot coordinates, each pseudoknot is given as [[strand_1], [strand_2]], example for two pseudoknots: "[[[1,2,3],[10,11,12]], [[22,23,24],[54,55,56]]]". |
| `-energy_threshold` | `80` | Percentile (0–100) of the Turner 2004 parameter distribution used to set the energy threshold for selection. |
| `-pf_scale` | `1.07` | Partition function scale factor (range: 1.0–1.2). |

### Full usage reference

```
usage: Mad_PK [-h] -data_folder DATA_FOLDER -noPK NOPK -PK PK [-output_folder OUTPUT_FOLDER] [-probe PROBE] [-footprint_filter FOOTPRINT_FILTER]
              [-dgm DGM] [-dgb DGB] [-diff_threshold DIFF_THRESHOLD] [-corr_threshold CORR_THRESHOLD] [-figure FIGURE] [-min_helix MIN_HELIX]
              [-data_clean DATA_CLEAN] [-multireplicate MULTIREPLICATE] [-maxbpspan MAXBPSPAN] [-temperature TEMPERATURE]
              [-pk_constraint PK_CONSTRAINT] [-energy_threshold ENERGY_THRESHOLD] [-pf_scale PF_SCALE]


```

