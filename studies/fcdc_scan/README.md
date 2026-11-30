# Parameter scans

`plot_scan.py` compares samples that differ in one model parameter. It reads the `Hists.pkl` and `Meta.pkl` files written by `run_model` and makes:

| Plot | Content |
|---|---|
| `distributions` | jet substructure and event-level distributions, with ratios to the reference sample |
| `chain` | mean shift vs the reference along the jet collections (dark partons, dark hadrons, their stable and visible descendants, reco jets) |
| `collections` | distributions of constituent count, girth and Lund multiplicity per jet collection |
| `lund` | shift of the mean primary Lund multiplicity vs the k<sub>T</sub> threshold, for dark-parton and reco jets |
| `trends` | means vs the varied parameter, one line per group; the per-jet r<sub>inv</sub> is shown with its prediction from the metadata |

Each plot also writes its numbers to a CSV file, and `summary.csv` lists the means for every selected sample.

## Usage

```bash
source init.sh
python studies/fcdc_scan/plot_scan.py --samples <sample directory> --outdir <output directory> \
    --vary pvector --ref 0.333 --fix spectrum=fcdc mpi_over_scale=1.7
```

| Option | Use |
|---|---|
| `--vary` | varied parameter: any metadata key, or a derived one (`mpi_over_scale`) |
| `--ref` | reference value of the varied parameter; needed for all plots except `trends` |
| `--fix` | select samples: `key=value`, or `key=value1,value2,...` for several values |
| `--per` | repeat the comparison for each value of another parameter, e.g. `--vary spectrum --ref fcdc --per mpi_over_scale` |
| `--group` | `trends`: one line per combination of these parameters |
| `--plots` | plots to make; default: all comparison plots with `--ref`, `trends` without |
| `--vline` | `trends`: vertical lines at these values of the varied parameter |

## FCDC Λ / probVector scan

The samples are defined in [configs/model_fcdc_scan.py](../../configs/model_fcdc_scan.py). They are generated with `run_fcdc_models.py`, and `make_plots.sh` makes all plots of the study:

```bash
source init.sh
python run_fcdc_models.py --config-name configs/model_fcdc_scan.py --args "--steps all --events 10000" --outdir <sample directory> --nproc 12
studies/fcdc_scan/make_plots.sh <sample directory> <output directory>
```
