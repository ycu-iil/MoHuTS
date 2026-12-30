# MoHuTS

Multi-objective Humanization Tree Search (MoHuTS)
for antibody humanization and developability optimization.

[Paper](https://doi.org/10.64898/2026.11.24.768826) |
[Study configurations](docs/reproduction.md) |
[Results](#results) |
[Installation](#installation)

MoHuTS extends [ChemTSv3](https://github.com/molecule-generator-collection/ChemTSv3)
and uses Monte Carlo tree search to evaluate paired heavy and light chains for
humanness, predicted thermal stability, CDR structural similarity and aggregation
propensity.

## Installation

These commands install MoHuTS on Linux with Conda and the CPU build of PyTorch.

```bash
git clone https://github.com/ycu-iil/MoHuTS.git
cd MoHuTS
conda create -n chemtsv3-antibody-full -c conda-forge -c bioconda \
  python=3.11 pip openmm=8.5.1 pdbfixer anarci hmmer
conda activate chemtsv3-antibody-full
unset PYTHONPATH
python -m pip install torch==2.5.1 --index-url https://download.pytorch.org/whl/cpu
python -m pip install -r requirements-full.txt
python -m pip check
```

Follow the [installation guide](docs/installation.md) to prepare the model
weights and the [OASis v1 database](https://zenodo.org/records/5164685)
(about 22 GB uncompressed).

## Usage

The [Pertuzumab example](config/humanize_pertuzumab_ab2_cdr_5gen.yaml)
evaluates five distinct VH/VL pairs to check the installation. Run it from
the repository root. The example leaves the random seed unset.

```bash
export OASIS_DB_PATH=/absolute/path/to/OASis_9mers_v1.db
env -u PYTHONPATH python -m chemtsv3.cli.generation \
  -c config/humanize_pertuzumab_ab2_cdr_5gen.yaml
```

To use another parent, copy the example YAML and change the path after
`root: &parent` to a [two-record FASTA file](sandbox/start_parental_pertuzumab.fa)
with VH first and VL second. Keep `parent_fasta: *parent` so the search
and scoring code read the same file. Choose separate output directories.

## Reproducing the study

The study ran five searches per antibody, each with a budget of 3,000
distinct VH/VL pairs. Each linked YAML file contains the seed for run 1.
With `OASIS_DB_PATH` set as above, run the chosen YAML from the repository
root. For example, this command starts the first Pertuzumab search.

```bash
env -u PYTHONPATH python -m chemtsv3.cli.generation -c config/study/pertuzumab.yaml
```

For runs 2–5, copy the antibody's YAML, change only the top-level `seed`
to the value in the corresponding column and run the command with the
copied file's path after `-c`.

| Antibody | Run 1 | Run 2 | Run 3 | Run 4 | Run 5 |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Certolizumab](config/study/certolizumab.yaml) | 1777652079 | 2026091205 | 2026091210 | 2026091215 | 2026091220 |
| [Pertuzumab](config/study/pertuzumab.yaml) | 1778352755 | 2026091203 | 2026091208 | 2026091213 | 2026091218 |
| [Bevacizumab](config/study/bevacizumab.yaml) | 1778308048 | 2026091202 | 2026091207 | 2026091212 | 2026091217 |
| [Omalizumab](config/study/omalizumab.yaml) | 1778306206 | 2026091201 | 2026091206 | 2026091211 | 2026091216 |
| [Eculizumab](config/study/eculizumab.yaml) | 1778388286 | 2026091204 | 2026091209 | 2026091214 | 2026091219 |

See the [reproduction guide](docs/reproduction.md) for the parental FASTA
files, scoring conditions and limits of exact replay.

## Results

The example creates a timestamped directory under
`generation_results/test_official_oasis_tm_cdr_aggrescan_pertuzumab/`.
It contains the configuration, log, plots and a CSV file with one row per
unique pair. The CSV records the sequences (`key`, formatted as `VH|VL`),
the combined `reward` and the four [component scores](docs/development.md#additional-settings-and-output-details).

## Citation

Yoshimura K, Fujii S, Ishida S, Terayama K.
[**MoHuTS: Developability-Aware Antibody Humanization Using Multi-Objective Tree Search**](https://doi.org/10.64898/2026.11.24.768826).
*bioRxiv* (2026).

```bibtex
@article{Yoshimura2026MoHuTS,
  author  = {Yoshimura, Kiichi and Fujii, Satoru and Ishida, Shoichi and Terayama, Kei},
  title   = {{MoHuTS}: Developability-Aware Antibody Humanization Using Multi-Objective Tree Search},
  journal = {bioRxiv},
  year    = {2026},
  doi     = {10.64898/2026.11.24.768826},
  url     = {https://doi.org/10.64898/2026.11.24.768826}
}
```

## References

Please also cite the methods you use.

- [ChemTSv3](https://github.com/molecule-generator-collection/ChemTSv3#how-to-cite)
- [BioPhi/Sapiens/OASis](https://github.com/Merck/BioPhi)
- [AbLang2](https://github.com/oxpig/AbLang2#citation)
- [ImmuneBuilder/ABodyBuilder2](https://github.com/oxpig/ImmuneBuilder#citing-this-work)
- [AGGRESCAN](https://doi.org/10.1186/1471-2105-8-65)

## License

The code and documentation are licensed under the [MIT License](LICENSE).
The [Tm prediction model](transition/ablang2_tm_lgbm.pkl.license) (`transition/ablang2_tm_lgbm.pkl`)
is licensed separately under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/).

Third-party software, databases and model weights retain their respective licenses.
