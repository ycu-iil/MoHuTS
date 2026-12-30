# MoHuTS

MoHuTS (Multi-objective Humanization Tree Search) extends
[ChemTSv3](https://github.com/molecule-generator-collection/ChemTSv3)
for antibody humanization. It uses Monte Carlo tree search to evaluate paired
heavy and light chains for humanness, predicted thermal stability, CDR structural
similarity and aggregation propensity.

## Paper

Kiichi Yoshimura, Satoru Fujii, Shoichi Ishida, Hiroki Shirai and Kei Terayama.
*MoHuTS: Developability-Aware Antibody Humanization Using Multi-Objective Tree Search*.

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
evaluates five distinct VH/VL pairs. Run it from the repository root.

```bash
export OASIS_DB_PATH=/absolute/path/to/OASis_9mers_v1.db
env -u PYTHONPATH python -m chemtsv3.cli.generation \
  -c config/humanize_pertuzumab_ab2_cdr_5gen.yaml
```

For another antibody, copy the example YAML and set `root` to a
[two-record FASTA file](sandbox/start_parental_pertuzumab.fa) with VH first
and VL second. Set `reward_args.start_mouse_vh` and `reward_args.start_mouse_vl`
to the same sequences.

## Results

The example creates a timestamped directory under
`generation_results/test_official_oasis_tm_cdr_aggrescan_pertuzumab/`.
It contains the configuration, log, plots and a CSV file with one row per
unique pair. The CSV records the sequences (`key`, formatted as `VH|VL`),
the combined `reward` and the four [component scores](docs/development.md#additional-settings-and-output-details).

## Citation

Please cite the [MoHuTS paper](#paper) and the methods you use from
[ChemTSv3](https://github.com/molecule-generator-collection/ChemTSv3#how-to-cite),
[BioPhi/Sapiens/OASis](https://github.com/Merck/BioPhi),
[AbLang2](https://github.com/oxpig/AbLang2#citation),
[ImmuneBuilder/ABodyBuilder2](https://github.com/oxpig/ImmuneBuilder#citing-this-work)
and [AGGRESCAN](https://doi.org/10.1186/1471-2105-8-65).

## License

The code and documentation are licensed under the [MIT License](LICENSE).
The [Tm prediction model](transition/ablang2_tm_lgbm.pkl.license) (`transition/ablang2_tm_lgbm.pkl`)
is licensed separately under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/).

Third-party software, databases and model weights retain their respective licenses.
