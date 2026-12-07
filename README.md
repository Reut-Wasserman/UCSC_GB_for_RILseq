# UCSC_GB_for_RILseq

Generate UCSC Genome Browser tracks from RIL-seq data.

## Description

<!-- Describe what the tool does, what input it takes (e.g. RIL-seq chimeric
fragments / S-chimeras tables) and what it produces (e.g. BED / bigBed /
interact tracks for the UCSC Genome Browser). -->

## Installation

```bash
pip install git+https://github.com/Reut-Wasserman/UCSC_GB_for_RILseq.git
```

Or, from a local clone (`-e` = editable, code changes take effect without reinstalling):

```bash
git clone https://github.com/Reut-Wasserman/UCSC_GB_for_RILseq.git
cd UCSC_GB_for_RILseq
python -m venv .venv
# Windows: .venv\Scripts\activate    Linux/macOS: source .venv/bin/activate
pip install -e .
```

## Usage

```bash
ucsc-rilseq <step> <config.yaml> [--keep_temp]
```

| step                 | what it creates                                          |
|----------------------|----------------------------------------------------------|
| `all`                | every step below, in order                               |
| `hub-files`          | `hub.txt`, `genomes.txt`, `description.html`, `trackDb.txt` |
| `genes`              | genes track (bigGenePred) + search index                 |
| `chimeras`           | RNA1-RNA2 chimeras tracks                                |
| `chimeras-fragments` | chimeras fragments tracks (submits SLURM jobs)           |
| `fragments`          | single-fragment bigWig tracks (RIL-seq and RNA-seq)      |

`--keep_temp` keeps the intermediate files (BED etc.) instead of deleting them.

From Python, each part can also be called directly:

```python
from ucsc_gb_for_rilseq import load_config, step_chimeras

config = load_config("config.yaml")
step_chimeras(config)
```

## Input

<!-- Describe the expected input file format (columns, example lines). -->

## Output

<!-- Describe the output files and how to load them into the UCSC Genome Browser. -->

## Citation

<!-- If you use this tool, please cite: ... -->

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file.
