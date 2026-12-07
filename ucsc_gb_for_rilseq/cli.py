import argparse

from .utils import load_config
from . import pipeline

STEPS = {
    "all": pipeline.build_hub,
    "hub-files": pipeline.step_hub_files,
    "genes": pipeline.step_genes,
    "chimeras": pipeline.step_chimeras,
    "chimeras-fragments": pipeline.step_chimeras_fragments,
    "fragments": pipeline.step_fragments,
}


def main():
    parser = argparse.ArgumentParser(prog="ucsc-rilseq",
                                     description="Build a UCSC Genome Browser track hub from RIL-seq data.")
    parser.add_argument("step", choices=STEPS,
                        help="which part to run ('all' runs every step in order)")
    parser.add_argument("config", help="path to the YAML config file")
    parser.add_argument("--keep_temp", action="store_true", help="do not delete the temporary files")
    args = parser.parse_args()

    STEPS[args.step](load_config(args.config), delete_temp=not args.keep_temp)


if __name__ == "__main__":
    main()
