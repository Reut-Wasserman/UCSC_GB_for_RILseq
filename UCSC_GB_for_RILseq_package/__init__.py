from UCSC_GB_for_RILseq_package.utils import load_config
import argparse
from UCSC_GB_for_RILseq_package.create_UCSC_files import print_track_DB_file, write_hub_files
from UCSC_GB_for_RILseq_package.create_data_files import (
    create_genome_files, create_chimeras_files, create_chimeras_fragments_files, create_all_fragments_files)
import os


# drwxr-sr-x: owner rwx, group/others r-x (x is needed so the web server can
# enter the directory), plus the setgid bit so new files keep the lab group.
DIR_PERMISSIONS = 0o2755

HUB_SUBDIRS = (
    "RNA1_RNA2_chimeras",
    "RNA1_RNA2_chimeras/chimeras_fragments",
    "single_fragments",
    "single_fragments/RILseq",
    "single_fragments/RNAseq",
)


def create_hub_directories(base_path, project_name):
    hub_dir = os.path.join(base_path, project_name)
    project_dir = os.path.join(hub_dir, project_name)
    for d in [hub_dir, project_dir] + [os.path.join(project_dir, s) for s in HUB_SUBDIRS]:
        os.makedirs(d, exist_ok=True)
        os.chmod(d, DIR_PERMISSIONS)
    return project_dir


def build_hub(config, delete_temp=True):
    scripts_path = config["scripts_path"]
    chrom_sizes_file = config["chrom_sizes_file"]
    experiments = config["experiments"]
    replicates = config["replicates"]

    project_dir = create_hub_directories(config["base_path"], config["project"])

    # hub.txt, genomes.txt, description.html, trackDb.txt
    write_hub_files(config)
    print_track_DB_file(project_dir, experiments, replicates, config["link"], True,
                        config.get("experiment_names"))

    # genes track + search index -> <project_dir>
    create_genome_files(config["annotation_path"], project_dir, chrom_sizes_file, scripts_path,
                        config["bigGenePred"], config["fasta_file"], delete_temp)

    # RNA1-RNA2 chimeras (calls create_bed_files_with_different_colors_to_RNA1_2) -> <project_dir>/RNA1_RNA2_chimeras
    create_chimeras_files(config["RILseq_results_excel"], project_dir, experiments, chrom_sizes_file, scripts_path, delete_temp)

    # chimeras fragments -> <project_dir>/RNA1_RNA2_chimeras/chimeras_fragments
    create_chimeras_fragments_files(os.path.join(project_dir, "RNA1_RNA2_chimeras", "chimeras_fragments"), experiments, config["fragments_files_path"],
                                    config["fasta_file"], replicates, scripts_path, chrom_sizes_file, delete_temp)

    # single fragments, raw and normalized -> <project_dir>/single_fragments/RILseq|RNAseq
    create_all_fragments_files(scripts_path, os.path.join(project_dir, "single_fragments"), chrom_sizes_file,
                               config["RILseq_tracks_path"], config["RNAseq_tracks_path"], config["chromosomes"], delete_temp)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument("config")
    parser.add_argument("--keep_temp", action="store_true", help="do not delete the temporary files")

    args = parser.parse_args()
    config = load_config(args.config)

    build_hub(config, delete_temp=not args.keep_temp)
