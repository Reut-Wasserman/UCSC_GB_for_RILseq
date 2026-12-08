import os

from .create_UCSC_files import print_track_DB_file, write_hub_files
from .create_data_files import (create_genome_files, create_chimeras_files, create_chimeras_fragments_files, create_all_fragments_files)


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


# Each step can run on its own: it creates the hub directories (if missing) and
# returns nothing. All steps take the same arguments so the CLI can call any of them.

def step_hub_files(config, delete_temp=True):
    """hub.txt, genomes.txt, description.html, trackDb.txt"""
    project_dir = create_hub_directories(config["base_path"], config["project"])
    write_hub_files(config)
    print_track_DB_file(project_dir, config["experiments"], config["replicates"], os.path.join(config["link"], config["project"], config["project"]),
                        True, config.get("experiment_names"))


def step_genes(config, delete_temp=True):
    """genes track + search index -> <project_dir>"""
    project_dir = create_hub_directories(config["base_path"], config["project"])
    create_genome_files(config["annotation_path"], project_dir, config["chrom_sizes_file"], config["scripts_path"],
                        config["bigGenePred"], config["fasta_file"], delete_temp)


def step_chimeras(config, delete_temp=True):
    """RNA1-RNA2 chimeras -> <project_dir>/RNA1_RNA2_chimeras"""
    project_dir = create_hub_directories(config["base_path"], config["project"])
    create_chimeras_files(config["RILseq_results_excel"], project_dir, config["experiments"],
                          config["chrom_sizes_file"], config["scripts_path"], delete_temp)


def step_chimeras_fragments(config, delete_temp=True):
    """chimeras fragments -> <project_dir>/RNA1_RNA2_chimeras/chimeras_fragments"""
    project_dir = create_hub_directories(config["base_path"], config["project"])
    create_chimeras_fragments_files(os.path.join(project_dir, "RNA1_RNA2_chimeras", "chimeras_fragments"),
                                    config["experiments"], config["fragments_files_path"], config["fasta_file"],
                                    config["replicates"], config["scripts_path"], config["chrom_sizes_file"],
                                    delete_temp)


def step_fragments(config, delete_temp=True):
    """single fragments -> <project_dir>/single_fragments/RILseq|RNAseq"""
    project_dir = create_hub_directories(config["base_path"], config["project"])
    create_all_fragments_files(config["scripts_path"], os.path.join(project_dir, "single_fragments"),
                               config["chrom_sizes_file"], config["RILseq_tracks_path"],
                               config["RNAseq_tracks_path"], config["chromosomes"], delete_temp)


def build_hub(config, delete_temp=True):
    """Run all the steps, in order."""
    step_hub_files(config, delete_temp)
    step_genes(config, delete_temp)
    step_chimeras(config, delete_temp)
    step_chimeras_fragments(config, delete_temp)
    step_fragments(config, delete_temp)
    print("Done. The link to your hub.txt is: ", os.path.join(config["link"], config["project"], config["project"], "hub.txt"))
