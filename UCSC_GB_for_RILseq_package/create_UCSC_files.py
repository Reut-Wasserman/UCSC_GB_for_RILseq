import os


def _write_text_file(path, text):
    with open(path, "w") as f:
        f.write(text)
    # 0o644 = rw-r--r--: readable by the web server, writable only by the owner.
    os.chmod(path, 0o644)


def write_hub_file(config):
    """Write <base_path>/<project>/hub.txt."""
    project = config["project"]
    path = os.path.join(config["base_path"], project, "hub.txt")
    _write_text_file(path,
                     f"hub {project}\n"
                     f"shortLabel {project}\n"
                     f"longLabel {project}\n"
                     f"genomesFile genomes.txt\n"
                     f"email {config['email']}\n"
                     f"guidelines off\n")
    return path


def write_genomes_file(config):
    """Write <base_path>/<project>/genomes.txt. Paths inside it are relative to hub.txt."""
    project = config["project"]
    path = os.path.join(config["base_path"], project, "genomes.txt")
    twobit = os.path.splitext(os.path.basename(config["fasta_file"]))[0] + ".2bit"
    _write_text_file(path,
                     f"genome {project}\n"
                     f"trackDb {project}/trackDb.txt\n"
                     f"description {project}\n"
                     f"twoBitPath {project}/{twobit}\n"
                     f"orderKey 1\n"
                     f"organism {config['organism']}\n"
                     f"defaultPos {config['default_pos']}\n"
                     f"guidelines off\n")
    return path


def write_description_file(config):
    """Write an empty <base_path>/<project>/<project>/description.html."""
    project = config["project"]
    path = os.path.join(config["base_path"], project, project, "description.html")
    _write_text_file(path, "")
    return path


def write_hub_files(config):
    """Write hub.txt, genomes.txt and description.html for the project in config."""
    return [write_hub_file(config), write_genomes_file(config), write_description_file(config)]


def get_experiment_name(exp, experiment_names):
    if experiment_names is not None and exp in experiment_names:
        return experiment_names[exp]
    return exp


def get_bw_file_name(exp, replicate, strand, replicate_at_start):
    if replicate_at_start:
        return f"{replicate}{exp}_{strand}_norm.bw"
    return f"{exp}{replicate}_{strand}_norm.bw"


def write_genes_track(file, link):
    file.write("track genes\n")
    file.write("longLabel genes\n")
    file.write("shortLabel genes\n")
    file.write("priority 1\n")
    file.write("visibility pack\n")
    file.write(f"bigDataUrl {link}/genes_for_UCSC_bigGenePred.bb\n")
    file.write("type bigGenePred gene models\n")
    file.write("searchIndex name\n")
    file.write(f"searchTrix {link}/genes_table.ix\n")
    file.write("labelFields geneName,geneName2\n")
    file.write("defaultLabelFields geneName\n")
    file.write("guidelines off\n")
    file.write("\n")


def write_chimeras_tracks(file, experiments, UCSC_link, experiment_names=None):
    priority = 2
    for experiment in experiments:
        name = get_experiment_name(experiment, experiment_names)
        file.write(f"track chimeras_pairs_{experiment}\n")
        file.write(f"longLabel chimeras_pairs_{name}\n")
        file.write(f"shortLabel chimeras_pairs_{name}\n")
        file.write("visibility squish\n")
        file.write(f"priority {priority}\n")
        file.write("itemRgb on\n")
        file.write(f"bigDataUrl {UCSC_link}/RNA1_RNA2_chimeras/{experiment}_chimeras.bb\n")
        file.write("type bigBed 9\n")
        file.write("\n")
        priority += 1

        file.write(f"track chimeras_fragments_{experiment}\n")
        file.write(f"longLabel chimeras_fragments_{name}\n")
        file.write(f"shortLabel chimeras_fragments_{name}\n")
        file.write("visibility squish\n")
        file.write(f"priority {priority}\n")
        file.write("itemRgb on\n")
        file.write(f"bigDataUrl {UCSC_link}/RNA1_RNA2_chimeras/chimeras_fragments/{experiment}.bb\n")
        file.write("type bigBed 9\n")
        file.write("\n")
        priority += 1




def write_all_fragments_tracks(file, experiments, replicates, UCSC_link, replicate_at_start, experiment_names=None):
    experiments_types = {"RILseq": "RILseq_fragments", "RNAseq": "total_RNA"}
    colors = {"RILseq": {"_I":"0,225,0", "_II":"0,125,0", "1":"0,225,0", "2":"0,125,0", "3":"0,55,0"},
              "RNAseq": {"_I":"183,183,183", "_II":"102,102,102", "1":"183,183,183", "2":"102,102,102", "3":"50,50,50"}}
    for exp_type in experiments_types.keys():
        track = experiments_types[exp_type]
        cur_colors = colors[exp_type]
        for exp in experiments:
            if exp.lower().startswith("wt"):
                continue
            name = get_experiment_name(exp, experiment_names)
            file.write(f"track {track}_{exp}_norm\n")
            file.write("container multiWig\n")
            file.write(f"shortLabel {track}_{name}_norm\n")
            file.write(f"longLabel {track}_{name}_norm\n")
            file.write("showSubtrackColorOnUi on\n")
            file.write("visibility full\n")
            file.write("transparentOverlay aggregate\n")
            file.write("type bigWig\n")
            file.write(f"autoScale group\n\n")

            for replicate in replicates:
                color = cur_colors[replicate]
                for strand in ("PLUS", "MINUS"):
                    file.write(f"\ttrack {track}_{exp}{replicate}_{strand}_norm\n")
                    file.write(f"\tparent {track}_{exp}_norm\n")
                    file.write("\ttype bigWig\n")
                    file.write(f"\talwaysZero on\n")
                    file.write(
                        f"\tbigDataUrl {UCSC_link}/single_fragments/{exp_type}/{get_bw_file_name(exp, replicate, strand, replicate_at_start)}\n")
                    file.write(f"\tshortLabel {track}_{name}{replicate}_{strand}_norm\n")
                    file.write(f"\tlongLabel {track}_{name}{replicate}_{strand}_norm\n")
                    file.write(f"\tcolor {color}\n")
                    file.write(f"\tgraphTypeDefault bar\n")
                    file.write(f"\tvisibility full\n\n")


def print_track_DB_file(base_path, experiments, replicates, UCSC_link, replicate_at_start=False,
                        experiment_names=None):
    path = f"{base_path}/trackDb.txt"
    with open(path, "w") as f:
        write_genes_track(f, UCSC_link)
        write_chimeras_tracks(f, experiments, UCSC_link, experiment_names)
        write_all_fragments_tracks(f, experiments, replicates, UCSC_link, replicate_at_start, experiment_names)
    os.chmod(path, 0o644)


if __name__ == '__main__':
    print_track_DB_file("/sci/backup/saharmelamed/saharmelamed/public_files/HfqLocalization/HfqLocalization", ["FB", "FO", "FS", "FG"], ["1", "2", "3"], "https://files.rcs.huji.ac.il/saharmelamed/HfqLocalization/HfqLocalization", True)