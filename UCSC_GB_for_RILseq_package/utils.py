import yaml
import pandas as pd

def get_gene_identifier(gene_id, identifier):
    """
    For the given gene_id, returns the value of the given identifier.
    """
    split_id = gene_id.split(";")
    if identifier in gene_id:
        for i in split_id:
            if identifier in i:
                if i.startswith(" "):
                    return i.split(" ")[2].replace("\"", "")
                return i.split(" ")[1].replace("\"", "")
    id_ = split_id[0].split(" ")
    return id_[1].replace("\"", "")


def get_annotation(annotation_path, chromosome=None, separate_id_name=False, identifier=None):
    """
    Returns a df of the annotations according to ANNOTATION_FILE.
    separate_id_name: if True add a column of name, the id column will contain only the id. Use when there are two
                      identifiers - id and name.
    identifier: add a column "identifier" which contains the values of the give identifier. Use when there are other
                identifier (not id and name).
    """
    cols_names = ["chr", "EcoCyc", "exon", "start", "end", ".1", "strand", ".2", "id"]
    df = pd.read_csv(annotation_path, sep="\t", names=cols_names)
    if chromosome:
        if type(chromosome) is str:
            df = df[df["chr"] == chromosome]
        if type(chromosome) is list:
            df = df[df["chr"].isin(chromosome)]
    if separate_id_name:
        df["name"] = df["id"].apply(lambda x: x.split()[3].replace(";", "").replace("\"", ""))
        df["id"] = df["id"].apply(lambda x: x.split()[1].replace(";", "").replace("\"", ""))
    if identifier:
        df["identifier"] = df["id"].apply(get_gene_identifier, args=(identifier,))
    return df


def load_config(path):
    with open(path, "r") as f:
        return yaml.safe_load(f)