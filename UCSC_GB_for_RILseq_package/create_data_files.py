import gzip
import os
import re
import subprocess
import pandas as pd
from UCSC_GB_for_RILseq_package.utils import get_annotation


def make_public(path):
    os.chmod(path, 0o644)


def delete_files(paths):
    """Delete exactly the given files (the temp files a function created)."""
    for path in paths:
        if os.path.exists(path):
            os.remove(path)


def create_annotation_file(annotation_path, out_path):
    annotations_df = get_annotation(annotation_path, separate_id_name=True)
    annotations_df["0"] = 0
    annotations_df["1"] = 1
    annotations_df["blockSizes"] = annotations_df["end"] - annotations_df["start"]
    annotations_df["blockSizes"] = annotations_df["blockSizes"].apply(lambda x: str(x) + ",")
    annotations_df["0,"] = "0,"
    annotations_df["complete"] = "cmpl"
    annotations_df["type"] = ""
    annotations_df = annotations_df.sort_values(by=["chr", "start", "end", "strand"])
    out_file = os.path.join(out_path, "genes.bed")
    annotations_df.to_csv(out_file,
                          index=False, sep="\t", header=False,
                          columns=["chr", "start", "end", "name", "0", "strand", "start", "end", "0", "1", "blockSizes",
                                   "0,", "name", "complete", "complete", "0,", "type", "name", "id", "type"])
    return out_file


def create_genome_files(annotation_path, out_path, chrom_sizes_file, scripts_path, bigGenePred, fasta_file, delete_temp=True):
    genes_bed = create_annotation_file(annotation_path, out_path)
    ix_input = os.path.join(out_path, "input.txt")
    twobit = os.path.splitext(os.path.basename(fasta_file))[0] + ".2bit"

    subprocess.run([f"{scripts_path}/bedToBigBed -tab -as={bigGenePred} -extraIndex=name,geneName2 -type=bed12+8 {genes_bed} {chrom_sizes_file} {out_path}/genes_for_UCSC_bigGenePred.bb"],  shell=True, check=True)
    subprocess.run(["awk '{print $4, $18, $4}' " + f"{genes_bed} > {ix_input}"], shell=True, check=True)
    subprocess.run([f"{scripts_path}/ixIxx {ix_input} {out_path}/genes_table.ix {out_path}/genes_table.ixx"], shell=True, check=True)
    subprocess.run([f"{scripts_path}/faToTwoBit {fasta_file} {out_path}/{twobit}"], shell=True, check=True)

    for f in ("genes_for_UCSC_bigGenePred.bb", "genes_table.ix", "genes_table.ixx", twobit):
        make_public(os.path.join(out_path, f))
    if delete_temp:
        delete_files([genes_bed, ix_input])


def create_bed_files_with_different_colors_to_RNA1_2(RILseq_results_excel, out_path, experiments):
    created = []
    for experiment in experiments:
        chimeras_df = pd.read_excel(RILseq_results_excel, sheet_name=experiment)
        lst = []
        for i in "12":
            RNA_df = chimeras_df[[f"RNA{i} chromosome", f"Start of RNA{i} first read", f"Start of RNA{i} last read", f"RNA{i} strand", "RNA1 name", "RNA2 name"]].copy()
            if i == "1":
                RNA_df["name"] = RNA_df.apply(lambda x: x["RNA1 name"] + "-" + x["RNA2 name"], axis=1)
                RNA_df["thickStart"] = RNA_df[f"Start of RNA{i} first read"]
                RNA_df["thickEnd"] = RNA_df[f"Start of RNA{i} last read"]
                RNA_df["reserved"] = "255,0,0"
                RNA_df = RNA_df.rename(columns={f"RNA{i} chromosome": "chrom", f"Start of RNA{i} first read":"start", f"Start of RNA{i} last read":"end", f"RNA{i} strand":"strand"}, inplace=False)
            else:
                RNA_df["name"] = RNA_df.apply(lambda x: x["RNA2 name"] + "-" + x["RNA1 name"], axis=1)
                RNA_df["thickStart"] = RNA_df[f"Start of RNA{i} last read"]
                RNA_df["thickEnd"] = RNA_df[f"Start of RNA{i} first read"]
                RNA_df["reserved"] = "0,0,255"
                RNA_df = RNA_df.rename(columns={f"RNA{i} chromosome": "chrom", f"Start of RNA{i} last read":"start", f"Start of RNA{i} first read":"end", f"RNA{i} strand":"strand"}, inplace=False)
            lst.append(RNA_df)
        final_df = pd.concat(lst)
        final_df = final_df.sort_values(by=["chrom", "start", "end", "strand"])
        final_df["0"] = 0

        out_file = os.path.join(out_path, f"{experiment}_chimeras.bed")
        final_df.to_csv(out_file, index=False, header=False, sep="\t",
                        columns=["chrom", "start", "end", "name", "0", "strand", "thickStart", "thickEnd", "reserved"])
        created.append(out_file)
    return created


def create_chimeras_files(RILseq_results_excel, ucsc_path, experiments, chrom_sizes_file, scripts_path, delete_temp=True):
    out_path = os.path.join(ucsc_path, "RNA1_RNA2_chimeras")
    if not os.path.exists(out_path):
        os.makedirs(out_path)
    bed_files = create_bed_files_with_different_colors_to_RNA1_2(RILseq_results_excel, out_path, experiments)

    for bed in bed_files:
        bb = bed.replace(".bed", ".bb")
        subprocess.run([f"{os.path.join(scripts_path, 'bedToBigBed')} {bed} {chrom_sizes_file} {bb}"], shell=True, check=True)
        make_public(bb)
    if delete_temp:
        delete_files(bed_files)


def create_chimeras_fragments_files(out_path, experiments, files_path, fasta_file, replicates, scripts_path, chrom_sizes_file, delete_temp=True):
    ## out_path=/sci/backup/saharmelamed/reut.bruner/HfqLocalization/files_to_UCSC/chimeras_fragments
    replicates_str = ""
    for replicate in replicates:
        replicates_str += os.path.join(files_path, replicate) + " "
    procs = []
    for experiment in experiments:
        cmd = (f"sbatch --wait --mem-per-cpu 48000 -t 1-12 -c 8 -o {out_path}/{experiment}.out --wrap '{scripts_path}/generate_BED_file_of_endpoints.py -r -s {files_path}/unified_{experiment}_all_fragments_l25.txt_sig_interactions.txt {fasta_file} {files_path}/unified_{experiment}_all_fragments_l25.txt {experiment}_S_chimeras {experiment}_S_chimeras {out_path}/{experiment}.bed {replicates_str}'")
        procs.append((experiment, subprocess.Popen(cmd, shell=True)))

    failed = [exp for exp, p in procs if p.wait() != 0]
    if failed:
        raise RuntimeError(f"SLURM jobs failed for: {failed}")

    temp_files = []
    for experiment in experiments:
        bed = os.path.join(out_path, f"{experiment}.bed") # check this is the correct file name
        sorted_file = os.path.join(out_path, f"{experiment}_sorted.bed")
        bb = os.path.join(out_path, f"{experiment}.bb")
        subprocess.run([f"module load spack && module load bedtools2 && sortBed -i {bed} > {sorted_file}"], shell=True, check=True)
        subprocess.run([f"{scripts_path}/bedToBigBed {sorted_file} {chrom_sizes_file} {bb}"], shell=True, check=True)
        make_public(bb)
        temp_files += [bed, sorted_file, os.path.join(out_path, f"{experiment}.out")]
    if delete_temp:
        delete_files(temp_files)


def is_zero(string):
    for i in string:
        if i != "0" and i != ".":
            return False
    return True


def separate(in_path, out_path, norm, chr_lst):
    created = []
    first = True
    file_name = "all_tracks.bed.gz" if norm is False else "all_tracks_norm.bed.gz"
    with gzip.open(os.path.join(in_path, file_name), "rt") as in_file:
        line = in_file.readline()
        while line:
            start_with_chr = False
            for i in chr_lst:
                if line.startswith(i):
                    start_with_chr = True

            if line.startswith("track"):
                if first is False:
                    out_file.close()
                else:
                    first = False
                name = re.sub(r"cutadapt_bwa_\d{6}_", "", line.split()[2].split("=")[1])
                if len(chr_lst) == 1:
                    name = name.replace("_" + chr_lst[0], "")
                out_file_path = os.path.join(out_path, f"{name}.bed")
                out_file = open(out_file_path, "w")
                created.append(out_file_path)
                line = in_file.readline()
            elif start_with_chr:
                if "MINUS" in name:
                    split_line = line.split("\t")
                    if not is_zero(split_line[-1].strip()):
                        split_line[-1] = "-" + split_line[-1]
                    line = "\t".join(split_line)
                out_file.write(line)
                line = in_file.readline()
            else:
                print("err:", line)
                line = in_file.readline()  # without this the loop never ends
        out_file.close()
    return created


def merge_chr(path, chr_lst):
    created = []
    first_chr = chr_lst[0]
    for file in os.listdir(path):
        if file.endswith(f"_{first_chr}.bed"):
            file = os.path.join(path, file)
            final_file = file.replace(f"_{first_chr}.bed", ".bed")
            with open(final_file, "w") as out_file:
                for chrom in chr_lst:
                    with open(file.replace(f"_{first_chr}.bed", f"_{chrom}.bed"), "r") as chr_file:
                        data = chr_file.read()
                    out_file.write(data)
                    if data and not data.endswith("\n"):
                        out_file.write("\n")
            created.append(final_file)
    return created


def separate_track_files(norm, out_path, RILseq_path, RNAseq_path, chr_lst):
    """Writes one BED per track into <out_path>/RILseq and <out_path>/RNAseq.
    Returns {"RILseq": [bed files], "RNAseq": [bed files]} - the files to convert to bigWig."""
    in_path = {"RILseq": RILseq_path, "RNAseq": RNAseq_path}
    bed_files = {}
    for exp in ("RILseq", "RNAseq"):
        exp_path = os.path.join(out_path, exp)
        separated = separate(in_path[exp], exp_path, norm, chr_lst)
        if len(chr_lst) > 1:
            bed_files[exp] = merge_chr(exp_path, chr_lst)
            delete_files(separated)
        else:
            bed_files[exp] = separated
    return bed_files


def create_all_fragments_files(scripts_path, out_path, chrom_sizes_file, RILseq_path, RNAseq_path, chr_lst, delete_temp=True, norm=True):
    bed_files = separate_track_files(norm, out_path, RILseq_path, RNAseq_path, chr_lst)
    for exp in ("RILseq", "RNAseq"):
        for bed in bed_files[exp]:
            bw = bed[:-len(".bed")] + ".bw"
            subprocess.run([f"{scripts_path}/wigToBigWig {bed} {chrom_sizes_file} {bw}"], shell=True, check=True)
            make_public(bw)
        if delete_temp:
            delete_files(bed_files[exp])


# def main():
#
#     create_genome_files(config["annotation_path"], ucsc_path, config["chrom_sizes_file"], config["scripts_path"], config["bigGenePred"])
#     create_chimeras_files(config["RILseq_results_excel"], ucsc_path, config["experiments"], config["chrom_sizes_file"], config["scripts_path"])

    # annotation_path = "/sci/backup/saharmelamed/reut.bruner/E_coli_and_Lambda_chr/E_coli_genes.gff"
    # base_path = "/sci/backup/saharmelamed/reut.bruner/HfqLocalization"
    # create_bed_files_with_different_colors_to_RNA1_2("HfqLocalization", ["FB", "FO", "FS", "FG"])