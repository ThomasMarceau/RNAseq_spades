
__author__ = "Thomas Marceau"
__version__ = "0.1"
__doc__ = "i : specify a folder name where inputs will be downloaded"

# imports

import os
import re
import argparse
import time
from pathlib import Path
from Bio.Blast import NCBIWWW
from Bio.Blast import NCBIXML


# import pandas as pd
# import numpy as np


# Main

def Main():
    # Argparse
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    # parser.add_argument('-a', '--adapter', type=str, help=" Precise adapter sequence", required=False, default="")
    parser.add_argument('-i', '--infile', help="Input directory")
    # parser.add_argument('-s', '--samplesheet', help="samplesheet path")
    # parser.add_argument('-q' , '--quality_base', help="Specify minimum quality base")
    args = parser.parse_args()
    start_time = time.time()

    # Variables

    global fastq_input
    global fastqc_data
    global fastq_trimmed
    global index
    global mapped
    global counts
    global trim_log
    global blast
    global ref
    global de_novo
    global index_out

    fastq_input = Path(args.infile)
    fastqc_data = Path(str(Path(args.infile).parents[0]) + "/fastqc")
    fastq_trimmed = Path(str(Path(args.infile).parents[0]) + "/trimmed")
    de_novo = Path(str(Path(args.infile).parents[0]) + "/assembly")
    index = Path(str(Path(args.infile).parents[0]) + "/index")
    mapped = Path(str(Path(args.infile).parents[0]) + "/mapped_reads")
    counts = Path(str(Path(args.infile).parents[0]) + "/counts")
    de_output = Path(str(Path(args.infile).parents[0]) + "/DE_output")
    trim_log = Path(str(Path(args.infile).parents[0]) + "/Trim_logs")
    blast_dir = Path(str(Path(args.infile).parents[0]) + "/blast_output")
    ref = Path(str(Path(args.infile).parents[0]) + "/blast_reference")
    index_out = Path(str(Path(args.infile).parents[0]) + "/bowtie2_index")

    # fonctions
    trim()
    qc()
    spades()
    map_reads()
    gffizer()
    # blast()
    # parse_blast()

    print("--- %s seconds ---" % (time.time() - start_time))


def trim():
    """
    this function perform trimming on each read
    :param
    :return
    """
    fastq_trimmed.mkdir(parents=True, exist_ok=True)
    trim_log.mkdir(parents=True, exist_ok=True)

    left_seq = []
    right_seq = []

    for file in fastq_input.iterdir():
        if "R1" in file.name:
            left_seq.append(str(file))
        elif "R2" in file.name:
            right_seq.append(str(file))
    print(f"gauche (R1) : {left_seq}")
    print(f"droite (R2) : {right_seq}")

    for x, y in zip(left_seq, right_seq):
        print(x)
        print(y)
        os.system(f"trimmomatic PE -threads 4 -phred33 {x} {y} {fastq_trimmed}/" + x.replace("inputs/",
                                                                                             "") + f"_paired_output.fq.gz {fastq_trimmed}/" + x.replace(
            "inputs/", "") + f"_unpaired_output.fq.gz {fastq_trimmed}/" + y.replace("inputs/",
                                                                                    "") + f"_paired_output.fq.gz {fastq_trimmed}/" + y.replace(
            "inputs/",
            "") + f"_unpaired_output.fq.gz ILLUMINACLIP:/home/user/miniconda3/envs/rnaseq/share/trimmomatic-0.39-2/adapters/NexteraPE-PE.fa:2:30:30:8 CROP:145 HEADCROP:15 AVGQUAL:30 MAXINFO:15:0.5 MINLEN:20")


def qc():
    """
    this function perform qc on each trimmed output
    :param
    :return
    """
    fastqc_data.mkdir(parents=True, exist_ok=True)
    for fastq in fastq_trimmed.iterdir():
        print(fastq)
        os.system(f"fastqc {fastq} -o {fastqc_data} " + str(fastq))


def spades():
    """
    this function perform de novo assembly with Metaspades on each trimmed paired sample.
    :param
    :return
    """

    left_trim = []
    right_trim = []

    for file in fastq_trimmed.iterdir():
        if "R1" in file.name and "unpaired" not in file.name:
            left_trim.append(str(file))

        if "R2" in file.name and "unpaired" not in file.name:
            right_trim.append(str(file))

    print(f"gauche (R1) : {left_trim}")
    print(f"droite (R2) : {right_trim}")

    left_trim.sort()
    right_trim.sort()

    print(f"gauche (R1) : {left_trim}")
    print(f"droite (R2) : {right_trim}")

    for x, y in zip(left_trim, right_trim):
        print(f"x gauche : {x}")
        print(f"y droite : {y}")
        os.system(
            f"spades.py --meta -1 {x} -2 {y} -o {de_novo}/{x.replace('/', '_').replace('.fastq.gz_paired_output.fq.gz', '')}")


def map_reads():
    # cette fonction réalise le mapping avec bowtie2 à partir de l'index généré depuis le scaffold ragtag et des reads trimmés.
    """
    This function
    :param
    :return
    """

    left_trim = []
    right_trim = []
    mapped.mkdir(parents=True, exist_ok=True)

    for file in fastq_trimmed.iterdir():
        if ".fq.gz" in file.name and "R1" in file.name and "unpaired" not in file.name:
            print(f"condition R1 append : {file}")
            left_trim.append(str(file))

        if ".fq.gz" in file.name and "R2" in file.name and "unpaired" not in file.name:
            print(f"condition R2 append : {file}")
            right_trim.append(str(file))

    left_trim.sort()
    right_trim.sort()

    print(f"left trié : {left_trim}")
    print(f"right trié : {right_trim}")

    index_out.mkdir(parents=True, exist_ok=True)

    for x, y in zip(left_trim, right_trim):
        print(f"x gauche : {x}")
        print(f"y droite : {y}")

        os.system(
            f"bowtie2-build {de_novo}/{x.replace('/', '_').replace('.fastq.gz_paired_output.fq.gz', '')}/scaffolds.fasta index")

        os.system(
            f"mkdir {index_out}/{x.replace('trimmed', 'scaffold').replace('/', '_').replace('.fastq.gz_paired_output.fq.gz', '')}")

        x_changed = x.replace('trimmed', 'scaffold').replace('/', '_').replace('.fastq.gz_paired_output.fq.gz', '')

        os.system(f"mv *.bt2 {index_out}/{x_changed}")

        os.system(f"bowtie2 -x {index_out}/{x_changed}/index -1 {x} -2 {y} -S {mapped}.bam")

        os.system(f"samtools sort -o {mapped}_sorted.bam {mapped}.bam")

        print("bam sorted")

        os.mkdir(f"./{mapped}/{x_changed}")

        os.system(f"mv {mapped}.bam ./{mapped}/{x_changed}")


def gffizer():
    os.system(f"TransDecoder.LongOrfs -t {de_novo}/trimmed_F11_S10_L001_R1_001/scaffolds.fasta")
    os.system(
        f"blastp -query /home/user/Bureau/pipeline_pileup/scaffolds.fasta.transdecoder_dir/longest_orfs.pep -db uniprot_sprot.fasta -evalue 1e-5 -num_threads 3 > blastp.outfmt6")
    os.system(f"hmmpress Pfam-A.hmm")
    os.system(
        f"hmmscan --cpu 3 --domtblout pfam.domtblout Pfam-A.hmm /home/user/Bureau/pipeline_pileup/scaffolds.fasta.transdecoder_dir/longest_orfs.pep")
    os.system(
        f"TransDecoder.Predict -t {de_novo}/trimmed_F11_S10_L001_R1_001/scaffolds.fasta --retain_pfam_hits pfam.domtblout --retain_blastp_hits blastp.outfmt6 --no_refine_starts")

    # os.system(f"TransDecoder.LongOrfs -t {de_novo}/{x.replace('/','_').replace('.fastq.gz_paired_output.fq.gz','')}/scaffolds.fasta")

    os.system(
        f"samtools mpileup -aa -A -d 600000 -B -Q 0 /home/user/Bureau/pipeline_pileup/mapped_reads/scaffold_S11_S1_L001_R1_001/mapped_reads_sorted.bam | ivar variants -p test -q 20 -t 0.03 -r /home/user/Bureau/pipeline_pileup/assembly/trimmed_S11_S1_L001_R1_001/scaffolds.fasta -g /home/user/Bureau/pipeline_pileup/scaffolds.fasta.transcoder.gff3")


if __name__ == '__main__':
    Main()
