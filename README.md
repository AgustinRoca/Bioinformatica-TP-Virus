# TP-Bio-Virus

This project studies an unknown virus genome in order to theorize what it does. It was the integrative exercise of
Introducción a la Bioinformática (ITBA, first semester of 2022); the statement is in
`Ejercicio de analisis integrador.pdf`.

Author: Agustín Roca ([@AgustinRoca](https://github.com/AgustinRoca)).

**Status:** finished coursework, not maintained.

## Layout

| Path | Contents |
| --- | --- |
| `sequences/unknown_virus.gb` | Input genome (GenBank) |
| `proteins_from_gen.py` | Translates the six reading frames and writes every protein longer than 10 amino acids to `sequences/results/protein.fasta` |
| `local_blast.sh` | Runs `blastp` against a local Swissprot database, writing `sequences/results/blast.out` |
| `remote_blast.py` | Runs BLAST on the NCBI servers through Biopython, writing `sequences/results/blast_remote.out` |
| `print_blast.py` | Summarizes the first 20 hits per protein of `sequences/results/blast.out` (bitscore > 40) into `sequences/results/results.csv` |
| `multialignment.py` | Pairwise alignment script, fully commented out (not used in the final analysis) |
| `sequences/results/` | Outputs (git-ignored) |

## Requirements

- Python 3.11 or newer and `virtualenv`
- [BLAST+](https://www.ncbi.nlm.nih.gov/books/NBK279690/) in the `blast/` folder for the local BLAST

### Virtual environment

```bash
./initVenv.sh       # creates .env/ and installs requirements.txt
source openVenv.sh  # activates it
```

### BLAST+ and Swissprot

Download the BLAST+ archive for your system from the
[NCBI FTP](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/) and extract it into `blast/`, so that
`blast/bin/blastp` exists. Then download the Swissprot database into `blast/data`:

```bash
mkdir -p blast/data
tar -xzf ncbi-blast-*-x64-linux.tar.gz -C blast --strip-components=1
cd blast/data && ../bin/update_blastdb.pl --passive --decompress swissprot && cd ../..
```

## Run

From the repository root, with the virtual environment active:

```bash
python proteins_from_gen.py   # genome -> proteins
./local_blast.sh              # local BLAST
python remote_blast.py        # or remote BLAST (slow)
python print_blast.py         # BLAST hits -> CSV
```

## License

The code is under the [MIT License](LICENSE). The assignment statement (`Ejercicio de analisis integrador.pdf`) belongs
to the course and is not covered by it.
