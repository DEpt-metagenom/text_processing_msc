import argparse
import itertools
import sys
from pathlib import Path

AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODONS = {"".join(c): aa for c, aa in zip(itertools.product("TCAG", repeat=3), AMINO)}


def read_fasta(path):
    seqs = {}
    name = None
    buf = []
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
        if name is not None:
            seqs[name] = "".join(buf)
    return seqs


def clean_sequences(seqs):
    cleaned = {}
    for name, seq in seqs.items():
        s = "".join(c for c in seq.upper() if c.isalpha())
        if len(s) % 3 != 0:
            raise ValueError(f"Hiba: {name} hossza ({len(s)}) nem oszthato 3-mal")
        cleaned[name] = s
    lengths = {len(s) for s in cleaned.values()}
    if len(lengths) > 1:
        raise ValueError("Hiba: a szekvenciak hossza nem azonos")
    return cleaned


def write_phylip(seqs, phy_path, names_path):
    n = len(seqs)
    length = len(next(iter(seqs.values())))
    with open(phy_path, "w", encoding="utf-8") as f_phy, open(names_path, "w", encoding="utf-8") as f_names:
        f_phy.write(f" {n} {length}\n")
        for i, (orig_name, seq) in enumerate(seqs.items(), start=1):
            short = f"seq{i}"
            f_names.write(f"{short}\t{orig_name}\n")
            f_phy.write(f"{short:<10}{seq}\n")


def read_phylip(phy_path):
    seqs = {}
    with open(phy_path, encoding="utf-8") as f:
        header = f.readline()
        for line in f:
            if line.strip():
                name = line[:10].strip()
                seq = line[10:].strip()
                seqs[name] = seq
    return seqs


def translate(dna, name=""):
    prot = []
    for i in range(0, len(dna) - 2, 3):
        codon = dna[i:i+3]
        if "N" in codon:
            prot.append("X")
        else:
            aa = CODONS.get(codon, "X")
            if aa == "*" and i + 3 < len(dna):
                print(f"Figyelem: belso stopkodon ({codon}) a {name} szekvenciaban ({i+1}. pozicio)")
            prot.append(aa)
    return "".join(prot)


def write_fasta(seqs, names_map, out_path):
    with open(out_path, "w", encoding="utf-8") as f:
        for short_name, seq in seqs.items():
            orig = names_map.get(short_name, short_name)
            f.write(f">{orig}\n")
            for i in range(0, len(seq), 60):
                f.write(seq[i:i+60] + "\n")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("input_fasta")
    parser.add_argument("out_prefix")
    args = parser.parse_args()

    try:
        raw = read_fasta(args.input_fasta)
        cleaned = clean_sequences(raw)
    except ValueError as e:
        sys.exit(str(e))

    prefix = Path(args.out_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    phy_file = f"{prefix}.phy"
    names_file = f"{prefix}_names.tsv"
    prot_file = f"{prefix}_prot.fasta"

    write_phylip(cleaned, phy_file, names_file)
    write_phylip(cleaned, phy_file, "names.tsv")

    names_map = {}
    with open(names_file, encoding="utf-8") as f:
        for line in f:
            short, orig = line.strip().split("\t")
            names_map[short] = orig

    phy_seqs = read_phylip(phy_file)
    prots = {k: translate(v, names_map.get(k, k)) for k, v in phy_seqs.items()}
    write_fasta(prots, names_map, prot_file)


if __name__ == "__main__":
    main()
