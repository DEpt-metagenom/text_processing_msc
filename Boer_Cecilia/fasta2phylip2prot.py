#!/usr/bin/env python3
"""FASTA -> szekvenciális PHYLIP -> fehérje FASTA konverter és ORF-kereső."""

import argparse
import itertools
import re
import sys
from pathlib import Path

AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = {
    "".join(codon): aa
    for codon, aa in zip(itertools.product("TCAG", repeat=3), AMINO)
}


def read_fasta(filepath: Path) -> dict[str, str]:
    """FASTA beolvasása: {név: szekvencia}, csak a fejléc első szavával."""
    sequences: dict[str, str] = {}
    current_name: str | None = None
    chunks: list[str] = []

    with open(filepath, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_name is not None:
                    sequences[current_name] = "".join(chunks)
                current_name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
        if current_name is not None:
            sequences[current_name] = "".join(chunks)

    return sequences


def clean_and_validate(sequences: dict[str, str]) -> dict[str, str]:
    """Nagybetűsítés, nem-betű karakterek szűrése, hossz és 3-mal oszthatóság ellenőrzése."""
    cleaned: dict[str, str] = {}
    for name, seq in sequences.items():
        clean_seq = re.sub(r"[^A-Za-z]", "", seq).upper()
        if len(clean_seq) % 3 != 0:
            raise ValueError(
                f"Hiba: a(z) '{name}' szekvencia hossza ({len(clean_seq)}) nem osztható 3-mal!"
            )
        cleaned[name] = clean_seq

    lengths = {len(s) for s in cleaned.values()}
    if len(lengths) > 1:
        raise ValueError(
            f"Hiba: a szekvenciák hossza nem egyforma! Talált hosszok: {sorted(lengths)}"
        )
    return cleaned


def write_phylip_and_names(
    sequences: dict[str, str], phy_path: Path, names_path: Path
) -> None:
    """Szigorú szekvenciális PHYLIP (10 karakteres név) és names.tsv írása."""
    n_seq = len(sequences)
    seq_len = len(next(iter(sequences.values()))) if n_seq else 0

    with open(phy_path, "w", encoding="utf-8") as phy_f, open(
        names_path, "w", encoding="utf-8"
    ) as names_f:
        phy_f.write(f" {n_seq} {seq_len}\n")
        for idx, (orig_name, seq) in enumerate(sequences.items(), start=1):
            short_name = f"seq{idx}"
            names_f.write(f"{short_name}\t{orig_name}\n")
            phy_f.write(f"{short_name:<10}{seq}\n")


def read_phylip(phy_path: Path) -> dict[str, str]:
    """Szekvenciális PHYLIP visszaolvasása fájlból."""
    sequences: dict[str, str] = {}
    with open(phy_path, encoding="utf-8") as f:
        header = f.readline().strip().split()
        n_seq, expected_len = int(header[0]), int(header[1])
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            name = line[:10].strip()
            seq = line[10:]
            assert len(seq) == expected_len, f"Hibás sorhossz: {name}"
            sequences[name] = seq
    assert len(sequences) == n_seq, "A beolvasott szekvenciák száma eltér a fejléctől!"
    return sequences


def load_name_map(names_path: Path) -> dict[str, str]:
    """names.tsv beolvasása: {rövid_név: eredeti_név}."""
    mapping: dict[str, str] = {}
    with open(names_path, encoding="utf-8") as f:
        for line in f:
            if line.strip():
                short_name, orig_name = line.strip().split("\t", 1)
                mapping[short_name] = orig_name
    return mapping


def translate_dna(dna: str, seq_name: str = "") -> str:
    """DNS transzlálása fehérjére; N-es kodon -> X, belső stop (*) jelzése."""
    protein: list[str] = []
    for i in range(0, len(dna) - len(dna) % 3, 3):
        codon = dna[i : i + 3]
        if "N" in codon:
            protein.append("X")
        else:
            aa = CODON_TABLE.get(codon, "X")
            if aa == "*" and i < len(dna) - 3:
                print(
                    f"[FIGYELEM] Belső stopkodon (*) a(z) '{seq_name}' szekvenciában a(z) {i + 1}. nukleotidnál ({codon})",
                    file=sys.stderr,
                )
            protein.append(aa)
    return "".join(protein)


def write_protein_fasta(
    proteins: dict[str, str],
    name_map: dict[str, str],
    fasta_path: Path,
    line_width: int = 60,
) -> None:
    """Fehérje FASTA írása eredeti nevekkel és 60 karakteres sorokkal."""
    with open(fasta_path, "w", encoding="utf-8") as f:
        for short_name, prot_seq in proteins.items():
            orig_name = name_map.get(short_name, short_name)
            f.write(f">{orig_name}\n")
            for i in range(0, len(prot_seq), line_width):
                f.write(prot_seq[i : i + line_width] + "\n")


def run_pipeline(input_fasta: Path, out_prefix: Path) -> None:
    raw_seqs = read_fasta(input_fasta)
    clean_seqs = clean_and_validate(raw_seqs)

    phy_path = Path(f"{out_prefix}.phy")
    names_path = Path(f"{out_prefix}_names.tsv")
    prot_path = Path(f"{out_prefix}_prot.fasta")

    phy_path.parent.mkdir(parents=True, exist_ok=True)
    write_phylip_and_names(clean_seqs, phy_path, names_path)

    phylip_seqs = read_phylip(phy_path)
    name_map = load_name_map(names_path)

    proteins = {
        short_name: translate_dna(seq, name_map.get(short_name, short_name))
        for short_name, seq in phylip_seqs.items()
    }
    write_protein_fasta(proteins, name_map, prot_path)


def run_tests() -> None:
    """Ellenőrző tesztek assert-ekkel a referencia kimenetek ellen."""
    run_pipeline(Path("samples_files/genes.fasta"), Path("out/genes"))

    with open("out/genes.phy", encoding="utf-8") as f:
        lines = [line.rstrip("\n") for line in f]
    assert lines[0] == " 8 150", f"Hibás PHYLIP fejléc: {lines[0]}"
    assert all(len(l) == 160 for l in lines[1:]), "Minden PHYLIP sornak 160 karakternek kell lennie!"

    with open("solutions/genes_prot.fasta", encoding="utf-8") as ref_f, open(
        "out/genes_prot.fasta", encoding="utf-8"
    ) as out_f:
        ref_seqs = [l.strip() for l in ref_f if not l.startswith(">")]
        out_seqs = [l.strip() for l in out_f if not l.startswith(">")]
    assert ref_seqs == out_seqs, "A lefordított fehérjeszekvenciák eltérnek a referenciától!"
    print("TESZTEK SIKERESEK (PHYLIP formátum és fehérje szekvenciák 100%-ban egyeznek)!")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="FASTA -> szekvenciális PHYLIP -> fehérje FASTA konverter"
    )
    parser.add_argument("input_fasta", nargs="?", help="Bemeneti FASTA fájl")
    parser.add_argument("out_prefix", nargs="?", help="Kimeneti fájlok előtagja")
    parser.add_argument("--test", action="store_true", help="Beépített assert tesztek futtatása")
    args = parser.parse_args()

    if args.test:
        run_tests()
        return

    if not args.input_fasta or not args.out_prefix:
        parser.error("Add meg a bemeneti FASTA fájlt és a kimeneti előtagot (vagy használd a --test kapcsolót)!")

    try:
        run_pipeline(Path(args.input_fasta), Path(args.out_prefix))
    except ValueError as err:
        print(err, file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
