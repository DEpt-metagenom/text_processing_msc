from Bio.Seq import Seq
from itertools import product

AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"

CODON_TABLE = dict(zip(
    map("".join, product("TCAG", repeat=3)),
    AMINO
))

with open("out/genes.phy") as f:
    f.readline()

    for line in f:
        name = line[:10].strip()
        dna = line[10:].strip()

        # Saját fordítás
        protein = ""

        for i in range(0, len(dna), 3):
            codon = dna[i:i+3]

            if "N" in codon:
                protein += "X"
            else:
                protein += CODON_TABLE.get(codon, "X")

        # Biopython fordítás
        bio_protein = str(Seq(dna).translate())

        # Összehasonlítás
        print(name, end=": ")

        if protein == bio_protein:
            print("SIKERES - EGYEZIK")
        else:
            print("ELTÉR!")
            print("Saját:", protein)
            print("Biopython:", bio_protein)