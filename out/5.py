
def fasta_beolvasas(fajlnev):
    eredmeny = {}
    nev = None
    szekvencia = ""

    with open(fajlnev, "r") as fajl:
        for sor in fajl:
            sor = sor.strip()

            if sor.startswith(">"):
                if nev is not None:
                    eredmeny[nev] = szekvencia

                nev = sor[1:].split()[0]
                szekvencia = ""
            else:
                szekvencia += sor

        if nev is not None:
            eredmeny[nev] = szekvencia

    return eredmeny


genek = fasta_beolvasas("samples_files/genes.fasta")

print("Beolvasott gének:")
for nev, szekvencia in genek.items():
    print(nev, ":", szekvencia)
