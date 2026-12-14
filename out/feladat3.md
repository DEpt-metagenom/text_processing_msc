# 3. feladat - regex (grep -P, perl, sed)

# 1. Assembly azonositok
80 db (pl. GCF_015775755.1)

# 2. BioSample azonositok
80 db (pl. SAMN16960798)

# 3. Torzs nevek (strain= nelkul)
Elso ketto:
DK1622::pDPO-Mxn116-Pvan-Tpase
CBUSCCJ0003

# 4. Faj nev + genommeret
Myxococcus xanthus	9201039
Campylobacter jejuni	1839591

# 5. Idobelyegek
Mar-12 09:14:07.104 -> ora:perc:mp: 09:14:07

# 6. Hash azonositok
[xx/yyyyyy] alakban kigyujtve (pl. [8a/4b1c2d])

# 7. Hibas folyamatok
PROKKA (sample06)
SPADES (sample03)

# 8. Exit kodok
1 (PROKKA sample06)
137 (SPADES sample03)

# 9. Datum csere (NN.HH.EEEE)
GCF_015775755.1 SAMN16960798	Myxococcus xanthus	strain=DK1622::pDPO-Mxn116-Pvan-Tpase	Complete Genome	07.12.2020	9201039	69.000000	Helmholtz Institute for Pharmaceutical Research Saarland

# 10. Roviditett fajnev
Myxococcus xanthus -> M. xanthus

# 11. strain= helyett zarojelek
strain=DK1622::pDPO-Mxn116-Pvan-Tpase -> (DK1622::pDPO-Mxn116-Pvan-Tpase)

# 12. sampleNN -> S_NN
sample01 -> S_01

# 13. nextflow.real.log kapcsok
-with-report, -with-timeline, -with-dag, -with-trace

# 14. Nextflow verzio
24.10.5

# 15. Folyamatnevek sorszam nelkul
mongoQuery, linkPlatonDb, linkBaktaDb, linkDemux

# 16. Abszolut utvonalak
41 home/user
6 mnt/data

# 17. Workflow process names
41 folyamat

# 18. SLURM jobId-k (linkPlatonDb folyamathoz)
253085, 253086, 253087, 253088

# 19. Tobbsoros blokkok
A valodi naploban az exit status es a folyamat neve tobb sorra torik, ezert sima soronkenti grep helyett perl -0777 (slurp mod) kell.
