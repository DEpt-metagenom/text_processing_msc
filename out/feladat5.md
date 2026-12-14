# 5. feladat - FASTA -> PHYLIP -> feherje FASTA

A konverzios szkript: Boer_Cecilia/fasta2phylip2prot.py
Futtatas: python3 Boer_Cecilia/fasta2phylip2prot.py samples_files/genes.fasta out/genes

Kimenetek:
- out/genes.phy: elso sor " 8 150", minden szekvencia sor 160 karakter (10 karakter nev + 150 nt)
- out/genes_names.tsv: seq1..seq8 megfeleltetes az eredeti neveknek
- out/genes_prot.fasta: 60 karakteres sorokra tordelt feherje szekvenciak

Megjegyzesek a transzlaciohoz:
- seq5 (phiX174_NP_040707): az N bazisu kodon (AAN) X-re fordult
- seq7 (phiX174_NP_040709): belso stopkodon (*) van a 31. aminosavnal, a program megtartja es kiirja
- Biopython ellenorzes: Seq(dna).translate() ugyanazt adja (N -> X, belso stop -> *)

Kiegeszito feladat (phix174.fasta, 5386 nt):
- Leghosszabb ORF: 427 aminosav, 2. leolvasasi keret, 1001-2284. nukleotid (F feherje)
- Komplementer szalhoz reverse complement kell (A<->T, C<->G, megforditva), igy 6 keret van
- PHYLIP-be csak azonos hosszu, igazitott szekvenciak tehetok, ezert a genomot gapekkel (-) kellene kipotozni
