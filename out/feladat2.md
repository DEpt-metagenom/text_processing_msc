# 2. feladat - awk

# 1. fruit_data.txt osszesites
apple         35
banana        20
cherry        15

# 2. trace.txt statuszok
COMPLETED 40
FAILED 2

# 3. Folyamatok szama (trace.txt)
AMRFINDER 8
FASTP 8
FASTQC 8
PROKKA 9
SPADES 9
(A SPADES es PROKKA azert 9, mert 1-1 minta elbukott es ujrafutott.)

# 4. Hibas es leghosszabb feladatok
Hibas: SPADES (sample03) exit 137, PROKKA (sample06) exit 1
Leghosszabb: SPADES (sample07) 717s

# 5. nextflow.log szintek
DEBUG 41
ERROR 2
INFO 45
WARN 2

# 6. Submitted uzenetek percenkent
09:14 14
09:15 10
09:16 6
09:17 6
09:18 6

# 7. bacteria_metadata.tsv fajok (>=2 genom, atlagos meret)
Bacillus subtilis            2 4190468
Enterobacter hormaechei      2 4983230
Escherichia coli             6 5080646
Klebsiella pneumoniae        6 5738658
Pseudomonas aeruginosa       5 6634927
Salmonella enterica          2 4870346
Xanthomonas oryzae           2 4736136

# 8. Atlagos GC% es legnagyobb genom
50.14 Streptomyces canus 12157638

# 9. reformat_dates.awk javitasa (-F"[\t-]")
Alapertelmezetten csak whitespace-re vag, a kotojelre nem, ezert a datum egyben marad.
-F"[\t-]" kapcsoloval kulon szedi az evet, honapot es napot.

# 10. nextflow.real.log nem idobelyeges sorok
1420 sor nem idobelyeggel kezdodik (konfig kiirasok, Java stack trace). Ha nem szurunk ra, fals talalatokat ad.

# 11. Szintek az idobelyeges sorokban
DEBUG 220 (94.83%)
INFO 10
WARN 2

# 12. Szalak
210 [main]
8 [Task submitter]
4 [Task monitor]

# 13. Futasi ido
15:54:57 - 15:56:03 -> 66 masodperc

# 14. Megszakitas (SIGINT)
1650: Mar-18 15:56:03.401 [SIGINT handler] DEBUG nextflow.Session - Session aborted -- Cause: SIGINT
1651: Mar-18 15:56:03.412 [SIGINT handler] DEBUG nextflow.Session - The following nodes are still active:
