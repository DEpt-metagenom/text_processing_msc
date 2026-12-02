# 03 – Reguláris kifejezések: grep -P, perl, sed

## 1. Assembly azonosítók kinyerése (bacteria_metadata.tsv)
```bash
grep -oP 'GC[AF]_\d+\.\d' samples_files/bacteria_metadata.tsv | wc -l
grep -oP 'GC[AF]_\d+\.\d' samples_files/bacteria_metadata.tsv | head -n 5
```
```text
Darabszám: 80
GCF_015775755.1
GCF_052692855.1
GCF_054990245.1
GCF_003369775.1
GCF_019857545.1
```

## 2. BioSample azonosítók (SAMN + számok)
```bash
grep -oP 'SAMN\d+' samples_files/bacteria_metadata.tsv | head -n 5
```
```text
SAMN16960798
SAMN51178262
SAMN27009147
SAMN09469677
SAMN19950568
```

## 3. Törzsek nevei (strain= nélkül)
```bash
grep -oP 'strain=\K[^\t]+' samples_files/bacteria_metadata.tsv | head -n 5
```
```text
DK1622::pDPO-Mxn116-Pvan-Tpase
CBUSCCJ0003
CCONP8I1-2
Y31
SRRSH1120
```

## 4. Faj neve és genomméret tabulátorral elválasztva
```bash
perl -ne 'print "$1\t$2\n" if /\t([A-Z][a-z]+ [a-z]+).*?\t(\d{6,})\t/' samples_files/bacteria_metadata.tsv | head -n 5
```
```text
Myxococcus xanthus	9201039
Campylobacter jejuni	1839591
Campylobacter concisus	1842718
Pseudomonas aeruginosa	6831076
Pseudomonas aeruginosa	7109827
```

## 5. Időbélyegek és óra:perc:másodperc kinyerése (nextflow.log)
```bash
grep -oP '^[A-Z][a-z]{2}-\d{2} \d{2}:\d{2}:\d{2}\.\d{3}' samples_files/nextflow.log | head -n 3
grep -oP '^[A-Z][a-z]{2}-\d{2} \K\d{2}:\d{2}:\d{2}' samples_files/nextflow.log | head -n 3
```
```text
--- Teljes időbélyeg ---
Mar-12 09:14:03.025
Mar-12 09:14:03.114
Mar-12 09:14:03.654
--- Óra:perc:másodperc ---
09:14:03
09:14:03
09:14:03
```

## 6. Task hash azonosítók [xx/yyyyyy] (nextflow.log)
```bash
grep -oP '\[[0-9a-f]{2}/[0-9a-f]{6}\]' samples_files/nextflow.log | sort -u | head -n 5
```
```text
[00/a5f7c8]
[04/99482b]
[1f/ce2460]
[23/4063ae]
[29/5f2473]
```

## 7. Hibás folyamatok nevei (Error executing process)
```bash
grep -oP "Error executing process > '\K[^']+" samples_files/nextflow.log
```
```text
PROKKA (sample06)
SPADES (sample03)
```

## 8. Kilépési kódok (exit status)
```bash
grep -oP 'terminated with an error exit status \(\K\d+' samples_files/nextflow.log
```
```text
1
137
```
Magyarázat: A `137` a `SPADES (sample03)` memóriatúllépéséhez (OOM), az `1` pedig a `PROKKA (sample06)` hibájához tartozik.

## 9. Dátumok átalakítása NN.HH.ÉÉÉÉ alakra (első 3 sor)
```bash
perl -pe 's/(\d{4})-(\d\d)-(\d\d)/$3.$2.$1/' samples_files/bacteria_metadata.tsv | head -n 3
```
```text
assembly_accession	biosample	organism_name	infraspecific_name	assembly_level	seq_rel_date	genome_size	gc_percent	asm_submitter
GCF_015775755.1	SAMN16960798	Myxococcus xanthus	strain=DK1622::pDPO-Mxn116-Pvan-Tpase	Complete Genome	07.12.2020	9201039	69.000000	Helmholtz Institute for Pharmaceutical Research Saarland
GCF_052692855.1	SAMN51178262	Campylobacter jejuni	strain=CBUSCCJ0003	Complete Genome	17.09.2025	1839591	30.000000	Chungbuk National University
```

## 10. Szervezetnév rövidítése (Escherichia coli -> E. coli)
```bash
perl -F'\t' -lane 'if ($. > 1) { $F[2] =~ s/^([A-Z])[a-z]+/$1./; } print join("\t", @F)' samples_files/bacteria_metadata.tsv | head -n 4
```
```text
assembly_accession	biosample	organism_name	infraspecific_name	assembly_level	seq_rel_date	genome_size	gc_percent	asm_submitter
GCF_015775755.1	SAMN16960798	M. xanthus	strain=DK1622::pDPO-Mxn116-Pvan-Tpase	Complete Genome	2020-12-07	9201039	69.000000	Helmholtz Institute for Pharmaceutical Research Saarland
GCF_052692855.1	SAMN51178262	C. jejuni	strain=CBUSCCJ0003	Complete Genome	2025-09-17	1839591	30.000000	Chungbuk National University
GCF_054990245.1	SAMN27009147	C. concisus	strain=CCONP8I1-2	Complete Genome	2026-02-12	1842718	39.500000	University of Bern
```

## 11. strain= előtag cseréje zárójeles törzsnévre
```bash
perl -pe 's/strain=([^\t]+)/($1)/g' samples_files/bacteria_metadata.tsv | head -n 3
```
```text
assembly_accession	biosample	organism_name	infraspecific_name	assembly_level	seq_rel_date	genome_size	gc_percent	asm_submitter
GCF_015775755.1	SAMN16960798	Myxococcus xanthus	(DK1622::pDPO-Mxn116-Pvan-Tpase)	Complete Genome	2020-12-07	9201039	69.000000	Helmholtz Institute for Pharmaceutical Research Saarland
GCF_052692855.1	SAMN51178262	Campylobacter jejuni	(CBUSCCJ0003)	Complete Genome	2025-09-17	1839591	30.000000	Chungbuk National University
```

## 12. sampleNN cseréje S_NN-re (nextflow.log minta)
```bash
perl -pe 's/sample(\d+)/S_$1/g' samples_files/nextflow.log | grep 'S_' | head -n 4
```
```text
Mar-12 09:14:07.104 [Task submitter] INFO  nextflow.Session - [8c/7d6277] Submitted process > FASTQC (S_01)
Mar-12 09:14:08.238 [Task submitter] INFO  nextflow.Session - [d8/1045d1] Submitted process > FASTP (S_01)
Mar-12 09:14:12.828 [Task submitter] INFO  nextflow.Session - [d6/70dd97] Submitted process > SPADES (S_01)
Mar-12 09:14:15.980 [Task submitter] INFO  nextflow.Session - [d8/ae3550] Submitted process > PROKKA (S_01)
```

## 13. Kapcsolók és paraméterek az első sorból (nextflow.real.log)
```bash
head -n 1 samples_files/nextflow.real.log | grep -oP '\-\-?\w+[\w-]*'
```
```text
-16
-with-report
-with-timeline
-with-dag
-with-trace
--runDirectory
-resume
--outDir
```

## 14. Nextflow verziószáma (nextflow.real.log)
```bash
grep -oP 'version \K\d+\.\d+\.\d+' samples_files/nextflow.real.log | head -n 1
```
```text
24.10.5
```

## 15. Submitted process folyamatnevek zárójeles sorszám nélkül
```bash
grep -oP 'Submitted process > \K[^(\s]+' samples_files/nextflow.real.log | sort -u
```
```text
linkBaktaDb
linkDemux
linkPlatonDb
mongoQuery
```

## 16. Abszolút elérési utak könyvtáranként (nextflow.real.log)
```bash
grep -oP '(?<=\s)/[\w./-]+' samples_files/nextflow.real.log | sed -E 's|^/([^/]+/[^/]+).*|\1|' | sort | uniq -c | sort -rn
```
```text
     41 home/user
      6 mnt/data
```

## 17. Workflow process names szétbontása és darabszáma
```bash
perl -ne 'if (/Workflow process names \[dsl2\]: (.+)/) { @p = split /, /, $1; print scalar(@p), " folyamat:\n"; print "$_\n" for @p }' samples_files/nextflow.real.log | head -n 10
```
```text
41 folyamat:
runAntiCS
runDnaApler
linkPlatonDb
runAbricateSum
runMeFinder
runKraken2ChrPls
runPlaton
runRacon
runStaphScan
```

## 18. SLURM jobId azonosítók és kapcsolódó folyamatok
```bash
grep -B 1 -oP 'jobId: \K\d+' samples_files/nextflow.real.log
```
```text
253085
253086
253087
253085
253088
```

## 19. Többsoros blokkok kezelése a valódi naplóban
Magyarázat: A valódi `nextflow.real.log` fájlban a hibaüzenet (`Error executing process > '...'`) és az `exit status` külön sorokban vagy több sorral lejjebb található, ezért soronkénti `grep` helyett többsoros illesztésre van szükség (pl. `perl -0777 -ne` vagy `grep -Pzo` módosítóval, ahol a `/s` kapcsolóval a pont `.` az újsor karakterre is illeszkedik).
