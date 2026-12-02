# 02 – awk: számolás, napló és táblázat ellenőrzése

## 1. Gyümölcsök összesítése (fruit_data.txt)
```bash
awk '{s[$1]+=$2} END {for (k in s) printf "%-10s %5d\n", k, s[k]}' samples_files/fruit_data.txt | sort
```
```text
apple         35
banana        20
cherry        15
```

## 2. Feladatok státusz szerint (trace.txt)
```bash
awk -F'\t' 'NR>1 {c[$4]++} END {for (k in c) print k, c[k]}' samples_files/trace.txt | sort
```
```text
COMPLETED 40
FAILED 2
```

## 3. Feladatok folyamatonként (trace.txt)
```bash
awk -F'\t' 'NR>1 {split($3, a, " "); c[a[1]]++} END {for (k in c) print k, c[k]}' samples_files/trace.txt | sort
```
```text
AMRFINDER 8
FASTP 8
FASTQC 8
PROKKA 9
SPADES 9
```
Magyarázat: Alapból 8 minta futott le minden folyamatban, de a `SPADES (sample03)` és a `PROKKA (sample06)` elsőre hibával leállt (`FAILED`), és a pipeline újrapróbálta (retry) őket, ezért szerepelnek 9-szer a naplóban.

## 4. Sikertelen feladatok és a leghosszabb futásidő (trace.txt)
```bash
awk -F'\t' 'NR>1 {if ($4=="FAILED") print $3, $5; if ($7+0 > max) {max=$7+0; max_name=$3}} END {print max_name, max}' samples_files/trace.txt
```
```text
SPADES (sample03) 137
PROKKA (sample06) 1
SPADES (sample07) 717
```

## 5. Naplószintek előfordulása (nextflow.log)
```bash
awk 'match($0, /(INFO|DEBUG|WARN|ERROR) /, m) {c[m[1]]++} END {for (k in c) print k, c[k]}' samples_files/nextflow.log | sort
```
```text
DEBUG 41
ERROR 2
INFO 45
WARN 2
```

## 6. Submitted üzenetek percenként (nextflow.log)
```bash
awk '/Submitted/ {c[substr($2, 1, 5)]++} END {for (k in c) print k, c[k]}' samples_files/nextflow.log | sort
```
```text
09:14 14
09:15 16
09:16 12
```

## 7. Baktérium fajok és átlagos genomméret (legalább 2 genom esetén)
```bash
awk -F'\t' 'NR>1 {split($3, a, " "); sp=a[1]" "a[2]; cnt[sp]++; sum[sp]+=$7} END {for (sp in cnt) if (cnt[sp]>=2) printf "%-28s %d %.0f\n", sp, cnt[sp], sum[sp]/cnt[sp]}' samples_files/bacteria_metadata.tsv | sort
```
```text
Bacillus subtilis            2 4190468
Enterobacter hormaechei      2 4983230
Escherichia coli             6 5080646
Klebsiella pneumoniae        6 5738658
Pseudomonas aeruginosa       5 6634927
Salmonella enterica          2 4870346
Xanthomonas oryzae           2 4736136
```

## 8. Átlagos GC% és a legnagyobb genom (bacteria_metadata.tsv)
```bash
awk -F'\t' 'NR>1 {gc+=$8; n++; if ($7+0 > max) {max=$7+0; name=$3}} END {printf "%.2f %s %d\n", gc/n, name, max}' samples_files/bacteria_metadata.tsv
```
```text
50.14 Streptomyces canus 12157638
```

## 9. Dátumok átformázása és évenkénti összesítése (sample_date.txt)
Miért nem volt jó az eredeti: az awk alapértelmezett mezőelválasztója a szóköz/tabulátor, ezért a `2022-08-11` egyetlen mezőként (`$2`) jelent meg, míg `$3` és `$4` üres maradt. A `-F'[\t-]'` elválasztóval a kötőjeleknél is szétbontja a dátumot.
```bash
awk -F'[\t-]' 'BEGIN {OFS="\t"; print "year", "month", "day", "formatted"} {print $2, $3, $4, $2"/"$3"/"$4; samples[$2]++} END {for (y in samples) printf "%d sample(s) from %d\n", samples[y], y}' samples_files/sample_date.txt
```
```text
year	month	day	formatted
2022	08	11	2022/08/11
2023	09	02	2023/09/02
2023	10	14	2023/10/14
2023	11	28	2023/11/28
1 sample(s) from 2022
3 sample(s) from 2023
```

## 10. Nem időbélyeggel kezdődő sorok (nextflow.real.log)
```bash
awk '!/^[A-Z][a-z][a-z]-[0-9][0-9] / {c++} END {print c}' samples_files/nextflow.real.log
```
```text
1420
```
Tartalmuk és probléma: Ezek többsoros konfigurációs blokkok és Java hibaüzenetek (stack trace). Ha ezeket nem szűrjük ki, a bennük szereplő `DEBUG`, `INFO` vagy `WARN` szavak hamis találatokat adnának a szintenkénti számlálásnál.

## 11. Naplószintek és a DEBUG aránya az időbélyeges sorokban (nextflow.real.log)
```bash
awk '/^[A-Z][a-z][a-z]-[0-9][0-9] / && match($0, /(DEBUG|INFO|WARN|ERROR) /, m) {c[m[1]]++; tot++} END {for (k in c) print k, c[k]; printf "DEBUG arany: %.2f%%\n", (c["DEBUG"]/tot)*100}' samples_files/nextflow.real.log | sort
```
```text
DEBUG 220
DEBUG arany: 94.83%
INFO 10
WARN 2
```

## 12. Bejegyzések száma szálanként (nextflow.real.log)
```bash
awk '/^[A-Z][a-z][a-z]-[0-9][0-9] / && match($0, /\[[^\]]+\]/, m) {c[m[0]]++} END {for (k in c) print c[k], k}' samples_files/nextflow.real.log | sort -rn
```
```text
210 [main]
8 [Task submitter]
4 [Task monitor]
3 [SIGINT handler]
2 [Actor Thread 40]
1 [TaskFinalizer-1]
1 [Actor Thread 59]
1 [Actor Thread 32]
1 [Actor Thread 30]
1 [Actor Thread 26]
```
A legaktívabb szál a `[main]` (210 bejegyzéssel).

## 13. Futás időtartama az első és utolsó időbélyeg között (nextflow.real.log)
```bash
awk '/^[A-Z][a-z][a-z]-[0-9][0-9] / {split($2, t, ":"); sec=t[1]*3600+t[2]*60+t[3]; if (!first) first=sec; last=sec} END {printf "Idotartam: %.3f masodperc (%.2f perc)\n", last-first, (last-first)/60}' samples_files/nextflow.real.log
```
```text
Idotartam: 13.612 masodperc (0.23 perc)
```

## 14. A futás megszakításának pillanata (SIGINT / Killing running tasks)
```bash
awk '/SIGINT|Killing running tasks/ {print "--- Talalat (sor "NR") ---"; print prev; print $0; getline; print $0} {prev=$0}' samples_files/nextflow.real.log
```
```text
--- Talalat (sor 257) ---
Nov-16 17:39:05.360 [Task submitter] INFO  nextflow.Session - [38/4374c4] Submitted process > linkDemux (1)
Nov-16 17:39:08.700 [SIGINT handler] DEBUG nextflow.Session - Session aborted -- Cause: SIGINT
Nov-16 17:39:08.732 [SIGINT handler] DEBUG nextflow.Session - The following nodes are still active:
--- Talalat (sor 449) ---
Nov-16 17:39:08.742 [Task monitor] DEBUG n.processor.TaskPollingMonitor - <<< barrier arrives (monitor: local) - terminating tasks monitor poll loop
Nov-16 17:39:08.745 [SIGINT handler] DEBUG nextflow.Session - 
Thread[#129,Actor Thread 34,5,main]
--- Talalat (sor 1074) ---

Thread[#165,SIGINT handler,9,system]
  java.base@21-internal/java.lang.Thread.dumpThreads(Native Method)
--- Talalat (sor 1646) ---
Nov-16 17:39:08.748 [main] DEBUG nextflow.Session - Session await > all barriers passed
Nov-16 17:39:08.756 [main] WARN  n.processor.TaskPollingMonitor - Killing running tasks (3)
Nov-16 17:39:08.776 [main] DEBUG n.trace.WorkflowStatsObserver - Workflow completed > WorkflowStats[succeededCount=1; failedCount=0; ignoredCount=0; cachedCount=2; pendingCount=0; submittedCount=1; runningCount=-1; retriesCount=0; abortedCount=3; succeedDuration=8.6s; failedDuration=0ms; cachedDuration=4.4s;loadCpus=-2; loadMemory=0; peakRunning=3; peakCpus=12; peakMemory=70 GB; ]
```
