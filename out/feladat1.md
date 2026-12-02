# 01 – Bash: grep, wc, sort, uniq, pipe

## 1. Sorok, szavak és karakterek száma (pg2701.txt)
```bash
wc samples_files/gutenberg/pg2701.txt
```
```text
  22316  215838 1253974 samples_files/gutenberg/pg2701.txt
```

## 2. 'whale' szó előfordulása (kis-nagybetűtől függetlenül és egész szóként)
```bash
grep -ic 'whale' samples_files/gutenberg/pg2701.txt
grep -iwc 'whale' samples_files/gutenberg/pg2701.txt
```
```text
Kis-nagybetűtől függetlenül: 1620 sor
Egész szóként: 1183 sor
```

## 3. 'an'-nal kezdődő és 'an'-t nem tartalmazó sorok (grep_ex1.txt)
```bash
grep -n '^an' samples_files/grep_ex1.txt
grep -nv 'an' samples_files/grep_ex1.txt
```
```text
--- 'an'-nal kezdődő sorok ---
8:an
9:an-organic
--- 'an'-t nem tartalmazó sorok ---
1:apple
4:fig
6:every
7:Any
```

## 4. Szöveges és numerikus rendezés (numbers.txt)
```bash
sort samples_files/numbers.txt
sort -n samples_files/numbers.txt
```
```text
--- Szöveges (ABC) rendezés ---
1 10 2 251 30 
--- Numerikus rendezés ---
1 2 10 30 251 
```
Különbség: a sima `sort` karakterenként (lexikografikusan, mint a szöveget) rendez, ezért pl. a `10` a `2` elé kerül; a `sort -n` valódi számérték szerint növekvő sorrendbe teszi őket.

## 5. Gyümölcsök rendezése ár szerint csökkenő sorrendben (fruit_data.txt)
```bash
sort -k3 -nr samples_files/fruit_data.txt
```
```text
apple  10  4.5
apple  25  4.0
cherry  15  2.3
banana  20  1.2
```

## 6. és 10. Top 20 leggyakoribb szó mentése (out/top20.txt)
```bash
tr -cs 'A-Za-z' '\n' < samples_files/gutenberg/pg2701.txt | tr 'A-Z' 'a-z' | sort | uniq -c | sort -rn | head -20 | tee out/top20.txt
```
```text
  14727 the
   6746 of
   6514 and
   4805 a
   4709 to
   4244 in
   3100 that
   2537 it
   2532 his
   2127 i
   1900 he
   1827 s
   1822 but
   1770 with
   1753 as
   1748 is
   1647 was
   1644 for
   1544 all
   1441 this
```

## 7. Különböző szavak és egyszer előforduló szavak száma
```bash
tr -cs 'A-Za-z' '\n' < samples_files/gutenberg/pg2701.txt | tr 'A-Z' 'a-z' | sort -u | wc -l
tr -cs 'A-Za-z' '\n' < samples_files/gutenberg/pg2701.txt | tr 'A-Z' 'a-z' | sort | uniq -c | grep -c '^ *1 '
```
```text
Különböző szavak száma: 17136
Pontosan egyszer előforduló szavak száma: 7417
```

## 8. Fájlok összehasonlítása (compare_text1.txt és compare_text2.txt)
```bash
comm -23 <(sort samples_files/compare_text1.txt) <(sort samples_files/compare_text2.txt)
comm -13 <(sort samples_files/compare_text1.txt) <(sort samples_files/compare_text2.txt)
comm -12 <(sort samples_files/compare_text1.txt) <(sort samples_files/compare_text2.txt)
```
```text
--- Csak az elsőben ---
A Garden of Talking Flowers
Through the Looking Glass
--- Csak a másodikban ---
A Curious Oyster
A Garden of Singing Flowers
Through the Looking-Glass
--- Mindkettőben ---
Alice in Wonderland
Jabberwocky
Mad Hatter's Tea Party
The Cheshire Cat
The Pool of Tears
The Red Queen
The White Rabbit
```

## 9. Oszloponkénti összefűzés tabulátorral (paste)
```bash
paste samples_files/paste_file1.txt samples_files/paste_file2.txt
```
```text
apple	22
banana	11
cherry	53
orange	8
	
```
