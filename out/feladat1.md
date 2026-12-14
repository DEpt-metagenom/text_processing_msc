# 1. feladat - bash

## 1. Sorok, szavak, karakterek (pg2701.txt)
wc samples_files/gutenberg/pg2701.txt
  22316  215838 1253974 samples_files/gutenberg/pg2701.txt

## 2. whale elofordulasok
grep -ic "whale" samples_files/gutenberg/pg2701.txt -> 1620
grep -iwc "whale" samples_files/gutenberg/pg2701.txt -> 1183

## 3. grep_ex1.txt
grep -n "^an" samples_files/grep_ex1.txt:
8:an
9:an-organic

grep -nv "an" samples_files/grep_ex1.txt:
1:apple
4:fig
6:every
7:Any

## 4. numbers.txt rendezes
sort samples_files/numbers.txt -> 1 10 2 251 30
sort -n samples_files/numbers.txt -> 1 2 10 30 251
Kulonbseg: a sima sort ABC-rendben (karakterenkent) rendez, a -n pedig szamertek szerint.

## 5. fruit_data.txt ar szerint csokkeno
sort -k3 -nr samples_files/fruit_data.txt
apple  10  4.5
apple  25  4.0
cherry  15  2.3
banana  20  1.2

## 6. es 10. Top 20 szo (mentve: out/top20.txt)
tr -cs "A-Za-z" "\n" < samples_files/gutenberg/pg2701.txt | tr "A-Z" "a-z" | sort | uniq -c | sort -rn | head -20 | tee out/top20.txt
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

## 7. Kulonbozo es egyszer elofordulo szavak
Kulonbozo szavak (sort -u | wc -l): 17136
Egyszer elofordulo szavak (uniq -c | grep -c "^ *1 "): 7417

## 8. compare_text1.txt vs compare_text2.txt
Csak az elsoben (comm -23):
A Garden of Talking Flowers
Through the Looking Glass

Csak a masodikban (comm -13):
A Curious Oyster
A Garden of Singing Flowers
Through the Looking-Glass

Mindkettoben (comm -12):
Alice in Wonderland
Jabberwocky
Mad Hatter's Tea Party
The Cheshire Cat
The Pool of Tears
The Red Queen
The White Rabbit

## 9. paste
paste samples_files/paste_file1.txt samples_files/paste_file2.txt
apple	22
banana	11
cherry	53
orange	8
