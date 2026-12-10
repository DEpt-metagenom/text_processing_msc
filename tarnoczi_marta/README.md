# A bélmikrobiom és a mentális egészség kapcsolatának vizsgálata kis nyelvi modellel

**Készítette:** Tarnóczi Márta

## 1. A projekt célja

A projekt célja a bélmikrobiom és a mentális egészség közötti kapcsolat vizsgálata tudományos publikációk absztraktjainak automatizált feldolgozásával.

A bél-agy tengely (gut-brain axis) a gastrointestinalis rendszer és a központi idegrendszer közötti kétirányú kommunikációs rendszer. A projekt során egy lokálisan futtatott kis nyelvi modell segítségével strukturált információkat nyerek ki a témával kapcsolatos publikációkból.

A feldolgozás során vizsgált információk:

- Mentális és neurodevelopmentális betegségek
- Mikroorganizmusok
- Biológiai mechanizmusok
- A vizsgálat típusa
- A publikáció fő megállapítása
- A tudományos bizonyíték jellege

## 2. Adatgyűjtés

Az adatgyűjtés automatikusan történik a PubMed adatbázisból, a Biopython Entrez moduljának segítségével.

A kereséshez használt kifejezés:

```
(gut microbiome OR gut microbiota OR gut-brain axis)
AND (mental health OR depression OR anxiety)
AND hasabstract AND english[Language]
```

A végleges feldolgozás során 30 angol nyelvű, absztrakttal rendelkező publikáció lekérése a cél. A fejlesztés és a promptoptimalizálás öt publikációból álló tesztadatbázison történt.

A publikációk azonosítása a PubMed-azonosító (PMID) alapján történik.

## 3. Szövegtisztítás és normalizálás

A nyelvi modell meghívása előtt az absztraktok előfeldolgozáson esnek át:

- HTML-elemek eltávolítása BeautifulSoup segítségével.
- Unicode-normalizálás NFC-formátumban.
- Felesleges szóközök és sortörések eltávolítása reguláris kifejezésekkel.
- Üres absztraktok kiszűrése.
- UTF-8 karakterkódolás alkalmazása a fájlok mentésekor.

A tudományos szövegek eredeti kis- és nagybetűit, valamint írásjeleit az előfeldolgozás során megtartottam, mivel ezek jelentőséggel bírhatnak a biológiai és orvosi terminológiában.

## 4. Alkalmazott nyelvi modell

A projekt során az Ollama segítségével lokálisan futtatott Qwen 2.5:3B modellt alkalmaztam.

| Paraméter | Érték |
|---|---|
| Modell | qwen2.5:3b |
| Paraméterszám | 3 milliárd |
| Futtatási környezet | GitHub Codespaces |
| Processzor | 2 CPU |
| Memória | 7,8 GiB |
| GPU | Nem áll rendelkezésre |
| Temperature | 0 |
| Kimeneti formátum | JSON |
| Maximális próbálkozások száma | 3 |

A modell kiválasztásánál fontos szempont volt az alacsonyabb memóriaigény és a GPU nélküli futtathatóság.

## 5. Telepítés és futtatás

### Szükséges Python-csomagok

- biopython
- beautifulsoup4
- ollama

A függőségek telepítése:

```bash
pip install -r requirements.txt
```

### Ollama telepítése Linux-környezetben

```bash
sudo apt-get update
sudo apt-get install -y zstd
curl -fsSL https://ollama.com/install.sh | sh
```

Az Ollama szerver indítása:

```bash
nohup ollama serve > /tmp/ollama.log 2>&1 &
```

A nyelvi modell letöltése:

```bash
ollama pull qwen2.5:3b
```

A PubMed adatbázis használatához szükséges e-mail-cím környezeti változóként adható meg:

```bash
export NCBI_EMAIL="your_email@example.com"
```

A teljes pipeline futtatása a projekt könyvtárából:

```bash
python pipeline.py
```

A program automatikusan elvégzi az adatgyűjtést, a szövegtisztítást, a nyelvi modellel történő elemzést, a validációt, az eredmények összesítését és a teljesítményadatok mentését.

## 6. Strukturált információkinyerés és validáció

A nyelvi modell minden absztrakthoz az alábbi JSON-struktúrában adja vissza az eredményeket:

```json
{
    "mental_health_conditions": [],
    "microorganisms": [],
    "biological_mechanisms": [],
    "study_type": "",
    "main_finding": "",
    "evidence_direction": ""
}
```

A tudományos bizonyíték jellegének meghatározásához négy kategória áll rendelkezésre:

- Association
- Causal evidence
- No association
- Unclear

A modell válaszát egy külön validáló függvény ellenőrzi. Az ellenőrzés kiterjed a JSON-formátumra, a kötelező mezők meglétére, az adattípusokra és az engedélyezett bizonyítékkategóriákra.

Hibás válasz esetén a program a hibaüzenettel kiegészíti a promptot, és újrapróbálkozik. Három sikertelen próbálkozás után a következő dokumentum feldolgozásával folytatódik a program.

A nyers modellválaszok külön szöveges fájlokban kerülnek mentésre.

## 7. Promptoptimalizálás és modellhibák

A fejlesztés során három különböző promptverziót teszteltem ugyanazon az öt tudományos absztrakton.

### 7.1. Első promptverzió (V1)

Az első prompt általános utasításokat tartalmazott a strukturált információkinyeréshez.

Mind az öt dokumentum feldolgozása sikeres volt, azonban a formai helyesség ellenére több tartalmi hibát azonosítottam.

**1. hiba – Mikroorganizmusok helytelen besorolása**

PMID: 39273008

A modell a Lactobacillus és Bifidobacterium mellett a microbiome, metabolites és hormones kifejezéseket is mikroorganizmusként azonosította.

Ezek nem konkrét mikroorganizmusok, ezért a következő promptverzióban kizárólag konkrét mikrobiális taxonok megadását engedélyeztem.

**2. hiba – Biológiai mechanizmusok kihagyása**

PMID: 36963238

A modell üresen hagyta a biological_mechanisms mezőt, annak ellenére, hogy az absztraktban szerepelt a dysbiosis, a mikrobiális metabolitok változása és a bél-agy tengely szabályozása.

A következő promptverzióban részletesebb utasításokat adtam a biológiai mechanizmusok felismerésére.

**3. hiba – Neurológiai betegségek téves besorolása**

PMID: 34450312

A modell a Parkinson-kórt, a migrént és az epilepsziát is a mental_health_conditions kategóriába sorolta.

A prompt módosítása során egyértelműen elkülönítettem a neurológiai betegségeket a pszichiátriai és neurodevelopmentális kórképektől.

**4. hiba – Hiányos információkinyerés**

PMID: 34450312

A modell nem azonosította az idegrendszeri fejlődést és a neurotranszmisszió modulációját, annak ellenére, hogy ezek szerepeltek az absztraktban.

### 7.2. Második promptverzió (V2)

A második prompt részletesebb kategóriadefiníciókat és konkrét példákat tartalmazott.

A módosítások eredményeként:

- Megszűnt a mikroorganizmusok korábban azonosított téves besorolása.
- A neurológiai betegségek kikerültek a mentális betegségek kategóriájából.
- Több biológiai mechanizmust azonosított a modell.

Ugyanakkor új probléma jelentkezett: a modell hajlamos volt a promptban megadott példákat akkor is visszaadni, amikor azok nem szerepeltek az absztraktban.

Például a 36963238 azonosítójú publikációnál a neurotransmission, immune signaling, hormonal regulation és vagal communication kifejezéseket is felsorolta, annak ellenére, hogy az absztrakt nem támasztotta alá ezeket.

Ez a jelenség a prompt példái által kiváltott torzításra és hallucinációra utal.

### 7.3. Harmadik promptverzió (V3)

A harmadik promptverzióból eltávolítottam a biológiai mechanizmusokra vonatkozó konkrét példákat.

Ehelyett a modell az alábbi utasításokat kapta:

- Az absztrakt eredeti terminológiájának használata.
- Kizárólag a szöveg által alátámasztott mechanizmusok kinyerése.
- Külső ismeretekből származó információk kizárása.
- A fő megállapítás bélmikrobiomra és mentális egészségre történő fókuszálása.

A harmadik promptverzió alkalmazásával csökkent a nem alátámasztott biológiai mechanizmusok előfordulása, miközben a mikroorganizmusok és a betegségek kategorizálásában elért javulás megmaradt.

A modell azonban továbbra sem működött hibátlanul. A 36963238 azonosítójú publikációnál például a mentális betegségek és a biológiai mechanizmusok mezője üres maradt, annak ellenére, hogy a releváns információk szerepeltek az absztraktban.

A végleges feldolgozáshoz a harmadik promptverziót választottam.

### 7.4. A promptverziók összehasonlítása

| Vizsgált szempont | V1 | V2 | V3 |
|---|---|---|---|
| Érvényes JSON-válaszok | 5/5 | 5/5 | 5/5 |
| Mikroorganizmusok besorolása | Hibás | Javult | Javult |
| Neurológiai betegségek kizárása | Hibás | Javult | Javult |
| Biológiai mechanizmusok | Hiányos | Hallucinációk | Javult, de hiányos |
| Fő megállapítás relevanciája | Megfelelő | Részben megfelelő | Javult |

Az összehasonlítás kvalitatív értékelésen alapul, nem teljes körű, annotált referencia-adatbázison végzett pontosságmérésen.

## 8. Eredmények aggregálása

A strukturált eredmények összesítése a Python Counter moduljának segítségével történik.

Az aggregálás során:

- Egységesítem a kis- és nagybetűket.
- Kiszűröm az üres értékeket.
- Dokumentumonként csak egyszer számolom az azonos kifejezéseket.
- Gyakoriság szerint rendezem az eredményeket.

Az összesített adatok CSV-formátumban kerülnek mentésre.

A különböző szinonimák és rövidítések automatikus összevonása nem része a jelenlegi implementációnak.
### 8.1. A végleges feldolgozás szakmai eredményei

A 30 tudományos publikáció feldolgozása során a leggyakrabban azonosított mentális egészséggel kapcsolatos állapotok a szorongás (8 dokumentum), a depresszió (7 dokumentum), a szkizofrénia (3 dokumentum) és a major depresszív zavar (3 dokumentum) voltak.

A mikroorganizmusok közül a Bifidobacterium és a Lactobacillus fordult elő a leggyakrabban, egyaránt két dokumentumban. További azonosított mikrobiális taxonok voltak többek között a Ruminococcus, a Parabacteroides, az Enterococcus és az Escherichia coli.

A modell által azonosított biológiai mechanizmusok között szerepeltek:

- A neurotranszmisszió és a neurotranszmitterek metabolizmusa.
- A vagus idegen keresztüli kommunikáció.
- Az immunrendszer aktivációja és szabályozása.
- A neuroinflammáció és az oxidatív stressz.
- A bélmikrobiom diszbiózisa.
- A bélpermeabilitás megváltozása.
- A hypothalamus–hypophysis–mellékvese (HPA) tengely szabályozása.
- A rövid szénláncú zsírsavak (SCFA) és a triptofán metabolizmusa.

A modell 26 publikációt összefoglaló közleményként, egyet szisztematikus áttekintésként, egyet prospektív megfigyeléses vizsgálatként, egyet eset-kontroll vizsgálatként azonosított. Egy publikáció esetében a vizsgálat típusa nem volt meghatározható.

A bizonyíték jellegét a modell mind a 30 publikáció esetében Association kategóriába sorolta. Ez a modell kategorizálásának eredménye, nem pedig az oksági összefüggések hiányának független tudományos igazolása.

### 8.2. A végleges feldolgozás során megfigyelt tartalmi korlátok

A promptoptimalizálás ellenére a nagyobb adatállomány feldolgozása során ismét megjelentek kategorizálási hibák.

A modell például az Alzheimer-kórt, a Parkinson-kórt, a sclerosis multiplexet és a Huntington-kórt is a mentális betegségek kategóriájába sorolta, annak ellenére, hogy a prompt a neurológiai betegségek kizárását írta elő.

A biológiai mechanizmusok között olyan általános vagy önmagukban mechanizmusnak nem tekinthető kifejezések is megjelentek, mint a biological sex, a central nervous system és a gut microbiota.

Az aggregálás további korlátja, hogy az azonos jelentésű, de eltérő formában megadott kifejezések külön kerülnek összesítésre. Ilyen például a vagal nerve és a vagus nerve, illetve a HPA axis és a hypothalamic-pituitary-adrenal (HPA) axis.

A tapasztalatok alapján a promptoptimalizálás javíthatja az információkinyerés minőségét, azonban nem garantálja a szemantikailag helyes kategorizálást minden dokumentum esetében.

Az eredmények a nyelvi modell nyers, automatikusan aggregált információkinyerését reprezentálják, nem manuálisan validált szakirodalmi elemzést.

## 9. Kimeneti fájlok

A program eredményei az out könyvtárban találhatók.

| Fájl vagy könyvtár | Tartalom |
|---|---|
| documents.json | A tisztított publikációs absztraktok |
| results.json | A validált, strukturált modellválaszok |
| summary.csv | A kinyert információk gyakorisági összesítése |
| performance.csv | A modell teljesítményadatai |
| raw_responses/ | A nyers modellválaszok |
| baseline/ | Az első promptverzió eredményei |
| prompt_v2/ | A második promptverzió eredményei |
| prompt_v3/ | A harmadik promptverzió eredményei |
| pilot_final/ | A teljesítményméréssel kiegészített tesztfuttatás |
### A kimeneti fájlok közzététele és reprodukálhatósága

A GitHub repository tartalmazza a végleges feldolgozás strukturált eredményeit, az aggregált statisztikákat, a teljesítménymérési adatokat, valamint a sikeres nyers modellválaszokat és a promptoptimalizálás során keletkezett teszteredményeket.

A teljes PubMed-absztraktokat tartalmazó documents.json fájlok szerzői jogi megfontolások miatt nem kerültek feltöltésre. Ezeket a pipeline automatikusan előállítja.

A megszakított futtatás köztes mentései lokálisan kerültek megőrzésre.

Teljesen új feldolgozás indításához a meglévő out könyvtárat át kell nevezni, majd ismét futtatni kell a pipeline.py programot. Ellenkező esetben a program a korábban mentett eredmények alapján folytatja a feldolgozást.

A PubMed adatbázis folyamatos változása miatt egy későbbi futtatás során a keresés eredményei eltérhetnek az eredeti adatállománytól.

## 10. Teljesítménymérés

A modell teljesítményének méréséhez az Ollama által visszaadott token- és időadatokat használtam.

A performance.csv az alábbi oszlopokat tartalmazza:

- doc_id
- model
- chars
- prompt_tokens
- output_tokens
- seconds
- tokens_per_sec
- ok_json

A generálási sebesség meghatározása a generált tokenek számának és a generálás időtartamának hányadosával történik.

### Az öt dokumentumos tesztfuttatás eredményei

| Mutató | Érték |
|---|---:|
| Feldolgozott dokumentumok száma | 5 |
| Sikeres JSON-validáció | 100% |
| Újrapróbálkozások száma | 0 |
| Teljes modellfuttatási idő | 266,09 másodperc |
| Átlagos feldolgozási idő | 53,22 másodperc/dokumentum |
| Átlagos generálási sebesség | 4,15 token/másodperc |
| Összes bemeneti token | 3383 |
| Összes generált token | 645 |
| Teljes tokenmennyiség | 4028 |

A tesztfuttatás alapján a modell GPU nélküli környezetben is használható, azonban a feldolgozási sebesség korlátozott.

### A végleges futtatás eredményei

### A végleges futtatás eredményei

| Mutató | Érték |
|---|---:|
| Letöltött publikációk száma | 30 |
| Sikeresen feldolgozott publikációk | 30 |
| Dokumentumfeldolgozottság | 100% |
| Rögzített modellválaszok száma | 31 |
| Érvényes JSON-válaszok száma | 30 |
| Érvénytelen JSON-válaszok száma | 1 |
| Rögzített válaszok JSON-validációs sikeressége | 96,77% |
| Szerverleállások száma | 2 |
| Összesített sikeres modellfuttatási idő | 1460,93 másodperc |
| Átlagos feldolgozási idő | 48,70 másodperc/dokumentum |
| Legrövidebb feldolgozási idő | 31,04 másodperc |
| Leghosszabb feldolgozási idő | 74,81 másodperc |
| Átlagos generálási sebesség | 4,09 token/másodperc |
| Összes mért bemeneti token | 21 733 |
| Összes mért generált token | 3680 |
| Teljes mért tokenmennyiség | 25 413 |

Az idő- és sebességstatisztikák számításakor kizárólag a sikeresen validált modellválaszokat vettem figyelembe. A sikertelen, hiányzó mérési adatokkal rendelkező próbálkozást kizártam az átlagok számításából.

Az összesített modellfuttatási idő nem tartalmazza a szerverleállások, az újraindítások és a hibakeresés teljes időtartamát. A performance.csv nem tartalmazza az összes olyan sikertelen API-hívást, amelynél nem érkezett feldolgozható modellválasz.

### Futtatás közben tapasztalt technikai problémák és megoldásuk

A végleges feldolgozás során az Ollama szerver két alkalommal leállt. Az első leállás három, a második leállás huszonöt sikeresen feldolgozott publikáció után következett be.

A futtatás során az alábbi technikai hibákat tapasztaltam:

- Hiányzó teljesítménymérési adatok (NoneType).
- Érvénytelen JSON-válasz (JSONDecodeError).
- Az Ollama szerver elérhetetlensége (HTTP 503).

A pipeline robusztusságának növelése érdekében az alábbi módosításokat végeztem el:

- A hiányzó teljesítménymérési értékek kezelése.
- A korábban letöltött dokumentumok automatikus visszatöltése.
- A már sikeresen feldolgozott publikációk átugrása.
- Az eredmények dokumentumonkénti automatikus mentése.
- A korábbi teljesítménymérési adatok megőrzése.
- A feldolgozás szabályozott megszakítása szerverleállás esetén.

A módosításoknak köszönhetően a feldolgozás újraindítás után a korábbi eredmények elvesztése nélkül folytatható volt.

Az Ollama szerver leállásának pontos oka nem volt egyértelműen meghatározható.

A végleges feldolgozás során mind a 30 publikációhoz sikerült érvényes, strukturált JSON-választ előállítani. A 100%-os dokumentumfeldolgozottság azonban nem jelenti a kinyert információk 100%-os tudományos pontosságát.

## 11. Korlátok és továbbfejlesztési lehetőségek

A projekt során alkalmazott kis nyelvi modell képes strukturált információk kinyerésére tudományos absztraktokból, azonban több korlátozó tényező is megfigyelhető:

- Hallucinációk és nem alátámasztott információk előfordulása.
- Releváns információk kihagyása.
- Szinonimák és rövidítések eltérő kezelése.
- Tudományos bizonytalanság nem minden esetben megfelelő visszaadása.
- Korlátozott feldolgozási sebesség CPU-alapú környezetben.
- Az absztraktok nem tartalmazzák a teljes publikáció minden információját.
- A JSON-validáció a formai helyességet ellenőrzi, nem a tudományos tartalom pontosságát.

A projekt továbbfejlesztési lehetőségei közé tartozik a biológiai terminológia egységesítése, az ontológiaalapú entitásnormalizálás, nagyobb nyelvi modellek összehasonlítása és manuálisan annotált referencia-adatbázis létrehozása.

## 12. Összegzés

A projekt egy automatizált, lokális nyelvi modellre épülő szövegfeldolgozási pipeline-t valósít meg, amely a PubMed adatbázisból származó tudományos absztraktok strukturált elemzésére alkalmas.

A promptoptimalizálás során megfigyelhető volt, hogy a pontosabb utasítások javíthatják az információkinyerést, ugyanakkor a túlzottan konkrét példák újabb hibákat is eredményezhetnek.

A kapott eredmények alapján a kis nyelvi modellek hasznos eszközök lehetnek a tudományos szakirodalom előzetes feldolgozásában, azonban az eredmények szakértői ellenőrzése továbbra is szükséges.

## 13. Felhasznált eszközök és adatforrások

- PubMed: https://pubmed.ncbi.nlm.nih.gov/
- Biopython: https://biopython.org/
- Ollama: https://ollama.com/
- Qwen 2.5: https://ollama.com/library/qwen2.5
- Beautiful Soup: https://www.crummy.com/software/BeautifulSoup/
- Python: https://www.python.org/
