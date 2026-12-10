# Az alváshiány hatása az emberi kognitív képességekre

## 1. A projekt bemutatása

A projekt célja egy automatizált szövegfeldolgozó pipeline létrehozása, amely az alváshiány emberi kognitív képességekre gyakorolt hatását vizsgálja tudományos publikációk alapján.

A program PubMed-adatbázisból gyűjt tudományos absztraktokat, megtisztítja a szövegeket, majd egy helyileg futtatott nyelvi modell segítségével elemzi azokat.

## 2. Kutatási kérdés

Milyen hatással van az alváshiány az emberi kognitív teljesítményre, különös tekintettel a figyelemre, a memóriára és a végrehajtó funkciókra?

## 3. Adatgyűjtés

- **Adatforrás:** PubMed
- **Keresési kifejezések:** sleep deprivation, sleep loss, sleep restriction, cognition, memory, attention, cognitive performance
- **Feldolgozott publikációk száma:** 30
- **Felhasznált adatok:** tudományos közlemények címei és absztraktjai.

## 4. A pipeline működése

1. **Adatgyűjtés:** A program a Biopython Entrez modul segítségével publikációkat keres és tölt le a PubMed adatbázisból.

2. **Szövegtisztítás:** Eltávolítja a HTML-elemeket, a felesleges szóközöket és egységesíti a szövegek formátumát.

3. **LLM-alapú elemzés:** A megtisztított absztraktokat az Ollama segítségével, helyileg futtatott `qwen2.5:1.5b` modell elemzi.

4. **Strukturált kimenet:** A modell JSON-formátumban adja vissza az eredményeket az alábbi mezőkkel:
   - `main_topic`
   - `cognitive_domain`
   - `effect`
   - `effect_direction`

5. **JSON-ellenőrzés és hibakezelés:** A program ellenőrzi, hogy a modell válasza érvényes JSON-e, és tartalmazza-e az elvárt mezőket. Hibás válasz esetén újrapróbálkozik, legfeljebb két alkalommal.

6. **Eredmények mentése:** Az elemzések JSON- és CSV-formátumban kerülnek mentésre. A modell eredeti válaszai külön JSON-fájlban is megőrződnek.

7. **Összesítés:** A program összesíti a különböző kognitív területeket és a megfigyelt hatásirányokat.

## 5. A projekt futtatása

A projekt gyökérkönyvtárából a szükséges Python-csomagok telepítése:

```bash
pip install -r fabian_luca/requirements.txt
```

Az Ollama telepítése és a használt modell letöltése:

```bash
ollama pull qwen2.5:1.5b
```

Az NCBI e-mail-cím környezeti változóként adható meg:

```bash
export NCBI_EMAIL="sajat_email_cim"
```

Az Ollama szerver elindítása (külön terminálban):

```bash
ollama serve
```

A projekt gyökérkönyvtárából a pipeline futtatása:

```bash
python fabian_luca/pipeline.py
```

A program az adatgyűjtéstől az elemzésen át az eredmények mentéséig automatikusan végrehajtja a folyamatot.

## 6. Kimeneti fájlok

A program az `fabian_luca/out/` mappába menti az eredményeket:

- **`results.json`:** a strukturált elemzések JSON-formátumban.
- **`results.csv`:** az elemzések táblázatos formában.
- **`raw_results.json`:** a modell eredeti, nyers válaszai.

A letöltött és előfeldolgozott absztraktok a `fabian_luca/data/` mappában találhatók.

## 7. A modell hibái és a prompt javítása

A tesztelés során több olyan esetet azonosítottam, amikor a modell félreértelmezte az absztraktokban szereplő eredményeket. Az alábbi három példa alapján pontosítottam a promptot.

1. **A megfelelő alvás előnyeinek téves hozzárendelése az alváshiányhoz (PMID: 38233280):** Az absztrakt szerint a megfelelő mennyiségű alvás javította a munkamemóriát és a válaszgátlást, míg az elégtelen alvás mellett ezek a javulások nem jelentkeztek a várható mértékben. A modell mégis pozitív hatásirányt adott meg az alváshiányra. A promptot ezért pontosítottam: a hatásirányt mindig az alváshiány saját hatása alapján kell meghatározni, és a normál alvás előnyei nem tekinthetők az alváshiány pozitív hatásának.

2. **Az álmosság és a hangulat kognitív területként való besorolása (PMID: 26612392):** Az absztrakt a kognitív teljesítmény mellett a szubjektív álmosságot és a hangulatot is vizsgálta. A modell mindhárom területet a `cognitive_domain` mezőbe sorolta. A promptban ezért pontosítottam, hogy a kognitív területeket, például a figyelmet, a munkamemóriát és a végrehajtó funkciókat különítse el az álmosságtól és a hangulattól.

3. **Az ellensúlyozó kezelés hatásának összekeverése az alváshiány hatásával (PMID: 37517957):** A vizsgálat szerint az alváshiány rontotta a tanulást és a memóriát, míg a dexmedetomidin mérsékelte ezeket a károsodásokat. A modell mégis pozitív hatásirányt rendelt az alváshiányhoz. A promptot ezért kiegészítettem azzal, hogy a modell különítse el az alváshiány közvetlen hatását az azt ellensúlyozó kezelések hatásától.

A prompt további pontosításai előírták, hogy a modell kizárólag az absztraktban szereplő információk alapján dolgozzon, ne találjon ki eredményeket, és hiányzó információ esetén a `not specified` értéket használja. A hatásirány meghatározásánál az alváshiány saját hatását kell figyelembe vennie, nem pedig az alvás vagy az egyéb beavatkozások előnyeit.

## 8. Összegzés

A projekt egy automatizált, helyileg futtatott LLM-alapú szövegfeldolgozó pipeline-t valósít meg. A PubMed-adatbázisból gyűjtött 30 tudományos absztrakt feldolgozásával strukturált eredményeket állít elő, amelyeket JSON- és CSV-formátumban ment el.

A tesztelés során a prompt módosításával javítottam a modell válaszainak értelmezését és a kimenetek következetességét.