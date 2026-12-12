# Antibiotikum-rezisztencia a PubMed-irodalomban – információkinyerés helyi LLM-mel

**Szerző:** Kovács Bendegúz · **Feladat:** 06 – Házi feladat · **Modell:** `qwen2.5:3b` (Ollama)

## Mit csinál?

A `pipeline.py` 50 PubMed-absztraktot dolgoz fel. A cikkek bakteriális izolátumokban talált rezisztenciagénekről szólnak (karbapenemázok, ESBL, *mcr*), 2024. január és 2025. június közötti megjelenéssel. Minden absztraktból egy helyi, 3 milliárd paraméteres nyelvi modell strukturált adatot nyer ki, a végén pedig a program összesít: melyek a leggyakoribb kórokozók, antibiotikum-osztályok, géncsaládok és országok.

| lépés | mit csinál | hol |
|---|---|---|
| 1. adatgyűjtés | PubMed-keresés (Biopython `Entrez`), absztraktok letöltése | `fetch_abstracts()` → `out/abstracts/` |
| 2. tisztítás | HTML-entitások és `<i>`/`<sub>` tagek eltávolítása, Unicode NFKC, szóközök | `clean()` |
| 3. kinyerés | prompt a modellnek, JSON-módban, `temperature=0` | `extract()`, `PROMPT_TEMPLATE` |
| 4. ellenőrzés | JSON-séma ellenőrzése, hiba esetén újrapróbálkozás (max. 3, a hibaüzenettel együtt); a szövegben nem szereplő elemek kiszűrése; a rossz listába került elemek helyre rakása | `validate()`, `ground()`, `tidy_lists()` |
| 5. vizsgálattípus | külön, egyszerű kérdés a minta eredetéről (beteg vs. környezet/állat) | `classify_source()` |
| 6. összesítés | `results.csv`, `results.json`, `summary.md`, `performance.csv` | `summarize()` |

Kinyert mezők absztraktonként: `pathogens`, `antibiotics`, `antibiotic_classes`, `resistance_genes`, `mechanisms`, `countries`, `study_type`, `key_finding`. Mellettük a `dropped` mező naplózza, mit szűrt ki az ellenőrzés.

## Futtatás

```bash
# 1. Ollama és a modell
ollama pull qwen2.5:3b          # ~2 GB

# 2. Python környezet (a kovacs_bendeguz/ mappában)
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

# 3. (ajánlott) e-mail cím az NCBI-nak, nem kerül a kódba
export NCBI_EMAIL="sajat@cimed.hu"

# 4. futtatás
python pipeline.py
```

Hasznos kapcsolók: `--fresh` (korábbi eredmények törlése), `--max N`, `--model gemma3:4b` (vagy `OLLAMA_MODEL` környezeti változó), `--query "..."`, `--out mappa`. Teljes lista: `python pipeline.py --help`.

**Reprodukálhatóság.** A PubMed relevancia szerinti rendezése két futás között más találati listát adott, ezért a feldolgozott PMID-ek a `pmids.txt` fájlban rögzítve vannak. Ha ez a fájl létezik, a program nem keres újra, csak ezeket tölti le. Új kereséshez töröld a fájlt, vagy adj meg másikat a `--pmids` kapcsolóval. A modell `temperature=0` és `seed=42` beállítással fut. Ha egy futás megszakad, újraindítva a kész dokumentumokat átugorja.

## Kimenetek (`out/`)

| fájl | tartalom |
|---|---|
| `abstracts/<pmid>.json` | letöltött absztrakt (cím, folyóirat, év, szöveg) |
| `raw_responses/<pmid>_try<n>.txt` | a modell nyers válasza próbálkozásonként |
| `raw_responses/<pmid>_source.txt` | nyers válasz a minta eredetére |
| `results/<pmid>.json` | ellenőrzött, normalizált eredmény dokumentumonként |
| `results.csv`, `results.json` | az összes eredmény egyben |
| `summary.md` | összesítő táblázatok |
| `performance.csv` | teljesítménynapló hívásonként |

Az `eval/` mappában a fejlesztés közbeni futások eredményei vannak (nyers válaszokkal), ezekre hivatkozik az értékelés. A `eval/manual_check.md` a 10 absztraktos kézi ellenőrzés.

## Eredmények (50 absztrakt)

Teljes táblázatok: [`out/summary.md`](out/summary.md). A számok azt mutatják, hány absztraktban szerepel az adott elem.

| kórokozó | db | | géncsalád | db | | ország | db |
|---|---|---|---|---|---|---|---|
| *Klebsiella pneumoniae* | 23 | | NDM | 20 | | Kína | 7 |
| *Escherichia coli* | 21 | | CTX-M | 13 | | Olaszország | 3 |
| *Pseudomonas aeruginosa* | 6 | | MCR | 12 | | Banglades | 3 |
| *Enterobacter hormaechei* | 3 | | KPC | 10 | | Argentína | 3 |
| *Acinetobacter baumannii* | 3 | | OXA | 8 | | | |

Vizsgálattípus: 40 klinikai, 10 környezeti/állati/élelmiszer-minta. A leggyakoribb antibiotikum-osztály a karbapenemek csoportja (24), de ezt a mezőt lásd lent az értékelésnél.

A kép szakmailag hihető: a mintában a *K. pneumoniae* és az *E. coli* dominál, a gének közül pedig az NDM és a KPC karbapenemázok, valamint a CTX-M ESBL. A keresés ugyanakkor kifejezetten ezekre a génekre szűrt, így ez a korpuszról szól, nem a teljes irodalomról.

## Teljesítménynapló

Gép: Apple M4 Pro, 48 GB RAM, Ollama 0.32.6, `qwen2.5:3b` (100% GPU). Részletek: [`out/performance.csv`](out/performance.csv).

| mutató | érték |
|---|---|
| sikeresen feldolgozott absztrakt | 50 / 50 |
| fő modellhívások | 51 (1 újrapróbálkozás) |
| érvényes JSON első próbára | 49 / 50 (98%) |
| átlagos idő / hívás | 3,3 s |
| átlagos generálási sebesség | 80 token/s |
| átlagos prompt / válasz | 892 / 207 token |
| teljes futás (letöltéssel, a második kérdéssel együtt) | ~4 perc |
| a szűrés által eldobott (szövegben nem szereplő) elemek | 36 |

Az egyetlen hibás válasz (PMID 38795483) csonka JSON volt (`Unterminated string`). A második próbálkozás, amely a hibaüzenetet is megkapta, már érvényes választ adott.

## Értékelés: hol hibázott a modell, és mit javítottam

A fejlesztés négy körben zajlott. A köztes futások nyers válaszai az `eval/` mappában vannak.

| kör | változás | mappa |
|---|---|---|
| 1 | első prompt példákkal, MeSH-alapú keresés, 5 absztrakt | `eval/iter1_prompt_v1/` |
| 2 | példák nélküli prompt + szöveghez kötött szűrés, 10 absztrakt | `eval/iter2_prompt_v2/` |
| 3 | új, génközpontú keresés, 50 absztrakt | `eval/iter3_query_v3/` |
| 4 | listák rendbetétele, külön kérdés a minta eredetéről, tokenkorlát, rögzített PMID-lista | `out/` (végleges) |

### 1. hibaeset: a modell a prompt példáit másolta ki
Az első promptban a génmezőnél példaként ez állt: `e.g. "blaKPC-2", "mcr-1", "mecA"`. Az 5 absztraktból 3-nál a modell pontosan ezt a három gént adta vissza, pedig egyik sem szerepelt a szövegben. Az egyik ilyen cikk („Phylogenetic Survival Analysis”) nem is antibiotikum-rezisztenciáról szól (`eval/iter1_prompt_v1/results/38949706.json`).
**Javítás:** a példák kikerültek a promptból, és bekerült egy szabály: *„Never copy examples from these instructions; every gene, drug and species must appear in the abstract text.”* Emellett kódban is ellenőrzöm (`ground()`), hogy a kórokozó, a gén és az antibiotikum szerepel-e az absztraktban. Az eltérés lehet kis- vagy nagybetű, kötőjel, `bla` előtag vagy rövidített nemzetségnév. Ami nem szerepel, az a `dropped` mezőbe kerül.

### 2. hibaeset: „tipikus” értékek kitalálása, ha nincs adat
Egy szerkesztőségi cikknél („Antimicrobial resistance: a silent pandemic”), amely egyetlen kórokozót vagy gyógyszert sem nevez meg, a modell felsorolta a *S. aureus*, *K. pneumoniae*, meropenem, imipenem, tigecycline stb. elemeket (`eval/iter2_prompt_v2/results/39043632.json`). Ugyanez történt a végleges futásban egy szennyvizes absztraktnál is: 9 kitalált antibiotikum (`out/results/38564672.json`, `dropped` mező).
**Javítás:** a szöveghez kötött szűrés ezeket kiszűri, a végleges futásban 36 elemet. A keresés módosításával (review-k kizárása, izolátumos tanulmányok) kevesebb lett az „üres” absztrakt is. Az **antibiotikum-osztályoknál** viszont ez a szűrés nem működik, mert az osztálynév (pl. „aminoglycosides”) ritkán szerepel szó szerint a szövegben. Ezért ez a mező maradt a legmegbízhatatlanabb (lásd a kézi ellenőrzést).

### 3. hibaeset: rossz listába került elemek
A modell génneveket (`mcr-8.2`, `blaNDM-1`) tett az antibiotikumok közé, osztályneveket („ß-lactams”, „fluoroquinolones”) a gyógyszerek közé, a génlistában pedig összevont elemeket adott vissza (`blaKPC-2+blaCTX-M-15`). Ezek nyers válaszai: `eval/iter3_query_v3/raw_responses/37758131_try1.txt` és `38583573_try1.txt`. Egy köztes futásban (más absztraktkészleten, lásd a reprodukálhatóságnál) további esetek is előfordultak: gén-töredékek az antibiotikumok között (`Ib`, `VIa`, `msr(E)`), duplikáció (`NDM-1` és `blaNDM-1`) és egy mondat génként („12 other antibiotic resistance genes”). Ennek a futásnak a kimenetét nem őriztem meg.
**Javítás:** pontosítottam a promptot (*„drugs only: no gene names, no drug classes”*, *„one gene per item”*), és a kódban a `tidy_lists()` helyre rakja az elemeket: szétbontja az összevont géneket, egységesíti a géneket (a `bla` előtag nélküli kulcs alapján), az osztályneveket átrakja, a nem gyógyszernév-formájú elemeket pedig kidobja és naplózza.

### 4. hibaeset: minden „clinical”
A nagy promptban a modell 50-ből 46 absztraktnál „clinical”-t választott, akkor is, ha a minta piaci húsból, denevérürülékből vagy szennyvízből származott. Egy új „environmental” kategória és a definíciók pontosítása sem segített.
**Javítás:** egy második, egyszerű kérdés a modellnek: *„where were the bacterial samples collected from?”*, három lehetséges válasszal. Ezzel 10 környezeti minta lett. Ennél a kérdésnél két további hiba is előjött:
- **Szó szerinti értelmezés:** a promptban a `"source": "<value>"` helyőrzőt használtam, mire a modell 50-ből 24 esetben `"value"` kulccsal válaszolt `"source"` helyett. Javítás: átfogalmaztam a promptot, és mindkét kulcsot elfogadom.
- **Érvénytelen értékek:** a modell néha szabad szöveget adott vissza („meat or other food”, „war victims treated in hospitals in Ukraine.”). Javítás: ezeket kulcsszavak alapján sorolom be.

A kézi ellenőrzésben ennek ellenére maradt 1 hiba: a denevérürülékes mintát a modell „patients”-nek sorolta.

### 5. hibaeset: végtelen kimenet JSON-módban
Az egyik futás az egyik dokumentumnál nem állt le: a modell a második kérdésre a lezáró `}` helyett vég nélkül szóközöket generált. **Javítás:** `num_predict` korlát (200, illetve 1500 token).

### 6. hibaeset: hiányos génlisták
A kézi ellenőrzés szerint a modell a hosszú, `bla<sub>…</sub>` jelöléssel teli absztraktoknál sok gént kihagy. Egy ESBL-tanulmányból kb. 12 génből csak 2-t vett ki (38606647), az OXA-244-es cikkből pedig a fő témát, az OXA-244-et sem (38390649). Ezt promptmódosítással nem sikerült megoldanom. A felidézés (recall) javítására egy nagyobb modell vagy egy regex-alapú génkinyerés lenne a következő lépés.

### Nem LLM-hiba, de a pipeline-ban kellett javítani
- **A korpusz minősége:** az első, MeSH-alapú keresés sok szerkesztőségi cikket és TB-diagnosztikai összefoglalót hozott, alig génnel. Az új keresés izolátumokon végzett, génvizsgálatos eredeti közleményekre szűr.
- **Reprodukálhatóság:** a PubMed relevancia szerinti rendezése két futás között más 50 cikket adott vissza, ezért rögzített `pmids.txt`.
- **Normalizálás:** „vancomycin-resistant Enterococcus faecium” → „Enterococcus faecium”, „E. coli” → „Escherichia coli”, „β-lactams”/„ß-lactams” → „beta-lactams”, „spain” → „Spain”, „USA” → „United States”.

### Kézi ellenőrzés (10 absztrakt)
Részletesen: [`eval/manual_check.md`](eval/manual_check.md).

| mező | helyes | részben | hibás |
|---|---|---|---|
| kórokozó | 10 | 0 | 0 |
| ország | 9 | 1 | 0 |
| vizsgálattípus | 9 | 0 | 1 |
| gének | 7 | 1 | 2 |
| antibiotikum-osztály | 5 | 3 | 2 |

**Összegzés:** a 3B-s modell a szövegben szó szerint szereplő, egyértelmű elemeket (fajnév, ország) megbízhatóan kinyeri. A hosszú felsorolásokból viszont kihagy elemeket, és ahol nincs adat, hajlamos „háttértudásból” kitölteni a mezőket. A pipeline ezt a legtöbb mezőnél a szöveghez kötött szűréssel kezeli, de az antibiotikum-osztályok és a génlisták teljessége korlátozottan megbízható. Az összesítő táblázatok irányt mutatnak, pontos előfordulási számnak nem tekinthetők.
