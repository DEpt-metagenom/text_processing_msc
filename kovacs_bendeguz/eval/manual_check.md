# Kézi ellenőrzés – 10 absztrakt (végleges pipeline)

A `pmids.txt` első 10 absztraktját olvastam el, és mezőnként összevetettem a `out/results/<pmid>.json` tartalmával.
Jelölés: ✅ helyes · 🟡 részben helyes / hiányos · ❌ hibás (kitalált vagy hiányzó fő elem)

| PMID | téma röviden | kórokozó | gének | antibiotikum-osztály | ország | vizsgálattípus |
|---|---|---|---|---|---|---|
| 37758131 | tmexCD-toprJ CRKP-ben, Kína | ✅ | 🟡 a `tmexCD1-toprJ1` kimaradt | ❌ glycopeptides, aminoglycosides kitalált | ✅ | ✅ clinical |
| 37995017 | MDR *E. coli* piaci húsból, Peru | ✅ | ✅ (13 gén) | 🟡 üres (polymyxins, tetracyclines hiányzik) | ✅ | ✅ environmental |
| 38193666 | CPE kórházban, Lima | ✅ | ✅ NDM-1, KPC-2 | ✅ | ✅ | ✅ clinical |
| 38390649 | OXA-244 *E. coli* ST131, Olaszország | ✅ | ❌ az OXA-244 (a cikk fő témája) hiányzik | ✅ üres | ✅ | ✅ clinical |
| 38512246 | CR *P. aeruginosa* keratitis | ✅ | ✅ blaGES, blaVIM | 🟡 a carbapenems hiányzik | 🟡 üres (csak az intézmény van megnevezve, USA) | ✅ clinical |
| 38549568 | ESBL *E. coli* denevérürülékből, Indonézia | ✅ | ✅ blaTEM | ✅ üres | ✅ | ❌ clinical (helyesen: environmental) |
| 38553439 | kórházi felületek, LMIC-országok | ✅ (5 faj) | ✅ | ✅ üres | ✅ | ✅ environmental |
| 38564672 | szennyvíz-izolátumok, Új-Zéland | ✅ (10 faj) | ✅ üres (nincs génnév) | ❌ quinolones, polymyxins, penicillins kitalált | ✅ | ✅ environmental |
| 38583573 | KPC/NDM *K. pneumoniae* ST307, Argentína | ✅ | ✅ (8 gén + mutációk) | ✅ | ✅ | ✅ clinical |
| 38606647 | ESBL Enterobacterales hasi műtét után | ✅ | ❌ csak 2 gén a ~12-ből (blaCTX-M, blaTEM, blaSHV stb. hiányzik) | 🟡 cephalosporins/carbapenems nincs a szövegben | ✅ üres | ✅ clinical |

## Mezőnkénti pontosság (10 absztrakt)

| mező | ✅ | 🟡 | ❌ |
|---|---|---|---|
| kórokozó | 10 | 0 | 0 |
| ország | 9 | 1 | 0 |
| vizsgálattípus | 9 | 0 | 1 |
| gének | 7 | 1 | 2 |
| antibiotikum-osztály | 5 | 3 | 2 |

**Következtetés:** a szövegben szó szerint szereplő, jól körülhatárolt elemeket (fajnév, ország) a modell megbízhatóan kinyeri. A hosszú génlistáknál viszont kihagy elemeket (felidézési hiba), az antibiotikum-osztályokat pedig hajlamos „háttértudásból” kitalálni. Ezt a mezőt a pipeline nem tudja a szöveghez kötve ellenőrizni, mert az osztálynév jellemzően nem szerepel szó szerint az absztraktban. Az összesítésben ezért az antibiotikum-osztályok a legkevésbé megbízhatók.

A szűrés (`dropped` mező) a 38564672-es absztraktnál 9 kitalált antibiotikumot távolított el. Az absztrakt egyetlen gyógyszert sem nevez meg, a modell mégis felsorolta a „tipikus” karbapenemeket és cefalosporinokat.
