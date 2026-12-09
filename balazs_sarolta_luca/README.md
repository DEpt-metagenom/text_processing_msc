MSI és vastagbélrák – LLM alapú szövegfeldolgozás

1. A projekt célja

A projekt célja vastagbélrákkal és mikroszatellita-instabilitással (MSI) kapcsolatos tudományos közlemények absztraktjainak automatikus feldolgozása egy helyben futtatott nagy nyelvi modell (LLM) segítségével.
A program a PubMed adatbázisból gyűjt tudományos absztraktokat, majd a szövegek előfeldolgozása után az Ollama segítségével strukturált információkat nyer ki belőlük.

2. Adatforrás

Az adatgyűjtés a PubMed E-utilities API használatával történik.
A keresés a mikroszatellita-instabilitás és a vastagbélrák kapcsolatára összpontosít. A program összesen 50 tudományos közlemény absztraktját tölti le és dolgozza fel.

3. Felhasznált technológiák

Python 3.14
Ollama 0.40.21
Qwen2.5 3B nyelvi modell
PubMed E-utilities API
Requests
BeautifulSoup4
Ollama Python csomag

4. A feldolgozási folyamat

A program egyetlen paranccsal indítható:

- python pipeline.py

A feldolgozás fő lépései:

- Kapcsolat ellenőrzése a helyben futó Ollama szolgáltatással.

- Tudományos absztraktok keresése és letöltése a PubMed adatbázisból.

A szövegek tisztítása és előfeldolgozása.
Az absztraktok elemzése a Qwen2.5 3B nyelvi modellel.
A modell válaszának JSON formátumú feldolgozása és validálása.
Hibás válasz esetén újrapróbálkozás, legfeljebb három alkalommal.
Az eredmények mentése JSON és CSV formátumban.
Összesítő statisztika készítése.

5. Kinyert információk

A modell minden absztraktból négy fő információt próbál kinyerni:
topic: a közlemény fő témája.
cancer_type: az érintett daganattípus.
biomarkers: az absztraktban említett biomarkerek listája.
main_finding: a közlemény legfontosabb megállapítása.
Ha egy információ nem található meg az absztraktban, a modell null értéket vagy üres listát adhat vissza.

6. JSON-validálás és hibakezelés

A modell válaszait a program JSON formátumban dolgozza fel.
A validálás ellenőrzi:
- hogy a válasz érvényes JSON legyen;
- hogy a válasz objektumot tartalmazzon;
- hogy a szükséges négy kulcs szerepeljen;
- hogy az egyes mezők adattípusa megfeleljen az elvárásoknak.

Hibás JSON vagy nem megfelelő adatszerkezet esetén a program újrapróbálja az elemzést, legfeljebb három alkalommal.
A nyers modellválaszok a későbbi ellenőrizhetőség érdekében külön fájlokban is mentésre kerülnek.

7. Tapasztalt modellhibák és promptmódosítások

A fejlesztés során többféle problémát tapasztaltam a nyelvi modell válaszaiban.

- Nem megfelelő biomarker-adattípus
Egy korábbi válaszban a modell a biomarkerek mezőjében null értéket adott vissza, miközben a program mindig listát várt.
Promptmódosítás: egyértelművé vált, hogy a biomarkers mezőnek minden esetben listának kell lennie. Ha nincs kinyerhető biomarker, üres listát kell visszaadni.

- Hiányzó fő megállapítás
Egyes absztraktok elemzésekor a modell a main_finding mezőben null értéket adott vissza, annak ellenére, hogy az absztrakt tartalmazott releváns információt.
Promptmódosítás: pontosítottam, hogy a modell az absztrakt legfontosabb eredményét vagy következtetését próbálja meg összefoglalni, és csak akkor használjon null értéket, ha valóban nem áll rendelkezésre megfelelő információ.

- Nem megfelelő adattípus a cancer_type mezőben
Az egyik feldolgozás során a modell nem szöveges értéket adott vissza a cancer_type mezőben. A validálás ezt felismerte, ezért a program újrapróbálkozott az elemzéssel. A második válasz már megfelelt az elvárt szerkezetnek.
Promptmódosítás: pontosítottam, hogy a cancer_type mező kizárólag szöveget vagy null értéket tartalmazhat.

- Nem megfelelő szabad szöveges válaszok
A kezdeti tesztelések során a modell szabad szöveges válaszai nem mindig voltak megfelelően értelmezhetők.
Promptmódosítás: az elemzést angol nyelvű, egyértelmű utasításokkal és szigorú JSON-kimeneti elvárásokkal egészítettem ki.

8. Eredmények

A program sikeresen feldolgozott 50 tudományos absztraktot.
Feldolgozott dokumentumok száma: 50
Sikeres elemzések száma: 50
Sikertelen elemzések száma: 0
A feldolgozás során a program kinyerte többek között az MSI, MLH1, MSH2, MSH6, KRAS, BRAF és NRAS markerek előfordulásait.

9. Kimeneti fájlok

Az eredmények az out/ mappában találhatók.
pubmed_abstracts.csv: a letöltött absztraktok.
analysis_results.csv: az egyes dokumentumok strukturált elemzése.
summary.csv: a témák, daganattípusok és biomarkerek gyakorisági összesítése.
raw/pubmed_records.json: a letöltött nyers PubMed-adatok.
raw/response_<PMID>.txt: a nyers modellválaszok.
raw/analysis_<PMID>.json: az ellenőrzött JSON-eredmények.

10. A projekt korlátai

A feldolgozás kizárólag az absztraktokra támaszkodik, nem a teljes tudományos közleményekre.
A kisebb méretű helyi nyelvi modell esetenként eltérő megnevezéseket használhat ugyanarra a betegségre vagy biomarkerre, illetve nem minden esetben különíti el pontosan a molekuláris biomarkereket az egyéb biológiai jellemzőktől.
A strukturális validálás biztosítja a megfelelő kimeneti formátumot, de a kinyert információk tudományos helyességét nem garantálja.

11. Telepítés és futtatás

A szükséges Python-csomagok telepítése:

pip install -r requirements.txt

Az Ollama telepítése után a használt modell letöltése:

ollama pull qwen2.5:3b

A program indítása:

python pipeline.py