# COVID-19 és kardiológiai szakirodalom automatikus elemzése (PubMed + Ollama)

## A projekt célja
Ez a pipeline automatikusan letölti a PubMed adatbázisából a COVID-19 és a szív- és érrendszeri megbetegedések kapcsolatát vizsgáló szakirodalmi absztraktokat, megtisztítja a szövegeket, majd egy lokálisan futó kis nyelvi modell (`llama3.2:latest`) segítségével strukturált információkat (tanulmánytípus, vizsgált kardiológiai kórképek, mintanagyság, kockázati irány, rövid összefoglaló) nyer ki belőlük JSON és CSV formátumban.

## Mappastruktúra
- `pipeline.py`: A teljes folyamatot (letöltés, tisztítás, LLM-hívás, validáció, összesítés) végrehajtó szkript.
- `requirements.txt`: A futtatáshoz szükséges Python csomagok.
- `data/pubmed_covid_cardio.xml`: A PubMed-ről letöltött nyers XML korpusz (reprodukálhatóság érdekében gyorsítótárazva).
- `out/results.json` és `out/results.csv`: A validált, strukturált kinyert adatok.
- `out/raw_responses/`: A modell minden egyes nyers válasza próbálkozásonként.
- `out/performance.csv`: Dokumentumonkénti futási és token-teljesítmény napló.
- `out/summary.md`: Automatikusan generált összesítő jelentés.

## Futtatás
1. Szükséges eszközök: Python 3.10+, telepített és futó [Ollama](https://ollama.com/) szolgáltatás.
2. Modell letöltése:
   ```bash
   ollama pull llama3.2:latest

   ## Kézi minőség-ellenőrzés és hibaelemzés (szúrópróba)
- **Pontos találat (`PMID_35132265`):** A modell helyesen azonosította a megfigyeléses kohorsz típust (`observational_cohort`), a `153760` fős mintanagyságot, a kockázatnövekedést (`increased_risk`) és a magyar összefoglalót.
- **Típusfélreosztályozás (`PMID_37868673`):** A vakcinációt követő myocarditist vizsgáló közleményt a modell `clinical_trial` kategóriába sorolta, bár nem intervenciós klinikai vizsgálatról van szó.
- **Korpuszduplikáció (`PMID_38221509`):** A PubMed XML válaszában kétszer szereplő rekordot a pipeline konzisztensen dolgozta fel.