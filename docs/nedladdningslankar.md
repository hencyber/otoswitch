# Länkar att ladda ner för hand

Dessa källor blockerar automatiserad hämtning (Cloudflare respektive reCAPTCHA). I en vanlig
webbläsare fungerar de direkt. Jag har inte försökt kringgå skydden.

Status nedan: **verifierad** = jag fick HTTP 200 med ärlig klientidentitet.
**Blockerad** = botskydd svarade; ska fungera i webbläsare.

---

## STATUS 2026-11-22: alla källor kontrollerade

Samtliga filer nedan är nu nedladdade och genomgångna. **Celltypsetiketterna finns inte
publicerade någonstans.** Vad som däremot hittades:

- Supplementets metoddel: cellerna FACS-sorterades på tdTomato (stödjeceller) och GFP
  (hårceller) — avgörande för tolkningen, se `extern_validering_revidering.md`
- Författarnas egen markörpanel i `Seurat_pipeline.R` (Otof, Slc26a5, Insm1, Ikzf2)
- Deras elva scRNA-celltyper: MES, SAT, PC/DC/IBC, END, SCH, HC, latSC, PRO, medSC, RF, IMM
- Klustringen: SnapATAC leiden, upplösning 0,2, frö 10 → sex scATAC-kluster

Inga streckkoder, inga klustertabeller, inga klusterspecifika toppfiler. Ordet "barcode"
förekommer noll gånger i supplementet.

PNAS 2025-artikeln producerade **ingen ny sekvensdata** och återanvände samma kod — ingen
ny annotering där heller.

**Enda återstående vägen: mejla författarna.**

## 1. Det vi behövde: celltypsetiketterna

Artikeln bakom GSE157398 klustrade scATAC-datan och kallar kluster 1 hårceller och kluster 2
stödjeceller. Hittas de etiketterna blir den externa valideringen en äkta
hårcell-mot-stödjecell-jämförelse i stället för stödjecell-mot-övriga.

De finns inte i GEO och inte i författarnas GitHub-repo. Två ställen återstår att kontrollera:

| vad | länk | status |
|---|---|---|
| **Supplemental Material (PDF, 3,6 MB)** | <https://pmc.ncbi.nlm.nih.gov/articles/instance/8494220/bin/supp_gr.271080.120_Supplemental_Material_.pdf> | blockerad |
| **Supplemental Code (ZIP, 37,5 kB)** | <https://pmc.ncbi.nlm.nih.gov/articles/instance/8494220/bin/supp_gr.271080.120_Supplemental_Code.zip> | blockerad |
| Supplementindex hos förlaget | <https://genome.cshlp.org/lookup/suppl/doi:10.1101/gr.271080.120/-/DC1> | verifierad (200) |
| Artikeln i PMC | <https://pmc.ncbi.nlm.nih.gov/articles/PMC8494220/> | blockerad |

**Leta efter:** en fil som kopplar cellstreckkoder (t.ex. `AAACGAAAGCGTGTTT-1`) till kluster
eller celltyp, eller klusterspecifika toppfiler som `P2_scATACseq_cluster1_peaks.narrowPeak`.

Lägg det du hittar i `data/raw/GSE157398/`.

## 2. Redan hämtat — behöver inte laddas ner igen

| vad | var |
|---|---|
| scATAC-toppar, streckkoder, matris (Apex) | `data/raw/GSE157398/` |
| ATAC-facit, 8 filer | `data/raw/GSE150010/` |
| PNAS-bilagor | `data/raw/pnas2024/` |
| mm10-genomet | `data/raw/genome/` |

## 3. Kontrollerat och tomt — leta inte här

| vad | länk | vad som fanns |
|---|---|---|
| GEO serie-supplement | <https://ftp.ncbi.nlm.nih.gov/geo/series/GSE157nnn/GSE157398/suppl/> | endast `GSE157398_RAW.tar` och `filelist.txt` — inga klusterfiler |
| Författarnas kod | <https://github.com/shuzwang/P2_cochlea> | endast R-skript plus tre referensfiler |
| Kodrepot som ZIP | <https://github.com/shuzwang/P2_cochlea/archive/refs/heads/master.zip> | verifierad (200), samma innehåll |

## 4. Om inget av detta ger etiketterna

Mejla författarna. Motsvarande författare på artikeln är **Joerg Waldhaus**, University of
Michigan; förste författare **Shuze Wang**. Fråga efter klustertillhörighet per streckkod för
scATAC-datan i GSE157398, eller de klusterspecifika toppfilerna.

Det är en rimlig förfrågan — de har publicerat allt annat öppet, och mellanstegen utelämnas
oftast av slentrian, inte av ovilja.

## 5. Dessutom värt att hämta: den andra artikeln

GSE157398 är även kopplad till PNAS 2025, *"Retinoic acid receptor assembly dynamics governs
dual functions in cochlear organogenesis"* (doi 10.1073/pnas.2426739122, PMC12232719). Den kan
innehålla en nyare annotering av samma data.

<https://pmc.ncbi.nlm.nih.gov/articles/PMC12232719/>
