# Beslutslogg och öppna frågor

Regeln: inget antagande flyttas hit som "faktum" utan en primärkälla. Underlagsrapporterna är
AI-genererade och får räknas som uppslag, inte som belägg.

## Kontrollerat 2026-11-22

- `alphagenome` 2.0.0 och `crested` 1.6.0 finns publicerade på PyPI.
- GSE157398, GSE150010, GSE251854, GSE213796, GSE214099 existerar i NCBI GEO och titlarna matchar
  den roll de tilldelats i planen. Se `data/datasets.yaml`.
- Hårdvara: RTX 4070 Laptop (8 GB VRAM), 22 kärnor, 15 GB RAM, ~72 GB ledigt. Räcker för AP1–AP2
  och för CREsted-träning på enstaka vävnader. Räcker inte för Evo 2 40B.

- **Celltillstånds-konditionering finns på riktigt.** `alphagenome.models.v2.dna_client.DnaClient`
  har `encode_cells()` som tar en `anndata.AnnData`, och `cell_conditioning` är en parameter på
  `predict_sequence`, `predict_interval`, `predict_variant`, `score_interval` och `score_variant`.
  Gränser i koden: `MAX_CONDITIONING_CELLS = 256`, `MAX_ENCODE_CELLS_PER_REQUEST = 1000`.
  Stödda sekvenslängder: 16 kb, 100 kb, 500 kb, 1 Mb. Rapportens beskrivning stämmer här.

## Öppna frågor — måste avgöras innan AP2

1. **Är vuxen koklea inom modellens domän?** Rapporten uppger att vuxen koklea inte ingår bland
   träningsvävnaderna. Om så är fallet är AP1 inte en formalitet utan projektets verkliga risk.
2. **Licensen.** Gratis-API uppges vara begränsat till icke-kommersiell forskning. Läs de
   faktiska villkoren innan något publiceras eller patentsöks.
3. **Genomkoordinater.** Alla regioner i `datasets.yaml` är `null`. Hämta från Ensembl/UCSC och
   notera genombygge (mm39 vs mm10, hg38) — fel bygge ger tyst felaktiga resultat.
4. **P20-stödjeceller.** AP1 kräver mogna musstödjeceller med både RNA och ATAC. Kontrollera att
   någon av de verifierade seten faktiskt täcker den åldern, annars behövs ett till dataset.

## Avgjorda vägval

- **Python 3.12**, inte systemets 3.14: `alphagenome` kräver 3.11+, `crested[motif]` fungerar upp
  till 3.12.
- **Plan B inbyggd från start.** Om zero-shot-korrelationen i AP1 blir svag tränas en lokal
  CREsted-modell på mus-scATAC i stället. Projektet ska ge ett publicerbart resultat i båda fallen.
