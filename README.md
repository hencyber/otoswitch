# OtoSwitch

[![CI](https://github.com/hencyber/otoswitch/actions/workflows/ci.yml/badge.svg)](https://github.com/hencyber/otoswitch/actions/workflows/ci.yml)

Beräkningspipeline för AI-designade, **självavstängande syntetiska enhancers** (~200–350 bp)
som ska slå på hårcellsprogrammet i skadade vuxna stödjeceller i koklean — och stänga av sig
själv igen så fort cellen börjat bli en hårcell.

## Status: AP1 kört, utfall NO-GO för AG2-spåret

Första arbetspaketet är genomfört. Resultatet mot de förregistrerade kriterierna:

| arm | ρ | 95 % CI |
|---|---|---|
| **Huvudsignal: stödjecell vs hårcell** | **+0,190** | [+0,145, +0,234] |
| Kontroll: naiv medelaktivitet | +0,163 | [+0,119, +0,208] |
| Kontroll: sekvens-GC | +0,104 | [+0,057, +0,149] |
| Kontroll: fel celltyp (lever/hjärna) | −0,066 | [−0,107, −0,027] |
| Kontroll: permuterade etiketter | +0,010 | — |

Tröskeln var 0,30, satt i förväg. Den naiva kontrollen — som inte innehåller någon
celltypsinformation alls — når 0,163 med överlappande CI. **AlphaGenome 2:s
`imputed_exploratory`-prediktioner för koklea bär alltså inte celltypsupplösning.**

Enbart Atoh1-fönstret hade gett ρ = +0,414 och sett ut som ett genombrott. Medianen över alla
tolv fönster är +0,016. Hela analysen finns i [`docs/ap1_resultat.md`](docs/ap1_resultat.md).

Nästa steg är Plan B: lokal CREsted-modell tränad enbart på uppmätt ATAC.

## Arbetssätt

Fyra regler som avgör om projektet är värt något. Hela uppsättningen står i
[`CLAUDE.md`](CLAUDE.md).

1. **Förregistrering.** Trösklar och kontrollarmar committas före körning. Git-tidsstämpeln är
   beviset för att de inte flyttades efteråt.
2. **Negativa kontroller obligatoriska.** Ingen siffra rapporteras utan dem. En korrelation mot
   uppmätt ATAC betyder ingenting förrän den slagit "gissa genomsnittet" och GC-halt.
3. **Härkomst för varje siffra.** Koordinater hämtas från UCSC via skript, dataset bär sha256,
   varje resultatfil bär git-commit, modellversion, genombygge och imputeringsnivå. CI avvisar
   resultatfiler utan det.
4. **Negativa resultat verifieras lika hårt som positiva.** En dtype-bugg gav en gång falskt
   "inga träffar" på koklea och hade nästan skrotat huvudspåret i onödan.

## Kom igång

```bash
git clone https://github.com/hencyber/otoswitch.git && cd otoswitch
```

```bash
uv sync
```

```bash
cp .env.example .env   # fyll i ALPHA_GENOME_API_KEY
```

```bash
uv run pytest
```

Testerna kräver varken API-nyckel, nätverk eller nedladdad data.

### Köra om analysen

```bash
uv run python scripts/verify_datasets.py      # kontrollera att GEO-accessionerna finns
```

```bash
uv run python scripts/fetch_regions.py        # koordinater från UCSC, mm10
```

```bash
uv run python scripts/download_data.py        # ATAC-facit med checksummor
```

```bash
uv run python scripts/inspect_peaks.py        # QC av facit
```

```bash
uv run python scripts/run_test1.py --dry-run  # ett fönster, 4 API-anrop
```

```bash
uv run python scripts/run_test1.py            # full körning, 48 anrop
```

Prediktioner cachas i `data/interim/ag2_cache/`, så en omkörning kostar ingen kvot och ger
bitvis identiskt resultat.

## Struktur

```
src/otoswitch/     config, inläsning av facit, AG2-klient med cache, mått
scripts/           körbara steg, vart och ett med egen härkomstutskrift
tests/             31 tester mot kända svar
docs/              analysplan (förregistrerad), resultat, beslutslogg
data/              manifest och koordinater; rådata laddas ned, versioneras inte
results/           resultatfiler med full härkomst, QC-tabeller
```

## Grenar

- `main` — granskat och kört. Analysplaner låses här före körning.
- `develop` — integration. Allt går via PR med grön CI.

CI kör ruff och pytest på Python 3.11 och 3.12, och spärrar dessutom mot resultatfiler utan
härkomst och mot inbäddade API-nycklar.

## Licens och villkor

**Privat projekt.** Icke-kommersiell forskning, inget publiceras eller delas. Repot ar privat.

Koden: MIT ([`LICENSE`](LICENSE)). Resultat från AlphaGenome-API:t lyder under separata,
**icke-kommersiella** villkor — se [`NOTICE.md`](NOTICE.md). Ingenting här är medicinsk
rådgivning.
