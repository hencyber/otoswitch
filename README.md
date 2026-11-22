# OtoSwitch

Beräkningspipeline för AI-designade, **självavstängande syntetiska enhancers** (~200–350 bp)
som ska slå på hårcellsprogrammet i skadade vuxna stödjeceller i koklean — och stänga av sig
själv igen så fort cellen börjat bli en hårcell.

Projektet utgår från två underlagsrapporter på skrivbordet (`Banbrytande AI för
Hörselregenerering.pdf`, `Regenerering av hårceller och gener.pdf`).

## Vad som faktiskt är verifierat hittills

Kontrollerat direkt mot källorna 2026-11-22, inte taget på rapportens ord:

| Påstående | Status |
|---|---|
| `alphagenome` finns som pythonpaket, version 2.x | ✅ 2.0.0 på PyPI |
| `crested` finns som pythonpaket | ✅ 1.6.0 på PyPI |
| GSE157398 — mus-koklea multiomik (scRNA + scATAC) | ✅ finns, 4 prover |
| GSE150010 — *"Enhancer decommissioning during inner ear maturation imposes an epigenetic barrier to sensory hair cell regeneration"* | ✅ finns, 81 prover |
| GSE251854 — *"Precise genetic control of ATOH1 enhances maturation of regenerated hair cells in mouse utricle"* | ✅ finns, 57 prover |
| GSE213796 / GSE214099 — humana inneröron vs organoider | ✅ finns, 3 resp. 7 prover |

Att GSE150010 bokstavligen heter "enhancer decommissioning … imposes an epigenetic barrier to
hair cell regeneration" är viktigt: hela projektets kärnhypotes har ett publikt dataset byggt
exakt för att mäta den.

Även API:t stämmer: `DnaClient.encode_cells()` tar en `AnnData`, och `cell_conditioning` finns
som parameter på predict/score — max 256 konditioneringsceller, sekvensfönster upp till 1 Mb.

**Inte verifierat ännu:** att vuxen koklea ligger inom modellens giltiga domän. Det är precis vad
Arbetspaket 1 ska avgöra — och det får inte antas på förhand.

## Realistisk bedömning

Det som går att göra ensam, gratis, på den här datorn (RTX 4070 8 GB, 22 kärnor):

- **AP1 — validering.** Testa om modellen återskapar känd inneröre-epigenetik i mus. Fullt
  genomförbart. Detta är det publicerbara resultatet, oavsett om svaret blir ja eller nej.
- **AP2 — imputerad human karta.** Genomförbart om AP1 går igenom.
- **AP3 — sekvensdesign.** Genomförbart beräkningsmässigt. 8 GB VRAM räcker för CREsted-träning
  på enstaka vävnader, inte för Evo 2 40B (7B-varianten behöver kvantisering eller moln).
- **AP4 — våtlabb.** Går *inte* att göra själv. Kräver forskargrupp med anslag. Planen är att
  AP1–AP3 blir biljetten in.

Det ärliga förbehållet: AP1–AP3 producerar *hypoteser*. Biologi verifieras inte av en modell.
Värdet ligger i att krympa sökrymden från tiotusentals kandidater till tiotal — inte i att
bevisa att de fungerar.

## Kom igång

```bash
cd ~/Skrivbord/OtoSwitch
uv venv --python 3.12
source .venv/bin/activate
uv pip install -e .
```

```bash
cp .env.example .env   # fyll i ALPHA_GENOME_API_KEY
```

```bash
python scripts/verify_datasets.py
```

```bash
python scripts/smoke_test_alphagenome.py
```

Röktestet skriver ut paketets *faktiska* API-yta i stället för att anta den. Bygg vidare mot det
som skrivs ut där.

## Struktur

```
data/datasets.yaml   datamanifest, varje post märkt verified: true/false
scripts/             körbara steg (verifiering, nedladdning, röktest)
src/otoswitch/       återanvändbar kod
notebooks/           utforskning
results/             figurer och tabeller som ska kunna visas för en forskargrupp
docs/                anteckningar, beslutslogg
```

## Arbetspaket

**AP1 (v. 1–6) — Kvantitativt stresstest.** Mata in *enbart* scRNA-profiler från unga (P1/P2)
respektive mogna (P20/P21) musstödjeceller. Mät hur väl den imputerade kromatinöppningen matchar
riktig uppmätt scATAC-seq. Tre konkreta facit: (a) stängs klass 2-enhancers vid *Atoh1* mellan
P1 och P21? (b) syns silencern vid tredje *Atoh1*-enhancern? (c) fångas DNA-hypermetylering över
*Atoh1*/*Pou4f3*/*Gfi1*?

Go/No-Go: svag korrelation → byt till lokalt tränad CREsted-modell på mus-scATAC. Projektet
överlever båda utfallen.

**AP2 (v. 7–14)** — imputerad epigenomkarta över vuxet humant inneröra; extrahera de 5–10
TF-motiv som driver aktivitet i *skadad vuxen human stödjecell* men inte i hårcell eller hjärna.

**AP3 (v. 15–22)** — generera 1 000–2 000 kandidater på 200–350 bp, poängsätt enligt
`Score(s) = w1·A_skadad_vuxen_SC − w2·A_hårcell − w3·A_CNS/stria`, kräv inbyggda GFI1-motiv för
avstängning.

**AP4 (mån 6–18)** — våtlabb via akademisk partner.

## Beslutslogg

Se `docs/decisions.md`. Varje antagande som inte är kontrollerat mot en primärkälla ska stå där
som öppen fråga, inte som faktum.
