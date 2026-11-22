# Egen klustring av scATAC-datan — förregistrering

**Låses av commiten som inför denna fil, före all beräkning.**

## Varför

Den externa valideringens kvarvarande svaghet är att grupperna är **anrikade men inte rena**:
en markörpoäng delad i tredjedelar, där hälften av cellerna saknar markörsignal helt.

Etiketterna behöver inte efterfrågas från författarna. Allt som krävs för att härleda dem är
publicerat: toppar, matris och streckkoder i GEO, plus författarnas metod och markörpanel i
deras kod. Vi gör klustringen själva.

Detta ersätter tredjedelsdelningen med riktiga celltypskluster.

## Metod

Standardpipeline för scATAC, körd på toppmatrisen vi redan har (106 254 toppar × 1 367 celler):

1. **Binarisering.** Räkningar > 0 blir 1. scATAC är nära binärt per cell och topp.
2. **Filtrering.** Toppar som förekommer i < 1 % av cellerna tas bort. Celler med
   < 500 läsningar tas bort.
3. **TF-IDF-normalisering**, standard för scATAC (Signac/ArchR-konvention).
4. **LSI** (trunkerad SVD, 50 komponenter). **Komponent 1 utesluts** — den korrelerar
   nästan alltid med sekvensdjup snarare än biologi, vilket är särskilt viktigt här eftersom
   djupet varierar 1000-faldigt mellan celler i denna datamängd.
5. **Leiden-klustring**, upplösning 0,2 och frö 10 — **samma värden som författarna använde**
   (`SnapATAC_pipeline.R`: `runCluster(..., louvain.lib="leiden", seed.use=10, resolution=0.2)`).

Upplösningen justeras inte för att få ett önskat antal kluster.

## Annotering

Varje kluster får en celltyp genom medelvärdet av djupnormaliserad tillgänglighet inom
±5 kb från TSS, med **författarnas egen markörpanel** ur `Seurat_pipeline.R`:

| celltyp | markörer |
|---|---|
| hårcell | Otof, Slc26a5, Myo15, Ocm, Pou4f3, Atoh1 |
| stödjecell | Sox2, Fgfr3, Lfng, Hes5, Prox1 |
| mesenkym | Pou3f4, Tbx18 |
| Schwann | Fabp7, Mpz |

Ett kluster kallas hårcell om dess hårcellspoäng är högst av de fyra, och stödjecell
motsvarande. Kluster där ingen celltyp dominerar lämnas oannoterade och **används inte**.

Ikzf2 utesluts ur annoteringen: den pekade åt fel håll i den tidigare analysen och är därmed
inte ett neutralt instrument här. Den redovisas separat som kontroll.

## Kriterier — fastlagda före beräkning

**Klustringen är användbar** om samtliga uppfylls:

1. Minst ett kluster annoteras som hårcell och minst ett som stödjecell.
2. HC-klustrets hårcellspoäng överstiger SC-klustrets med minst **2×**, och tvärtom för
   stödjecellspoängen. (Tredjedelsdelningen nådde 2,0–3,5× på de bästa markörerna; riktiga
   kluster ska inte vara sämre.)
3. HC- och SC-klustren omfattar tillsammans minst 300 celler.

**Ej uppfyllt** → klustringen förkastas, tredjedelsdelningen står kvar som huvudanalys med
sitt befintliga förbehåll, och detta rapporteras som ett misslyckat försök att förbättra.

## Därefter

Om klustringen är användbar görs den externa valideringen om på de rena klustren, med
**exakt samma mått och kontrollarmar** som tidigare. Det resultatet ersätter det nuvarande
endast om klustringen passerat kriterierna ovan.

Tröskeln för den externa valideringen är oförändrad: ρ ≥ 0,25.

## Vad som inte får göras

- Ingen justering av upplösning, filtergränser eller markörpanel efter att ρ setts.
- Klustringen körs före den externa valideringen, och dess kriterier avgörs först.
