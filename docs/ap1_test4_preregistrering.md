# Test 4 — förregistrering

**Låses av commiten som inför denna fil. Skriven innan någon siffra beräknats.**

## Bakgrund

Omkörningen av Test 1 (docs/ap1_resultat_v2.md) gav ρ = 0,239 — under tröskeln 0,30, alltså
NO-GO. Men en efterhandsarm vid de nio kartlagda Atoh1-enhancerna gav ρ = 0,737 på 70 bins.

Det är en hypotes, inte ett resultat: efterhandsvald, ett enda lokus, litet n. Test 4 gör den
till en riktig fråga.

## Frågan

> Predikterar AlphaGenome 2 celltypsskillnaden (stödjecell mot hårcell) **bättre vid
> regulatoriska element** än över genomet i stort — och är den förbättringen celltypsspecifik
> eller bara en effekt av att regulatoriska element är lättare att förutsäga?

## Regionindelning

ENCODE cCREs för mm10, hämtade från UCSC-spåret `encodeCcreCombined`. Oberoende av vårt facit
(GSE150010) och framtagna ur andra vävnader än innerörat.

Bins delas i två grupper inom samma tolv fönster som Test 1:
- **cCRE-bins:** överlappar någon cCRE
- **övriga bins:** gör det inte

Undergrupper redovisas separat: `enhD` + `enhP` (enhancerliknande) respektive `prom` + `K4m3`
(promotorliknande). Enhancerarmen är den som betyder något för OtoSwitch — promotorer är
kända för att vara lätta att förutsäga.

## Det avgörande konfundet

**AlphaGenome 2 är tränad på ENCODE-data.** cCREs härleds ur samma sorts mätningar. En högre
korrelation vid cCREs kan därför helt enkelt betyda att modellen känner igen regioner som är
reproducerbart öppna i många celltyper — inte att den förstår *vilken* celltyp.

Därför är det **inte tillräckligt** att ρ stiger vid cCREs. Den naiva armen
(medelaktivitet, utan celltypsinformation) måste beräknas på exakt samma bins, och
huvudsignalen måste slå den där. Annars mäter vi bara "regulatoriska element är lätta".

Detta är testets kärna. Utan det är Test 4 meningslöst.

## Mått

Primärt: Spearman ρ mellan predikterad log2(SC/HC) och uppmätt log2(P1SC/P1HC), beräknat
separat per bin-grupp. Δρ = ρ_cCRE − ρ_övriga, med bootstrap-CI (n = 1000) över bins.

## Kriterier — fastlagda i förväg

**Bekräftad** kräver samtliga fyra:

1. ρ vid **enhancer-cCREs** (enhD + enhP) ≥ **0,40**.
2. Δρ (cCRE mot övriga) > 0 med 95 %-CI som utesluter noll.
3. Vid enhancer-cCREs slår huvudsignalen den **naiva armen beräknad på samma bins**, med
   icke-överlappande 95 %-CI. *(Konfundkontrollen. Faller denna är de andra tre värdelösa.)*
4. Kontrollarmen fel celltyp (lever/hjärna) stiger **inte** lika mycket vid cCREs — dess Δρ
   ska vara klart mindre än huvudsignalens.

Minst 100 bins krävs i enhancergruppen. Färre än så: testet rapporteras som ej genomförbart,
inte som negativt.

**Ej bekräftad** → efterhandsfyndet ρ = 0,737 avskrivs som lokusspecifikt brus, och Plan B
fortsätter utan ändring.

## Vad Test 4 inte avgör

Test 4 ändrar **inte** Go/No-Go för AP2. Det beslutet togs på Test 1:s förregistrerade
kriterier och står fast oavsett utfall här. Test 4 besvarar en avgränsad fråga om *var* i
genomet modellen fungerar, vilket är användbart för Plan B:s utvärdering — inte en andra
chans för AG2-spåret.

## Bekräftande sidoarm (ej del av kriterierna)

ρ vid de nio PNAS-kartlagda Atoh1-enhancerna, med n redovisat. Ett enda lokus; redovisas för
jämförbarhet med efterhandsfyndet, aldrig som belägg.
