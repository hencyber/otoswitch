# QC: duger GSE224563:s täckning som träningsmål för mognad?

Skrivet 2026-12-02. **Premisskontroll, inget kriterium.** Ingen tröskel prövas, inget utfall
avgörs. Skript: `scripts/qc_mognadsmal.py`. Enbart träningskromosomer. mm10 verifierat ur
bigWig-huvudet (`chr1 = 195 471 971`).

Frågan: `pred_P21cSC` tränas idag mot GSE150010:s peak-anrop — `58` kvantiseringsnivåer,
`48,6 %` av topparna på ett värde, öppen i `21,9 %` av fönstren. GSE224563 har kontinuerlig
täckning för stödjeceller vid P1, P8 och P21. **Kan den ersätta målet?**

## 1. Utfall: nej, inte för tillgänglighet

Spearman mellan de två replikaten, `4 000` slumpade fönster ur `train`:

| prov | alla fönster | **enbart konsensusfönster** | varav båda replikat `> 0` |
|---|---:|---:|---:|
| `P1_SC_H3K4me1` | 0,7570 | 0,7143 | 2 993 / 4 000 |
| `P21_SC_H3K4me1` | 0,7564 | 0,7478 | 2 485 / 4 000 |
| `P1_SC_CUTAC` | 0,5446 | 0,5710 | 1 511 / 4 000 |
| **`P21_SC_CUTAC`** | **0,2546** | **0,2667** | **296 / 4 000** |

`P21_SC_CUTAC` är exakt det prov projektet behöver: tillgänglighet i **mogna** kokleära
stödjeceller. Dess två replikat är överens om rangordningen till `ρ = 0,27`, och endast
`7,4 %` av konsensusfönstren har signal i båda.

**Det går inte att normalisera bort.** Spearman är rangbaserad och därmed skalinvariant;
djup- och biblioteksskillnader påverkar den inte. Restriktion till fönster där båda
replikaten har signal gör det dessutom **sämre** (`0,2185`), inte bättre.

## 2. Oberoende bekräftelse från en annan vinkel

`docs/tf_mogen_resultat.md` fällde `T0_TSS_QC` på just detta prov:
**`P21SC_CUTAC` replikat `r = 0,4167 < 0,50`**, medan de fem övriga analyserna låg på
`0,8335–0,9731`. Den mätningen gjordes över promotorer, denna över 300 bp-fönster, och båda
pekar på samma prov. Två oberoende mätningar, samma slutsats.

## 3. Vad som däremot håller — och varför det inte räddar idén

`H3K4me1` är replikatstabilt (`0,71–0,75`). Men kopplingen till projektets befintliga mått
pekar åt fel håll:

| | mot `P21cSC` | mot `P1SC` |
|---|---:|---:|
| `P21_SC_H3K4me1` | +0,2148 | **+0,4020** |
| `P21_SC_CUTAC` | +0,4161 | +0,2948 |

`H3K4me1` vid P21 korrelerar **bättre med den neonatala** ATAC-signalen än med den mogna.
Det är väntat för ett primingmärke — H3K4me1 markerar enhancers som är förberedda eller
tidigare aktiva, inte nödvändigtvis öppna nu — men det gör det olämpligt som mål för en
*mognadsspecifik* tillgänglighetsmodell. Det prov som har rätt koppling (`CUTAC`, +0,4161)
är det som inte håller ihop mellan replikat.

Råtäckningens `log2(P21/P1)` har dessutom median `−7,69` i CUTAC, vilket är en
djupskillnad och inte en biologisk kontrast. Det hade gått att normalisera bort; replikatbruset
hade det inte.

## 4. Vad detta betyder, och vad det inte betyder

**Betyder:** vägen "byt målvariabel till kontinuerlig täckning" är stängd för
tillgänglighet vid mognad, med nuvarande publika data. Det är inte en modelleringsfråga som
en bättre förlustfunktion löser.

**Betyder inte** att tidigare resultat som använt GSE224563 faller. `O4_EXT_MOGNAD`
(`ρ = +0,1733`) och `B2_NGUYEN_RETENTION` (`log2(P21SC/P1SC) = +1,0262` mot `−0,6423`,
`p = 3,19e-52`) använde **`H3K4me1`**, alltså det replikatstabila märket. De står.

**Kostnaden som inte betalades:** GSE224563 förblir en oberoende valideringsmängd, eftersom
den aldrig blev träningsdata. Premisskontrollen tog en kvart; att bygga matris, mål och
träning mot `P21_SC_CUTAC` hade tagit dagar och producerat en modell tränad mot något vars
egna replikat är överens till `ρ = 0,22`.

## 5. Följd

Det finns ingen kvarvarande publik datamängd som bär mognadsspecifik **tillgänglighet** i
kokleära stödjeceller med tillräcklig replikatkvalitet. Det är samma slutsats som
`docs/experiment_som_saknas.md` kom fram till från litteraturhållet, nu styrkt med en egen
mätning på de filer som faktiskt finns.

Nästa steg är därför inte en ny modell utan att sammanställa underlaget för den som kan göra
mätningen i våtlabb.
