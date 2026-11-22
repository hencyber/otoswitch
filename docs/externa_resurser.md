# Externa resurser från deepmind.google — genomgång 2026-11-22

Genomgång av deepmind.google och underliggande sidor (Science, Gemini for Science,
Google Labs Science, Antigravity, AlphaGenome Atlas, FAQ/Learning). Bedömt mot vad
OtoSwitch faktiskt behöver, inte mot vad som låter imponerande.

---

## Använd nu

### 1. Nature-artikeln om AlphaGenome — högsta prioritet
Avsec et al., 2026, <https://www.nature.com/articles/s41586-025-10014-0>

Vår NO-GO vilar på att koklea-spåren är `imputed_exploratory`. Den etiketten läste vi ur
API-metadatan — vi vet ännu inte vad DeepMind **officiellt** menar med den, eller hur den
skiljer sig från `imputed_supported` och `observed`.

Det är den enskilt viktigaste luckan i vår egen rapport. Står definitionen i artikeln går
AP1-resultatet från "modellen presterade dåligt i en kategori vi inte förstår" till
"modellen presterade som dess egen dokumenterade tillitsnivå förutsäger". Det är skillnaden
mellan en observation och ett resultat.

### 2. science-skills (Apache 2.0) — direkt användbart för Plan B och AP3
<https://github.com/google-deepmind/science-skills>

40 skills, varav flera täcker precis det vi ska göra härnäst:

| skill | relevans för oss |
|---|---|
| `jaspar_database` | TF-motiv. Kärnan i AP3: SOX2-aktivering, GFI1-repressorsäten |
| `unibind_database` | experimentellt validerade TF-bindningssiter |
| `encode_ccres_database` | kandidat-cis-regulatoriska element |
| `ucsc_conservation_and_tfbs` | konservering — tvärartsjämförelsen fisk/mus/människa |
| `ensembl_database`, `ncbi_sequence_fetch` | ersätter delar av vår egen `fetch_regions.py` |
| `literature_search_*`, `pubmed_database` | AP1:s kvarstående blockerare: klass 2-enhancerkoordinater ur PNAS 2024 |

Apache 2.0 och CC-BY, och skripten är fristående `uv run`-CLI:er — de **kräver inte**
Antigravity. Varje datakälla har egna villkor i `SKILL_LICENSES.md`.

Obekräftat: om Claude Code läser skills-katalogerna direkt. Formatet ser standardmässigt ut
men jag har inte verifierat det.

### 3. AlphaGenome Motif resource
<https://deepmind.google.com/science/alphagenome/learning>

AlphaGenome-härledda motiv: seqlets (25–30 bp), patterns via TF-MoDISco, icke-redundanta
motivkluster annoterade mot JASPAR/ENCODE, och motivinstanser med koordinater och riktning
(aktiverande/repressiv).

Relevant för AP3 på två sätt: som färdig motivsyntax att designa mot, och som ett sätt att se
vilka motiv modellen faktiskt lärt sig. **Endast människa.**

### 4. Community-forum
<https://www.alphagenomecommunity.com/>

Rätt ställe att fråga om `imputed_exploratory`-prediktioner i vävnader utanför
träningsdatan är avsedda att bära celltypsupplösning. Vi har ett kvantitativt svar på den
frågan för koklea — det är både värt att dela och värt att få granskat av dem som byggt modellen.

---

## Ansök — gratis, kort fönster

### Google Antigravity, högsta nivån gratis
<https://forms.gle/WvmBbPvRbpKG1BPn9> — 10 000 forskare erbjuds högsta användningsnivån
och Gemini 4 Argon kostnadsfritt, med en Science-plugin som ger åtkomst till 30+
livsvetenskapliga databaser och 1 PB AlphaGenome Atlas.

Kostar ingenting att söka. Men: vårt arbete körs i ett fungerande repo med tester och CI,
och det ska inte flyttas för att en plattform är gratis. Värdet ligger i kvoten och
databasåtkomsten, inte i att byta verktyg.

### Co-Scientist Workbench — Early Access
<https://labs.google/science> — tre verktyg: Literature Insights, Hypothesis Generation
(multiagent-turnering som rankar hypoteser och flaggar kritiska brister) och Computational
Discovery.

Nykter bedömning: Hypothesis Generation producerar och rankar hypoteser. Det är inte vår
flaskhals. Vi har redan fler hypoteser än vi kan validera, och det AP1 visade är att
valideringen är det svåra. **Literature Insights** är däremot direkt användbar — den ursprungliga
projektidén om en "failure-mode-databas" är i praktiken vad det verktyget gör.

---

## Hjälper oss inte

| resurs | varför inte |
|---|---|
| AlphaGenome Atlas | alla 9 miljarder humana SNV:er, men **endast människa** och variantcentrerat. Vi behöver celltypsspecifika spår i mus |
| AlphaFold / AlphaProteo | proteinstruktur och -design. Vår flaskhals är reglerande DNA, inte protein |
| AlphaMissense | missense-varianter i kodande DNA. Våra enhancers är icke-kodande |
| AlphaEvolve, WeatherNext, Genie, Gemini Robotics | fel domän |

---

## Att följa upp i NOTICE.md

Atlas-sidans villkorstext nämner *"Permissive Use Downloadable Artifacts for Commercial and
Non-Commercial Use"* — alltså ett undantag från det icke-kommersiella förbudet för vissa
nedladdningsbara artefakter. Vår `NOTICE.md` beskriver villkoren som generellt
icke-kommersiella.

Det kan ha betydelse om projektet någon gång ska kommersialiseras. **Måste läsas i
primärkällan** (<https://deepmind.google.com/science/alphagenome/output-terms>) innan
NOTICE.md ändras. Tills dess gäller den strängare tolkningen.
