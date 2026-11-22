"""Centrala konstanter för OtoSwitch. Inget värde här får dupliceras i analyskod."""

from __future__ import annotations

from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
RAW = DATA / "raw"
CACHE = DATA / "interim" / "ag2_cache"
RESULTS = ROOT / "results"

GENOME_BUILD = "mm10"  # = GRCm38. Matchar AlphaGenome (dna_model.py) och GSE150010.

# AG2-conditions, hämtade ur results/supported_conditions_mouse.csv.
CONDITIONS = {
    # Målcelltyperna. Bägge imputed_exploratory - modellens svagaste tillitsnivå.
    "SC": "UBERON:0002227_CL:0002490",   # organ of Corti supporting cell
    "HC": "UBERON:0002227_CL:0000589",   # cochlear inner hair cell
    # Kontroller. Bägge imputed_supported, alltså BÄTTRE stödda än koklea.
    # Det gör kontrollen hård: slår de koklea på kokleär data är modellen körd.
    "LIVER": "UBERON:0002107_CL:0000182",  # liver hepatocyte
    "BRAIN": "UBERON:0000955",             # brain
}

# Uppmätt facit: population -> (filprefix, replikatfiler)
MEASURED = {
    "P1SC": ["GSM4519366_P1SC_ATACseq_1.narrowPeak.gz",
             "GSM4519367_P1SC_ATACseq_2.narrowPeak.gz"],
    "P1HC": ["GSM4519349_P1HC_ATACseq_1.narrowPeak.gz",
             "GSM4519350_P1HC_ATACseq_2.narrowPeak.gz"],
    "P21cSC": ["GSM4519384_P21cSC_ATACseq_1.narrowPeak.gz",
               "GSM4519385_P21cSC_ATACseq_2.narrowPeak.gz"],
    "P21uSC": ["GSM4519388_P21uSC_ATACseq_1.narrowPeak.gz",
               "GSM4519389_P21uSC_ATACseq_2.narrowPeak.gz"],
}
SERIES = "GSE150010"

# Analysparametrar. Fastlagda före första körningen - se docs/ap1_analysplan.md.
BIN_SIZE = 128          # bp per analysbin

# Fonsterbredd. Analysplanen har hela tiden sagt "+/-500 kb runt Atoh1", men koden korde
# SEQUENCE_LENGTH_100KB (131 072 bp = +/-65.5 kb). Av nio kartlagda Atoh1-enhancers lag da
# bara Eh1 inne; bada klass 2-enhancerna (Eh5, Eh7) lag 113 resp 120 kb utanfor.
# 524 288 bp = +/-262 kb tacker samtliga nio. Detta rattar koden till planen - planen andras
# inte, och inga trosklar ror sig.
WINDOW = 524_288        # AG2:s SEQUENCE_LENGTH_500KB

# Marginalen for slumpade fonstercentrum halls FAST och oberoende av WINDOW, sa att
# centrumen inte flyttar nar fonsterbredden andras.
RANDOM_MARGIN = 262_144
PSEUDOCOUNT = 1e-3      # för log-kvoter efter normalisering till medelvärde 1
RANDOM_SEED = 20261122  # fast frö för slumpade fönster och bootstrap
N_BOOTSTRAP = 1000

# Förspecificerade gener (regionmängd B). Koordinater ur data/regions.json.
# Sox2 utesluten: hämtad koordinat (117 kb) är orimlig och ogranskad.
GENES_B = ["Atoh1", "Pou4f3", "Gfi1", "Lfng"]

# Inklusionsregel, fastlagd i förväg: ett bin analyseras bara om minst en av de två
# jämförda uppmätta populationerna har signal > 0 där. Annars är log-kvoten ren brus.
MIN_MEASURED_SIGNAL = 0.0
